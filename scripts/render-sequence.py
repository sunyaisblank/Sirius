#!/usr/bin/env python3
"""Render restartable Sirius sequences in disjoint chunks on a shared filesystem."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from operator_process import operator_interrupts, run_command
from render import ROOT, preset_binary


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1024 * 1024):
            result.update(block)
    return result.hexdigest()


def encode(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=True) + "\n").encode()


def publish(source, target, expected):
    """An interruption or simultaneous worker may have published the same file."""
    try:
        os.link(source, target)
    except FileExistsError:
        if target.is_symlink() or not target.is_file() or digest(target) != expected:
            raise ValueError(f"conflicting output at {target}") from None


def record(directory, path, data):
    pending = directory / "pending.json"
    payload = encode(data)
    with pending.open("xb") as stream:
        stream.write(payload)
    publish(pending, path, hashlib.sha256(payload).hexdigest())
    pending.unlink()


def frame_paths(root, index, fmt):
    name = f"frame-{index:08}"
    return root / f"{name}.{fmt}", root / "checksums" / f"{name}.json"


def complete(root, job, index, fmt):
    image, stamp = frame_paths(root, index, fmt)
    if image.is_symlink() or stamp.is_symlink():
        raise ValueError(f"unexpected link for frame {index}")
    if not image.exists():
        return False
    if not image.is_file() or not stamp.is_file():
        raise ValueError(f"unverified output at {image}")
    if stamp.read_bytes() != encode({"job": job, "frame": index, "sha256": digest(image)}):
        raise ValueError(f"checksum mismatch at {image}")
    return True


def ranges(first, end, size, worker):
    index, count = worker
    for start in range(first + size * index, end, size * count):
        yield start, min(start + size, end)


def missing(first, end, ready):
    start = first
    for index in range(first, end):
        if ready(index):
            if start < index:
                yield start, index
            start = index + 1
    if start < end:
        yield start, end


def invoke(command, env):
    result = run_command(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                         stderr_callback=lambda data: sys.stderr.buffer.write(data), check=False)
    if result.returncode:
        raise ValueError(f"Sirius exited with {result.returncode}: {result.stdout.decode(errors='replace')}")
    response = json.loads(result.stdout)
    if not isinstance(response, dict) or response.get("success") is not True:
        raise ValueError("Sirius did not report success")
    return response


def run(args):
    binary = (args.binary or preset_binary(args.preset, args.config)).resolve(strict=True)
    root = args.output.resolve()
    index, count = args.worker
    if args.chunk_size < 1 or not 0 <= index < count:
        raise ValueError("require positive chunk size and 0 <= worker index < worker count")
    flags = args.options
    if flags and flags[0] == "--":
        flags = flags[1:]
    reserved = {"--frames", "--shot", "--plan-sequence", "--sequence", "--output", "-o",
                "--config", "--orbit-map-out", "--orbit-map-in", "--cpu", "--gpu", "--backend"}
    if reserved.intersection(flags):
        raise ValueError("specify sequence, backend, map, range and output through the launcher")
    if not args.verify_only:
        root.mkdir(parents=True, exist_ok=True)
    resources = binary.parent / "resources"
    if not resources.is_dir():
        resources = binary.parent.parent / "share" / "sirius"
    inputs = {"binary": binary, "sequence": args.sequence.resolve(strict=True),
              "sky": resources / "assets/Starfield.png"}
    if args.settings:
        inputs["settings"] = args.settings.resolve(strict=True)
    if args.orbit_map_in:
        inputs["map"] = args.orbit_map_in.resolve(strict=True)
    if args.backend == "vulkan":
        for file in sorted((resources / "kernels").rglob("*")):
            if file.is_file():
                inputs[file.relative_to(resources).as_posix()] = file
    # Ignore ambient user configuration. Hardware and worker budgets remain local.
    env = {k: v for k, v in os.environ.items() if not k.startswith("SIRIUS_") or
           k in ("SIRIUS_THREADS", "SIRIUS_MEMORY_BUDGET_MB", "SIRIUS_VULKAN_DEVICE")}
    with tempfile.TemporaryDirectory(dir=root, prefix=".sirius-") as temp:
        stage = Path(temp)
        settings = inputs.get("settings", stage / "defaults.json")
        if not args.settings:
            settings.write_bytes(b"{}")
        command = [str(binary), "--config", str(settings), "--json", "render",
                   "--backend", args.backend, *flags, "--sequence", str(inputs["sequence"]),
                   "-o", str(stage / ("frame-{frame}." + args.format))]
        if "map" in inputs:
            command += ["--orbit-map-in", str(inputs["map"])]

        def snapshot():
            stats = {}
            for name, path in inputs.items():
                info = path.stat()
                stats[name] = (info.st_size, info.st_mtime_ns, info.st_ino)
            return stats

        before = snapshot()
        hashes = {name: digest(path) for name, path in inputs.items()}
        selection = ["--frames", *map(str, args.frames)] if args.frames else []
        plan = invoke([*command, "--plan-sequence", *selection], env)
        if (plan.get("state") != "Planned" or not isinstance(plan.get("first"), int)
                or not isinstance(plan.get("end"), int) or not 0 <= plan["first"] < plan["end"]
                or "fps" not in plan or (args.frames and list(args.frames) != [plan["first"], plan["end"]])):
            raise ValueError("missing sequence plan")
        first, end = plan["first"], plan["end"]
        spec = {"version": 1, "inputs": hashes, "backend": args.backend, "options": flags,
                "format": args.format, "first": first, "end": end, "fps": plan["fps"]}
        job = hashlib.sha256(encode(spec)).hexdigest()
        manifest = root / "job.json"
        if snapshot() != before:
            raise ValueError("inputs changed during planning")
        if args.verify_only:
            if manifest.is_symlink() or manifest.read_bytes() != encode(spec):
                raise ValueError("job settings do not match")
        else:
            record(stage, manifest, spec)
            (root / "checksums").mkdir(exist_ok=True)
        if (root / "checksums").is_symlink():
            raise ValueError("unexpected link at checksums")

        def ready(i):
            return complete(root, job, i, args.format)

        rendered = assigned = 0
        for low, high in ranges(first, end, args.chunk_size, args.worker):
            assigned += high - low
            for start, stop in missing(low, high, ready):
                if args.verify_only:
                    raise ValueError(f"missing frame {start}")
                response = invoke([*command, "--frames", str(start), str(stop)], env)
                seq = response.get("sequence", {})
                if not isinstance(seq, dict) or (seq.get("first"), seq.get("end"),
                                                 seq.get("completed")) != (start, stop, stop - start):
                    raise ValueError("incomplete frame range")
                if snapshot() != before:
                    raise ValueError("inputs changed during rendering")
                for i in range(start, stop):
                    image, stamp = frame_paths(root, i, args.format)
                    pending = stage / image.name
                    if pending.is_symlink() or not pending.is_file() or not pending.stat().st_size:
                        raise ValueError(f"missing or empty rendered frame {i}")
                    checksum = digest(pending)
                    # Publish the receipt first. After a crash, regeneration must
                    # match that receipt before exposing the missing image.
                    record(stage, stamp, {"job": job, "frame": i, "sha256": checksum})
                    publish(pending, image, checksum)
                    pending.unlink()
                    rendered += 1
        if snapshot() != before:
            raise ValueError("inputs changed during the job")
        return {"job": job, "assigned": assigned, "rendered": rendered,
                "verified": assigned - rendered, "worker": index, "workers": count}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path)
    default_preset = {"win32": "windows-msvc", "darwin": "macos"}.get(sys.platform, "linux-gcc")
    parser.add_argument("--preset", default=default_preset)
    parser.add_argument("--config", default="Release", help="multi-configuration build type")
    parser.add_argument("--settings", type=Path, help="explicit Sirius JSON configuration")
    parser.add_argument("--sequence", type=Path, required=True)
    parser.add_argument("--output", "-o", type=Path, required=True, help="shared job directory")
    parser.add_argument("--backend", choices=["cpu", "vulkan"], default="cpu")
    parser.add_argument("--format", choices=["png", "exr"], default="png")
    parser.add_argument("--frames", type=int, nargs=2, metavar=("FIRST", "END"))
    parser.add_argument("--orbit-map-in", type=Path)
    parser.add_argument("--chunk-size", type=int, default=24, help="frames per invocation (default 24)")
    parser.add_argument("--worker", type=int, nargs=2, default=(0, 1), metavar=("INDEX", "COUNT"))
    parser.add_argument("--verify-only", action="store_true", help="check all assigned frame hashes without rendering")
    parser.add_argument("options", nargs=argparse.REMAINDER, help="-- followed by render flags")
    try:
        with operator_interrupts():
            print(json.dumps(run(parser.parse_args()), sort_keys=True))
    except (OSError, ValueError) as error:
        parser.error(str(error))
    except KeyboardInterrupt as error:
        return getattr(error, "returncode", 130)


if __name__ == "__main__":
    sys.exit(main())
