#!/usr/bin/env python3
"""Render restartable Sirius sequences in disjoint chunks on a shared filesystem."""

from __future__ import annotations

import argparse
from bisect import bisect_right
import errno
import hashlib
import json
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

from operator_process import operator_interrupts, run_command
from render import ROOT, preset_binary
from sequence_edit import edit_plan, read_edit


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


def sample_runs(plan):
    """Intersect independent spatial and temporal runs without expanding frames."""
    frames = plan["end"] - plan["first"]
    poses = plan.get("pose_runs")
    # Older plans had constant spatial sampling and reported only pose counts.
    legacy = "spatial_runs" not in plan and "total_samples_per_pixel" not in plan
    spatial = [[frames, 1]] if legacy else plan.get("spatial_runs")
    rows = plan.get("row_pose_runs", poses)
    for label, runs in (("pose", poses), ("spatial", spatial), ("row pose", rows)):
        if (not isinstance(runs, list) or not runs
                or any(not isinstance(run, list) or len(run) != 2
                       or any(type(n) is not int or n <= 0 for n in run)
                       or run[1] > 4096 for run in runs)
                or sum(n for n, _ in runs) != frames):
            raise ValueError(f"invalid {label} runs in sequence plan")
    if (type(plan.get("camera_poses")) is not int
            or sum(n * count for n, count in poses) != plan["camera_poses"]):
        raise ValueError("invalid pose runs in sequence plan")

    remaining = row_remaining = 0
    row_stream = iter(rows)
    stream = iter(spatial)
    for length, count in poses:
        while length:
            if not remaining:
                remaining, spp = next(stream)
            if not row_remaining:
                row_remaining, per_row = next(row_stream)
            if per_row > count:
                raise ValueError("row pose count exceeds frame pose count")
            overlap = min(length, remaining, row_remaining)
            yield overlap, count, per_row * spp
            row_remaining -= overlap
            length -= overlap
            remaining -= overlap


def pose_boundaries(plan, weights):
    """Return frame and cumulative pose cuts nearest each sample capacity target."""
    total = plan.get("total_samples_per_pixel", plan.get("camera_poses"))
    planned = sum(length * cost for length, _, cost in sample_runs(plan))
    if type(total) is not int or total != planned or (
            "spatial_runs" in plan and "total_samples_per_pixel" not in plan):
        raise ValueError("invalid spatial sample total in sequence plan")

    frame, poses, samples, capacity = plan["first"], 0, 0, 0
    cuts = [(frame, poses)]
    scale = sum(weights)
    stream = sample_runs(plan)
    length, count, cost = next(stream)
    for weight in weights[:-1]:
        capacity += weight
        target = total * capacity
        # Accumulate complete runs, then round only the offset in this run.
        # Integer comparisons give every host the same cuts, including ties.
        while (samples + length * cost) * scale < target:
            samples += length * cost
            poses += length * count
            frame += length
            length, count, cost = next(stream)
        offset, remainder = divmod(target - samples * scale, cost * scale)
        if 2 * remainder >= cost * scale:
            offset += 1
        cuts.append((frame + offset, poses + offset * count))
    cuts.append((plan["end"], plan["camera_poses"]))
    return cuts


def peer_ranges(first, end, size, worker, cuts):
    index, count = worker
    if cuts is None:
        for low in reversed(range(first, end, size)):
            if ((low - first) // size) % count != index:
                yield low, min(low + size, end)
    else:
        for peer in reversed(range(count)):
            if peer != index:
                stop = cuts[peer + 1][0]
                for low in reversed(range(cuts[peer][0], stop, size)):
                    yield low, min(low + size, stop)


def lock_frames(stream, low, high, wait):
    """Reserve one byte per frame, including when chunk boundaries overlap."""
    if os.name == "nt":
        import msvcrt
        import time

        stream.seek(low)
        while True:
            try:
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, high - low)
                return True
            except OSError as error:
                if error.errno not in (errno.EACCES, errno.EAGAIN, errno.EDEADLK):
                    raise
                if not wait:
                    return False
                time.sleep(0.1)
    else:
        import fcntl

        mode = fcntl.LOCK_EX if wait else fcntl.LOCK_EX | fcntl.LOCK_NB
        try:
            fcntl.lockf(stream, mode, high - low, low)
            return True
        except OSError as error:
            if wait or error.errno not in (errno.EACCES, errno.EAGAIN):
                raise
            return False


class MapBusy(Exception):
    """Another worker owns this map and the current chunk has not started."""


class SharedMaps:
    """Plan one bounded set of files, independent of worker order and chunking."""

    def __init__(self, root, plan, budget):
        runs = plan.get("map_runs")
        if not isinstance(runs, list) or not runs:
            raise ValueError("missing orbit map runs")
        counts, sizes = {}, {}
        frames = 0
        for run in runs:
            if not isinstance(run, list) or len(run) != 3:
                raise ValueError("invalid orbit map run")
            length, key, size = run
            if (type(length) is not int or length < 1 or type(size) is not int
                    or not isinstance(key, str)
                    or (key == "" and size != 0)
                    or (key and (not re.fullmatch("[0-9a-f]{64}", key) or size <= 0
                                 or sizes.setdefault(key, size) != size))):
                raise ValueError("invalid orbit map identity or size")
            frames += length
            if key:
                counts[key] = counts.get(key, 0) + length
        if frames != plan["end"] - plan["first"]:
            raise ValueError("incomplete orbit map runs")

        # Prefer the most frequently requested views. Never reserve a file
        # for a one-off view or for a frame spanning multiple geometries.
        self.files = {}
        for key in sorted(counts, key=lambda k: (-counts[k], sizes[k], k)):
            if counts[key] > 1 and sizes[key] <= budget:
                self.files[key] = sizes[key]
                budget -= sizes[key]
        self.directory = root / "maps"
        self.built = self.loaded = 0
        self.starts, self.keys = [], []
        frame = plan["first"]
        for length, key, _ in runs:
            selected = key if key in self.files else None
            if not self.keys or selected != self.keys[-1]:
                self.starts.append(frame)
                self.keys.append(selected)
            frame += length
        self.starts.append(frame)

    def segments(self, first, end):
        index = bisect_right(self.starts, first) - 1
        while first < end:
            stop = min(end, self.starts[index + 1])
            yield first, stop, self.keys[index]
            first = stop
            index += 1

    def render(self, key, stage, execute, start, stop, workers, wait):
        target = self.directory / (key + ".map")
        lock = target.with_suffix(".lock")
        if self.directory.is_symlink():
            raise ValueError("unexpected link at maps")
        self.directory.mkdir(exist_ok=True)
        if lock.is_symlink():
            raise ValueError("unexpected link at orbit map lock")
        with lock.open("a+b", buffering=0) as stream:
            if not lock_frames(stream, 0, 1, wait or len(self.keys) == 1):
                raise MapBusy
            if target.is_symlink():
                raise ValueError("unexpected link at shared orbit map")
            if not target.exists():
                pending = stage / target.name
                # Release waiting peers as soon as the first frame is ready.
                # A lone worker can keep its in-memory cache for this segment.
                end = start + 1 if workers > 1 else stop
                execute(start, end, ["--orbit-map-out", str(pending)])
                if (pending.is_symlink() or not pending.is_file()
                        or pending.stat().st_size != self.files[key]):
                    raise ValueError("missing or incomplete shared orbit map")
                # Both directories are on the job filesystem. A single hard
                # link publishes a complete native map without replacement.
                os.link(pending, target)
                pending.unlink()
                self.built += 1
                start = end
                if start == stop:
                    return
            if not target.is_file() or target.stat().st_size != self.files[key]:
                raise ValueError("invalid shared orbit map size")
        # Readers do not hold the producer lock. The renderer validates the
        # exact backend, scene header, records and checksum on every import.
        execute(start, stop, ["--orbit-map-in", str(target)])
        self.loaded += 1


class EditRanges:
    """Schedule selected frames contiguously but lock and publish absolute indices."""

    def __init__(self, intervals):
        self.starts = [0]
        self.offsets = []
        self.absolute = []
        for first, end in intervals:
            self.offsets.append(first - self.starts[-1])
            self.absolute.append(first)
            self.starts.append(self.starts[-1] + end - first)

    def expand(self, chunks):
        for low, high in chunks:
            index = bisect_right(self.starts, low) - 1
            while low < high:
                stop = min(high, self.starts[index + 1])
                offset = self.offsets[index]
                yield low + offset, stop + offset
                low = stop
                index += 1

    def offset(self, frame):
        return self.offsets[bisect_right(self.absolute, frame) - 1]


def plan_edit(path, root, request, weights, shared):
    rate, clips = read_edit(path)
    selected = edit_plan(rate, clips)["ranges"].get(str(root / "frame-{frame}.png"))
    if not selected:
        raise ValueError("edit does not reference frame-{frame}.png in this job directory")
    # Preflight every requested span before publishing even the job manifest.
    layout = EditRanges(selected)
    plan = {"first": 0, "end": layout.starts[-1], "state": "Planned"}
    for first, end in selected:
        part = request((first, end))
        if (part.get("state") != "Planned" or type(part.get("first")) is not int
                or type(part.get("end")) is not int or (part["first"], part["end"]) != (first, end)
                or type(part.get("fps")) not in (int, float) or part["fps"] != float(rate)):
            raise ValueError("edit frame range or rate disagrees with the sequence plan")
        plan["fps"] = part["fps"]
        if weights:
            # Validate each response independently before combining run lengths.
            if "spatial_runs" not in part or "total_samples_per_pixel" not in part:
                raise ValueError("edit allocation requires spatial sample runs")
            pose_boundaries(part, [1])
            plan.setdefault("row_pose_runs", []).extend(part.get("row_pose_runs", part["pose_runs"]))
            for name in ("pose_runs", "spatial_runs"):
                plan.setdefault(name, []).extend(part[name])
            for name in ("camera_poses", "total_samples_per_pixel"):
                plan[name] = plan.get(name, 0) + part[name]
        if shared:
            SharedMaps(root, part, 0)
            plan.setdefault("map_runs", []).extend(part["map_runs"])
    return plan, layout


def schedule(root, first, end, args, process, cuts=None, layout=None):
    """Try independent work before waiting on any busy range."""
    size = args.chunk_size
    index, _ = args.worker
    primary = (ranges(first, end, size, args.worker) if cuts is None else
               ranges(cuts[index][0], cuts[index + 1][0], size, (0, 1)))
    if layout:
        primary = layout.expand(primary)
    busy = []
    if not args.balance:
        for low, high in primary:
            try:
                process(low, high, False)
            except MapBusy:
                busy.append((low, high))
        for low, high in busy:
            process(low, high, True)
        return 0

    lock = root / "checksums" / "schedule.lock"
    if lock.is_symlink():
        raise ValueError("unexpected link at schedule.lock")
    assisted = 0

    def attempt(low, high, other, wait=False):
        nonlocal assisted
        # The primary worker verifies published files. Peers need only
        # look for gaps, avoiding a full reread of every EXR on every host.
        if other and all(frame_paths(root, i, args.format)[0].is_file()
                         for i in range(low, high)):
            return
        # Close releases the lock even on exceptions. Never hold a second
        # range while waiting, or remove the shared lock file between runs.
        with lock.open("a+b", buffering=0) as stream:
            if not lock_frames(stream, low, high, wait):
                busy.append((low, high, other))
                return
            # Recheck under the lock. The previous owner may have finished.
            try:
                made = process(low, high, wait)
            except MapBusy:
                busy.append((low, high, other))
                return
            if other:
                assisted += made

    for low, high in primary:
        attempt(low, high, False)
    # Work backwards to stay ahead of peers traversing their own ranges.
    peers = peer_ranges(first, end, size, args.worker, cuts)
    for low, high in (layout.expand(peers) if layout else peers):
        attempt(low, high, True)
    for low, high, other in busy:
        attempt(low, high, other, wait=True)
    return assisted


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
    edit = getattr(args, "edit", None)
    if edit and (args.frames or args.format != "png"):
        raise ValueError("--edit selects PNG ranges and excludes --frames")
    if args.balance and args.verify_only:
        raise ValueError("balance is for rendering, omit it when verifying")
    if args.chunk_size < 1 or not 0 <= index < count:
        raise ValueError("require positive chunk size and 0 <= worker index < worker count")
    weights = args.worker_weights
    if weights is not None and (len(weights) != count or any(w <= 0 for w in weights)):
        raise ValueError("worker weights require one positive integer per worker")
    if args.shared_map_mib is not None and (args.shared_map_mib <= 0 or args.orbit_map_in):
        raise ValueError("shared map budget must be positive and excludes --orbit-map-in")
    flags = args.options
    if flags and flags[0] == "--":
        flags = flags[1:]
    reserved = {"--frames", "--shot", "--plan-sequence", "--pose-runs", "--map-runs", "--sequence", "--output", "-o",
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

        watched = dict(inputs)
        if edit:
            watched["edit"] = edit

        def snapshot():
            stats = {}
            for name, path in watched.items():
                info = path.stat()
                stats[name] = (info.st_size, info.st_mtime_ns, info.st_ino)
            return stats

        before = snapshot()
        hashes = {name: digest(path) for name, path in inputs.items()}

        def request(interval):
            selection = ["--frames", *map(str, interval)] if interval else []
            if weights:
                selection.append("--pose-runs")
            if args.shared_map_mib:
                selection.append("--map-runs")
            return invoke([*command, "--plan-sequence", *selection], env)

        layout = None
        if edit:
            plan, layout = plan_edit(edit, root, request, weights, args.shared_map_mib)
        else:
            plan = request(args.frames)
        if (plan.get("state") != "Planned" or not isinstance(plan.get("first"), int)
                or not isinstance(plan.get("end"), int) or not 0 <= plan["first"] < plan["end"]
                or "fps" not in plan or (args.frames and list(args.frames) != [plan["first"], plan["end"]])):
            raise ValueError("missing sequence plan")
        first, end = plan["first"], plan["end"]
        cuts = pose_boundaries(plan, weights) if weights else None
        spec = {"version": 1, "inputs": hashes, "backend": args.backend, "options": flags,
                "format": args.format, "first": first, "end": end, "fps": plan["fps"]}
        if layout:
            # Absolute frame receipts remain valid when a later edit changes the selection.
            del spec["first"], spec["end"]
            spec["version"] = 2
        shared = None
        if args.shared_map_mib:
            shared = SharedMaps(root, plan, args.shared_map_mib * 1024 * 1024)
            spec["shared_maps"] = {"mib": args.shared_map_mib,
                                   "identity": hashlib.sha256(encode(shared.files)).hexdigest()}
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

        def render_range(start, stop, key, wait):
            nonlocal rendered

            def execute(low, high, map_args):
                response = invoke([*command, "--frames", str(low), str(high), *map_args], env)
                seq = response.get("sequence", {})
                if not isinstance(seq, dict) or (seq.get("first"), seq.get("end"),
                                                 seq.get("completed")) != (low, high, high - low):
                    raise ValueError("incomplete frame range")
                if snapshot() != before:
                    raise ValueError("inputs changed during rendering")

            if key is None:
                execute(start, stop, [])
            else:
                shared.render(key, stage, execute, start, stop, count, wait)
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

        def process(low, high, wait):
            nonlocal assigned
            initial = rendered
            for start, stop in missing(low, high, ready):
                if args.verify_only:
                    raise ValueError(f"missing frame {start}")
                if shared:
                    offset = layout.offset(start) if layout else 0
                    for a, b, key in shared.segments(start - offset, stop - offset):
                        # Only defer before this chunk publishes any work.
                        # Replaying a partial chunk would double count it.
                        render_range(a + offset, b + offset, key, wait or rendered != initial)
                else:
                    render_range(start, stop, None, wait)
            assigned += high - low
            return rendered - initial

        assisted = schedule(root, first, end, args, process, cuts, layout)
        if snapshot() != before:
            raise ValueError("inputs changed during the job")
        result = {"job": job, "assigned": assigned, "rendered": rendered,
                  "verified": assigned - rendered, "worker": index, "workers": count}
        if shared:
            result["shared_maps"] = {"selected": len(shared.files), "bytes": sum(shared.files.values()),
                                     "built": shared.built, "loaded": shared.loaded}
        if cuts:
            start, before_poses = cuts[index]
            stop, after_poses = cuts[index + 1]
            if layout:
                result["primary"] = {"ranges": list(layout.expand([(start, stop)])),
                                     "poses": after_poses - before_poses}
            else:
                result["primary"] = {"first": start, "end": stop, "poses": after_poses - before_poses}
        if args.balance:
            result["assisted"] = assisted
        return result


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
    parser.add_argument("--edit", type=Path, help="render just this job's PNG ranges used by an edit list")
    parser.add_argument("--orbit-map-in", type=Path)
    parser.add_argument("--shared-map-mib", type=int,
                        help="disk budget for sharing reusable orbit maps between chunks and workers")
    parser.add_argument("--chunk-size", type=int, default=24, help="frames per invocation (default 24)")
    parser.add_argument("--worker", type=int, nargs=2, default=(0, 1), metavar=("INDEX", "COUNT"))
    parser.add_argument("--worker-weights", type=int, nargs="+", metavar="WEIGHT",
                        help="partition planned samples by relative worker speeds, one integer per worker")
    parser.add_argument("--balance", action="store_true",
                        help="claim missing peer chunks using shared byte-range locks")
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
