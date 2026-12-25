#!/usr/bin/env python3
"""Build, verify and stage a local Sirius release."""

from __future__ import annotations

import argparse
from collections.abc import Callable, Iterator
from contextlib import contextmanager, suppress
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import time
import uuid
import zipfile
import zlib

from operator_process import operator_interrupts, run_command


ROOT = Path(__file__).resolve().parents[1]
DIAGNOSTIC_TAIL_BYTES = 4096


def failure_fields(error: BaseException) -> dict:
    fields = {"detail": str(error) or type(error).__name__}
    if isinstance(error, subprocess.CalledProcessError) and error.output:
        try:
            report = json.loads(error.output)
        except ValueError:
            report = None
        if isinstance(report, dict) and report.get("success") is False:
            reason = report.get("error")
            if isinstance(reason, str) and reason:
                fields["detail"] = reason
            failure = report.get("failure")
            keys = ("domain", "operation", "detail")
            if isinstance(failure, dict) and all(isinstance(failure.get(key), str) for key in keys):
                fields["failure"] = {key: failure[key] for key in keys}
    return fields


def source_revision() -> str:
    source_root, revision = subprocess.check_output(
        ["git", "rev-parse", "--show-toplevel", "--verify", "HEAD^{commit}"],
        cwd=ROOT, text=True).splitlines()
    if Path(source_root).resolve() != ROOT:
        raise ValueError("release provisioning must run from a Sirius Git checkout")
    return revision


def file_record(path: Path, staging: Path) -> dict:
    with path.open("rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    published_path = Path("release") / path.relative_to(staging)
    return {"path": published_path.as_posix(),
            "size_bytes": path.stat().st_size, "sha256": digest}


def verify_relocated_render(executable: Path, scratch: Path,
                            stderr_callback: Callable[[bytes], None]) -> dict:
    scratch.mkdir()
    config = scratch / "config.json"
    config.write_text("{}\n", encoding="utf-8")
    image = scratch / "render.ppm"
    width, height = 128, 128
    # Use the installed texture and a fixed scene independent of operator
    # config. The Mandatory gate and native attestations cover Vulkan.
    environment = {key: value for key, value in os.environ.items()
                   if not key.upper().startswith("SIRIUS_")}
    arguments = ["--config", str(config), "--json", "render", "--backend", "cpu",
                 "--metric", "Minkowski", "--no-disk", "--no-bloom", "--starfield", "texture",
                 "--width", str(width), "--height", str(height), "--samples", "1",
                 "--output", str(image)]
    result = run_command([str(executable), *arguments], cwd=scratch,
                         env=environment, stderr_callback=stderr_callback)
    status = json.loads(result.stdout)
    if (not isinstance(status, dict) or status.get("success") is not True
            or status.get("state") != "Complete" or status.get("output") != str(image)):
        raise ValueError("relocated Sirius did not report a completed render at the expected path")
    if image.is_symlink() or not image.is_file():
        raise ValueError("relocated Sirius did not produce a regular PPM image")

    # Match Sirius's binary P6 writer and require one complete RGB raster.
    header = f"P6\n{width} {height}\n255\n".encode("ascii")
    size = len(header) + width * height * 3
    with image.open("rb") as source:
        raster = source.read(size + 1)
    if len(raster) != size or not raster.startswith(header):
        raise ValueError("relocated Sirius did not produce a complete 128x128 RGB PPM")
    pixels = memoryview(raster)[len(header):]
    if all(pixels[i:i + 3] == pixels[:3] for i in range(3, len(pixels), 3)):
        raise ValueError("relocated Sirius produced a spatially uniform image")
    return {"backend": "cpu", "metric": "Minkowski", "starfield": "texture", "format": "ppm",
            "width": width, "height": height, "samples_per_pixel": 1, "state": status["state"],
            "image_bytes": len(raster), "image_sha256": hashlib.sha256(raster).hexdigest()}


def verify_package(package: Path, installed: Path, executable: Path, staging: Path) -> list[dict]:
    executable_name = executable.relative_to(installed).as_posix()
    files = {}
    directories = set()
    for path in sorted(installed.rglob("*")):
        relative = path.relative_to(installed).as_posix()
        if path.is_symlink():
            raise ValueError(f"verified install contains a symbolic link: {relative}")
        if path.is_dir():
            directories.add(relative)
        elif path.is_file():
            files[relative] = file_record(path, staging)
        else:
            raise ValueError(f"verified install contains an unexpected entry: {relative}")

    try:
        with zipfile.ZipFile(package) as archive:
            names = [member.filename for member in archive.infolist() if not member.is_dir()]
            entries = [name for name in names if name == executable_name
                       or name.endswith("/" + executable_name)]
            if len(entries) != 1:
                raise ValueError("release ZIP must contain exactly one Sirius executable")
            prefix = entries[0][:-len(executable_name)]
            if prefix not in ("", f"{package.stem}/"):
                raise ValueError("release ZIP has an unexpected package root")

            seen = set()
            for member in archive.infolist():
                name = member.filename
                if name != member.orig_filename or name in seen or not name.startswith(prefix):
                    raise ValueError(f"release ZIP has a duplicate or misplaced entry: {name}")
                seen.add(name)
                relative = name[len(prefix):]
                mode = member.external_attr >> 16
                if member.is_dir():
                    if (stat.S_IFMT(mode) not in (0, stat.S_IFDIR)
                            or relative != "" and relative[:-1] not in directories):
                        raise ValueError(f"release ZIP has an unexpected directory: {name}")
                    continue
                expected = files.get(relative)
                if expected is None or stat.S_IFMT(mode) not in (0, stat.S_IFREG):
                    raise ValueError(f"release ZIP has an unexpected file: {name}")
                if relative == executable_name and os.name != "nt" and not mode & stat.S_IXUSR:
                    raise ValueError("release ZIP does not preserve the Sirius executable bit")
                if member.file_size != expected["size_bytes"]:
                    raise ValueError(f"release ZIP file differs from the verified install: {name}")
                with archive.open(member) as stream:
                    if hashlib.file_digest(stream, "sha256").hexdigest() != expected["sha256"]:
                        raise ValueError(
                            f"release ZIP file differs from the verified install: {name}")
            if len(names) != len(files):
                raise ValueError("release ZIP is missing files from the verified install")
    except (zipfile.BadZipFile, EOFError, RuntimeError, zlib.error) as error:
        raise ValueError(f"release ZIP cannot be read: {error}") from error

    return list(files.values())


def provision(preset: str, attestations: Path, output: Path,
              software_vulkan_bundle: Path | None, *, json_logs: bool = False) -> None:
    revision: str | None = None
    run_id = uuid.uuid4().hex
    staging = output / ".staging"
    release = output / "release"
    build = ROOT / "bin" / preset
    source_error = None
    try:
        revision = source_revision()
    except (OSError, ValueError, subprocess.CalledProcessError, KeyboardInterrupt) as error:
        source_error = error

    def event_line(event: str, **fields) -> str:
        row = {"schema": "sirius-provision-v1", "event": event,
               "timestamp": datetime.now(timezone.utc).isoformat(timespec="milliseconds"),
               "run_id": run_id, "revision": revision, "preset": preset, **fields}
        return json.dumps(row, ensure_ascii=True)

    stream_events = json_logs
    diagnostic_stream = sys.stderr if json_logs else sys.stdout
    diagnostic_tail = bytearray()

    def discard_pending_output(stream) -> None:
        with suppress(OSError, ValueError), open(os.devnull, "w") as sink:
            os.dup2(sink.fileno(), stream.fileno())

    def forward(line: str) -> None:
        nonlocal stream_events
        if not stream_events:
            return
        try:
            print(line, flush=True)
        except OSError:
            # Windows reports a closed pipe as EINVAL, not BrokenPipeError.
            # The on-disk journal remains authoritative after a reader exits.
            stream_events = False
            discard_pending_output(sys.stdout)

    def forward_diagnostics(data: bytes) -> None:
        nonlocal diagnostic_stream
        diagnostic_tail.extend(data)
        del diagnostic_tail[:-DIAGNOSTIC_TAIL_BYTES]
        if diagnostic_stream is None:
            return
        try:
            if hasattr(diagnostic_stream, "buffer"):
                diagnostic_stream.buffer.write(data)
            else:
                diagnostic_stream.write(data.decode("utf-8", errors="replace"))
            diagnostic_stream.flush()
        except (OSError, ValueError):
            discard_pending_output(diagnostic_stream)
            diagnostic_stream = None

    try:
        output.mkdir(parents=True, exist_ok=False)
        event_log = (output / "events.jsonl").open("x", encoding="utf-8", newline="\n")
    except (OSError, KeyboardInterrupt) as error:
        if json_logs:
            stopped = isinstance(error, KeyboardInterrupt)
            forward(event_line("provision.started"))
            forward(event_line("provision.finished", phase="prepare-output",
                               status="interrupted" if stopped else "failed",
                               exit_code=getattr(error, "returncode", 130) if stopped else 1,
                               **failure_fields(error)))
        raise

    with event_log:
        def record(event: str, **fields) -> None:
            line = event_line(event, **fields)
            print(line, file=event_log, flush=True)
            forward(line)

        phase: str | None = "prepare-source"

        @contextmanager
        def step(name: str) -> Iterator[None]:
            nonlocal phase
            phase = name
            diagnostic_tail.clear()
            start = time.monotonic_ns()
            record("step.started", phase=name)
            if not json_logs:
                print(f"Sirius release | {name}", flush=True)
            try:
                yield
            except (OSError, ValueError, subprocess.CalledProcessError, KeyboardInterrupt) as error:
                status = "interrupted" if isinstance(error, KeyboardInterrupt) else "failed"
                record("step.finished", phase=name, status=status,
                       duration_ms=(time.monotonic_ns() - start) // 1_000_000,
                       exit_code=getattr(error, "returncode", None), **failure_fields(error))
                raise
            record("step.finished", phase=name, status="passed", exit_code=0,
                   duration_ms=(time.monotonic_ns() - start) // 1_000_000)
            phase = None

        def run(command: list[str], *, cwd: Path = ROOT,
                capture: bool = False) -> subprocess.CompletedProcess[bytes]:
            if capture:
                return run_command(command, cwd=cwd, stderr_callback=forward_diagnostics)
            return run_command(command, cwd=cwd, output_callback=forward_diagnostics)

        record("provision.started")
        owns_staging = False
        try:
            if source_error is not None:
                raise source_error
            phase = "prepare-output"
            staging.mkdir()
            owns_staging = True
            configure = ["cmake", "--preset", preset, "-DSIRIUS_ALIGNMENT_MODE=release",
                         "-DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON",
                         "-DSIRIUS_PREVIEW_PACKAGE=OFF",
                         f"-DSIRIUS_ATTESTATION_ROOT={attestations}",
                         f"-DSIRIUS_SOFTWARE_VULKAN_BUNDLE={software_vulkan_bundle or ''}"]
            if preset == "windows-msvc":
                configure.append("-DCMAKE_CONFIGURATION_TYPES=Release")
            with step("configure"):
                run(configure)
            with step("mandatory"):
                run(["cmake", "--build", "--preset", preset, "--config", "Release",
                     "--target", "RunMandatoryTests"])
            installed = staging / "installed"
            with step("install"):
                install = staging / "install-work"
                run(["cmake", "--install", str(build), "--config", "Release",
                     "--prefix", str(install)])
                install.rename(installed)
            installed_binary = installed / "bin" / ("sirius.exe" if os.name == "nt" else "sirius")
            readiness = staging / "readiness.json"
            with step("relocated-readiness"):
                result = run([str(installed_binary), "--json", "info", "readiness"],
                             cwd=output, capture=True)
                status = json.loads(result.stdout)
                authority = status.get("ultimate_ideal") if isinstance(status, dict) else None
                if (not isinstance(authority, dict) or status.get("release_ready") is not True
                        or authority.get("source_revision") != revision):
                    raise ValueError("installed Sirius did not report release readiness")
                readiness.write_bytes(result.stdout)
            with step("relocated-render"):
                render_scratch = staging / "render-check"
                render = verify_relocated_render(installed_binary, render_scratch,
                                                 forward_diagnostics)
                shutil.rmtree(render_scratch)
            package_stage = staging / "package"
            with step("package"):
                run(["cpack", "--config", str(build / "CPackConfig.cmake"),
                     "-C", "Release", "-G", "ZIP", "-B", str(package_stage)])
                packages = sorted(package_stage.glob("*.zip"))
                if len(packages) != 1 or packages[0].stat().st_size == 0:
                    raise ValueError("CPack did not produce one nonempty release ZIP")
                package = staging / packages[0].name
                packages[0].rename(package)
                shutil.rmtree(package_stage)
            with step("verify-package"):
                installed_files = verify_package(package, installed, installed_binary, staging)
            with step("publish"):
                manifest = {"schema": "sirius-provisioned-release-v1", "run_id": run_id,
                            "revision": revision, "preset": preset,
                            "artifacts": [file_record(path, staging) for path in
                                          (package, installed_binary, readiness)],
                            "installed_files": installed_files, "relocated_render": render}
                manifest_path = staging / "manifest.json"
                manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
                expected = {package, readiness, installed, manifest_path}
                differences = set(staging.iterdir()) ^ expected
                if differences:
                    names = ", ".join(sorted(path.name for path in differences))
                    raise ValueError(f"release staging has missing or unexpected entries ({names})")
                if os.path.lexists(release):
                    raise FileExistsError(f"release publication destination exists: {release}")
                staging.rename(release)
                owns_staging = False
            record("provision.finished", status="passed", exit_code=0)
        except (OSError, ValueError, subprocess.CalledProcessError, KeyboardInterrupt) as error:
            if owns_staging:
                shutil.rmtree(staging, ignore_errors=True)
            stopped = isinstance(error, KeyboardInterrupt)
            diagnostics = ({"diagnostic_tail": diagnostic_tail.decode("utf-8", errors="replace")}
                           if diagnostic_tail else {})
            record("provision.finished", status="interrupted" if stopped else "failed",
                   phase=phase, exit_code=getattr(error, "returncode", 130) if stopped else 1,
                   **failure_fields(error), **diagnostics)
            raise


def main() -> int:
    presets = json.loads((ROOT / "CMakePresets.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preset", required=True,
                        choices=[item["name"] for item in presets["buildPresets"]])
    parser.add_argument("--attestations", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="new release output directory")
    parser.add_argument("--software-vulkan-bundle", type=Path)
    parser.add_argument("--json", action="store_true",
                        help="stream lifecycle JSON Lines to stdout and diagnostics to stderr")
    args = parser.parse_args()
    try:
        bundle = args.software_vulkan_bundle
        with operator_interrupts():
            provision(args.preset, args.attestations.resolve(), args.output.resolve(),
                      bundle.resolve() if bundle else None, json_logs=args.json)
    except KeyboardInterrupt as error:
        return getattr(error, "returncode", 130)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"Sirius release failed: {failure_fields(error)['detail']}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
