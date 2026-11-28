#!/usr/bin/env python3
"""Build, verify and stage a local Sirius release."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import uuid


ROOT = Path(__file__).resolve().parents[1]


def file_record(path: Path, root: Path) -> dict:
    with path.open("rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    return {"path": path.relative_to(root).as_posix(),
            "size_bytes": path.stat().st_size, "sha256": digest}


def provision(preset: str, attestations: Path, output: Path,
              software_vulkan_bundle: Path | None) -> None:
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    run_id = uuid.uuid4().hex
    output.mkdir(parents=True, exist_ok=False)
    staging = output / ".staging"
    staging.mkdir()
    release = output / "release"
    build = ROOT / "bin" / preset

    with (output / "events.jsonl").open("x", encoding="utf-8", newline="\n") as events:
        def record(event: str, **fields) -> None:
            row = {"schema": "sirius-provision-v1", "event": event,
                   "timestamp": datetime.now(timezone.utc).isoformat(timespec="milliseconds"),
                   "run_id": run_id, "revision": revision, "preset": preset, **fields}
            print(json.dumps(row, ensure_ascii=True), file=events, flush=True)

        def step(phase: str, command: list[str], *, cwd: Path = ROOT,
                 readiness: Path | None = None) -> None:
            start = time.monotonic_ns()
            record("step.started", phase=phase)
            print(f"Sirius release | {phase}", flush=True)
            try:
                result = subprocess.run(command, cwd=cwd, check=False,
                                        stdout=subprocess.PIPE if readiness else None)
                if readiness:
                    readiness.write_bytes(result.stdout)
                result.check_returncode()
                if readiness:
                    status = json.loads(result.stdout)
                    authority = status.get("ultimate_ideal") if isinstance(status, dict) else None
                    if not isinstance(authority, dict) or status.get("release_ready") is not True \
                            or authority.get("source_revision") != revision:
                        raise ValueError("installed Sirius did not report release readiness")
            except (OSError, ValueError, subprocess.CalledProcessError) as error:
                record("step.finished", phase=phase, status="failed",
                       duration_ms=(time.monotonic_ns() - start) // 1_000_000,
                       exit_code=getattr(error, "returncode", None), detail=str(error))
                raise
            record("step.finished", phase=phase, status="passed", exit_code=result.returncode,
                   duration_ms=(time.monotonic_ns() - start) // 1_000_000)

        record("provision.started")
        try:
            configure = ["cmake", "--preset", preset, "-DSIRIUS_ALIGNMENT_MODE=release",
                         "-DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON",
                         f"-DSIRIUS_ATTESTATION_ROOT={attestations}",
                         f"-DSIRIUS_SOFTWARE_VULKAN_BUNDLE={software_vulkan_bundle or ''}"]
            if preset == "windows-msvc":
                configure.append("-DCMAKE_CONFIGURATION_TYPES=Release")
            step("configure", configure)
            step("mandatory", ["cmake", "--build", "--preset", preset, "--config", "Release",
                               "--target", "RunMandatoryTests"])
            stage_release = staging / "release"
            install = stage_release / "installed"
            step("install", ["cmake", "--install", str(build), "--config", "Release",
                             "--prefix", str(install)])
            package_stage = staging / "package"
            step("package", ["cpack", "--config", str(build / "CPackConfig.cmake"),
                             "-C", "Release", "-G", "ZIP", "-B", str(package_stage)])
            packages = sorted(package_stage.glob("*.zip"))
            if len(packages) != 1 or packages[0].stat().st_size == 0:
                raise ValueError("CPack did not produce one nonempty release ZIP")
            package = stage_release / packages[0].name
            packages[0].rename(package)

            stage_release.rename(release)
            installed_binary = release / "installed" / "bin" / (
                "sirius.exe" if os.name == "nt" else "sirius")
            readiness = release / "readiness.json"
            step("relocated-readiness", [str(installed_binary), "--json", "info", "readiness"],
                 cwd=output, readiness=readiness)
            manifest = {"schema": "sirius-provisioned-release-v1", "run_id": run_id,
                        "revision": revision, "preset": preset,
                        "artifacts": [file_record(path, output) for path in
                                      (release / package.name, installed_binary, readiness)]}
            (release / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                                   encoding="utf-8")
            shutil.rmtree(staging)
            record("provision.finished", status="passed")
        except (OSError, ValueError, subprocess.CalledProcessError, KeyboardInterrupt) as error:
            shutil.rmtree(release, ignore_errors=True)
            shutil.rmtree(staging, ignore_errors=True)
            record("provision.finished", status="interrupted" if isinstance(error, KeyboardInterrupt)
                   else "failed", detail=str(error))
            raise


def main() -> int:
    presets = json.loads((ROOT / "CMakePresets.json").read_text(encoding="utf-8"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preset", required=True,
                        choices=[item["name"] for item in presets["buildPresets"]])
    parser.add_argument("--attestations", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="new release output directory")
    parser.add_argument("--software-vulkan-bundle", type=Path)
    args = parser.parse_args()
    try:
        bundle = args.software_vulkan_bundle
        provision(args.preset, args.attestations.resolve(), args.output.resolve(),
                  bundle.resolve() if bundle else None)
    except KeyboardInterrupt:
        return 130
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"Sirius release failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
