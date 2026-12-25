#!/usr/bin/env python3
"""Produce Radeon 780M, IMAX and native viewer evidence on Windows.

Starting point: a verified record from validate-native-runtime.py for the same
clean revision. Each stage below is an explicit command and is kept once it
succeeds, so a later command resumes the bundle:

  prepare --record attestation.json --output DIR   no rendering
  render  --output DIR     precision ladder, 1920x1080 and 5616x4096 frames
  viewer  --output DIR     real window, Windows keyboard, drag and wheel input
  seal    --output DIR     verify and write physical-attestation.json
  status  --output DIR

Renders run at idle priority. One interrupted frame restarts from its first ray.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

import reuse_qualification_evidence as reuse
from operator_process import ProcessTree, lower_priority, operator_interrupts

ROOT = Path(__file__).resolve().parents[1]
IDLE_PRIORITY_CLASS = 0x40
MINIMUM_FREE_BYTES = 2 * 1024 ** 3
SESSION = "session.state"
UPSTREAM = "upstream-attestation.state"
RECORD = "physical-attestation.json"
MEASUREMENTS = "physical-measurements.log"
SCENE = {
    "metric": "Kerr",
    "spin": 0.9,
    "samples_per_pixel": 4,
    "field_of_view": 60.0,
    "disk_enabled": False,
    "ray_bundles": True,
    "point_starfield": True,
    "star_catalogue_minimum": 100000,
    "point_brightness_scale": 100.0,
    "point_seed": 42,
    "point_min_distance_pc": 1.0,
    "point_max_distance_pc": 10000.0,
    "camera_beta": [0.1, 0.02, -0.01],
    "lens": "ThinLens",
    "focal_length": 50.0,
    "aperture": 2.8,
    "focus_distance": 30.0,
}
KERR = ["render", "--backend", "vulkan", "-m", "Kerr", "-a", "0.9", "-s", "4",
        "-d", "30", "-i", "80", "--fov", "60"]
GOVERNED = KERR + ["--no-disk", "--beams", "--starfield", "point",
                   "--camera-beta", "0.1,0.02,-0.01", "--lens", "ThinLens",
                   "--focal-length", "50", "--aperture", "2.8", "--focus-distance", "30"]
# Stage name, image, width, height, claim. Cheapest first, so faults show early.
RENDERS = (
    ("rung-fp32", "kerr_fp32.png", 512, 512, None),
    ("rung-fp32-comp", "kerr_fp32-comp.png", 512, 512, None),
    ("rung-fp64", "kerr_fp64.png", 512, 512, None),
    ("render-1080p", "kerr_governed_1080p.png", 1920, 1080, "p3_render_1080p"),
    ("render-imax", "kerr_governed.png", 5616, 4096, "imax_render"),
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def native_producer():
    spec = importlib.util.spec_from_file_location(
        "sirius_native_runtime", ROOT / "scripts" / "validate-native-runtime.py")
    require(spec is not None and spec.loader is not None, "native producer is unavailable")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def record_of(path: Path) -> dict:
    return {"path": path.name, "bytes": path.stat().st_size, "sha256": reuse.sha256(path)}


def write_json(path: Path, value: dict) -> None:
    pending = path.with_name(path.name + ".pending")
    pending.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    os.replace(pending, path)


def read_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


class Measured:
    """One child tree at idle priority, its output, wall time and Job Object peak."""

    def __init__(self, command: list[str], log: Path, environment: dict[str, str]):
        self.command, self.log, self.environment = command, log, environment
        self.wall_seconds = 0.0
        self.peak_job_bytes = 0

    def __enter__(self):
        self.tree = ProcessTree()
        self.output = self.log.open("wb")
        try:
            self.started = time.monotonic()
            self.child = subprocess.Popen(
                self.command, cwd=ROOT, env=self.environment, stdout=self.output,
                stderr=subprocess.STDOUT,
                creationflags=ProcessTree.CREATE_SUSPENDED | IDLE_PRIORITY_CLASS)
            self.tree.adopt(self.child)
        except BaseException:
            if hasattr(self, "child"):
                self.child.kill()
            self.output.close()
            self.tree.close()
            raise
        return self

    def wait(self, timeout: float | None = None) -> int:
        # Short sleeps keep Ctrl+C deliverable while the child runs.
        deadline = None if timeout is None else time.monotonic() + timeout
        while self.child.poll() is None:
            require(deadline is None or time.monotonic() < deadline,
                    f"child did not exit within {timeout} seconds")
            time.sleep(.1)
        return self.child.returncode

    def __exit__(self, kind, value, traceback):
        self.wall_seconds = max(time.monotonic() - self.started, 1e-3)
        try:
            # Stops a viewer or render left running by a failure or interrupt.
            self.tree.stop()
            self.child.wait()
            self.peak_job_bytes = self.tree.peak_bytes()
        finally:
            self.output.close()
            self.tree.close()


def completed_stage(output: Path, name: str, binding: dict) -> dict | None:
    """A kept stage, only if it was measured from exactly this authority."""
    state = output / f"stage-{name}.state"
    if not state.exists():
        return None
    record = read_json(state)
    require(record.get("binding") == binding,
            f"kept stage {name} belongs to a different revision, candidate, device or command; "
            "prepare a new bundle")
    for file, expected in record["files"].items():
        path = output / file
        require(path.is_file() and record_of(path) == expected,
                f"kept stage {name} was altered: {file}")
    return record


def run_stage(output: Path, name: str, binding: dict, command: list[str],
              environment: dict[str, str], image: str, *, may_decline: bool = False) -> dict:
    kept = completed_stage(output, name, binding)
    if kept:
        print(f"{name}: already recorded", flush=True)
        return kept
    require(shutil.disk_usage(output).free >= MINIMUM_FREE_BYTES,
            "the output volume has less than 2 GiB free")
    target, log = output / image, output / f"{name}.log"
    target.unlink(missing_ok=True)  # Left by an attempt that recorded nothing.
    print(f"{name}: started; output in {log}", flush=True)
    with Measured(command, log, environment) as run:
        code = run.wait()
    declined = may_decline and code != 0 and not target.exists()
    require(declined or (code == 0 and target.is_file() and target.stat().st_size > 0),
            f"{name} failed with exit code {code}; see {log}")
    files = [log] if declined else [log, target]
    record = {"binding": binding, "exit_code": code, "declined": declined,
              "wall_seconds": run.wall_seconds, "peak_job_bytes": run.peak_job_bytes,
              "files": {path.name: record_of(path) for path in files}}
    write_json(output / f"stage-{name}.state", record)
    return record


class Session:
    """The prepared bundle and the live host, rechecked before any stage runs."""

    def __init__(self, output: Path, *, live: bool = True):
        self.output = output.resolve()
        require((self.output / SESSION).is_file(), "run the prepare command first")
        self.session = read_json(self.output / SESSION)
        upstream_path = self.output / UPSTREAM
        require(reuse.sha256(upstream_path) == self.session["upstream_sha256"],
                "the upstream record copy changed")
        self.upstream = read_json(upstream_path)
        self.native = native_producer()
        self.revision = self.upstream["source_revision"]
        self.device = self.upstream["device"]
        self.candidate = self.native.executable_for(self.native.profile_for_host("win32"))
        self.binding = {"revision": self.revision, "device": self.device,
                        "candidate": self.upstream["claims"]["qualification_executable"]["sha256"]}
        self.environment = os.environ.copy()
        self.environment["SIRIUS_VULKAN_DEVICE"] = str(self.device["index"])
        for name in ("SIRIUS_PRECISION", "SIRIUS_MEMORY_BUDGET_MB", "SIRIUS_RESOURCE_DIR",
                     "SIRIUS_BACKEND", "SIRIUS_VIEWER_INPUT_TRANSCRIPT"):
            self.environment.pop(name, None)
        if live:
            self.check_host()

    def check_host(self) -> None:
        self.native.clean_source_revision(self.revision)
        reuse.verify_current_volume(self.candidate, self.upstream,
                                    self.upstream["artifacts"], self.output / UPSTREAM)
        inventory, selected = reuse.select_live_device(
            self.candidate, self.device["index"], None)
        reuse.verify_live_identity(self.upstream, self.revision, inventory, selected)


def prepare(args: argparse.Namespace) -> None:
    native = native_producer()
    revision = native.clean_source_revision()
    candidate = native.executable_for(native.profile_for_host(sys.platform))
    output = args.output.resolve()
    result = reuse.prepare_reuse(args.record, candidate, output, revision, args.device_pattern)
    shutil.copyfile(args.record.resolve(), output / UPSTREAM)
    write_json(output / SESSION, {"upstream_sha256": reuse.sha256(output / UPSTREAM)})
    print(json.dumps(result, sort_keys=True))


def render(args: argparse.Namespace) -> None:
    session = Session(args.output)
    for name, image, width, height, claim in RENDERS:
        command = [str(session.candidate), *(GOVERNED if claim else KERR),
                   "-w", str(width), "-h", str(height), "-o", str(session.output / image)]
        environment = dict(session.environment)
        settings = ({"SIRIUS_MEMORY_BUDGET_MB": "2048"} if claim
                    else {"SIRIUS_PRECISION": name.removeprefix("rung-")})
        environment.update(settings)
        session.check_host()
        run_stage(session.output, name, {**session.binding, "command": command,
                                         "environment": settings},
                  command, environment, image,
                  may_decline=name == "rung-fp64" and not session.device["supports_fp64"])


def complete_lines(path: Path) -> list[str]:
    if not path.is_file():
        return []
    text = path.read_text(encoding="utf-8", errors="replace")
    return text[:text.rfind("\n") + 1].splitlines()


def initial_generation(lines: list[str]) -> int | None:
    values = [int(line.split()[1].split("=")[1]) for line in lines
              if line.startswith("tile-preview-published generation=")]
    return values[-1] if values else None


def replacement_published(lines: list[str], initial: int) -> bool:
    scrolled = False
    for line in lines:
        scrolled = scrolled or line.startswith("pointer-callback kind=scroll ")
        if scrolled and line.startswith("tile-preview-published generation="):
            if initial_generation([line]) > initial:
                return True
    return False


def check_transcript(lines: list[str]) -> int:
    """Every required callback and frame; returns the published frame count."""
    frames = sum(line.startswith("frame-published backend=Vulkan ") for line in lines)
    for label, present in (
        ("window creation", any(line.startswith("window-created ") for line in lines)),
        ("progressive Vulkan frame", frames > 0),
        ("W press", any(line.startswith("keyboard-callback key=87 action=press")
                        for line in lines)),
        ("W release", any(line.startswith("keyboard-callback key=87 action=release")
                          for line in lines)),
        ("cursor drag", any(line.startswith("pointer-callback kind=cursor ")
                            and line.endswith("dragging=true") for line in lines)),
        ("scroll", any(line.startswith("pointer-callback kind=scroll ") for line in lines)),
    ):
        require(present, f"viewer transcript records no {label}")
    return frames


def viewer_session(command: list[str], environment: dict[str, str], transcript: Path, log: Path,
                   desktop, *, window_seconds: float = 30, frame_seconds: float = 600) -> Measured:
    transcript.unlink(missing_ok=True)
    environment = {**environment, "SIRIUS_VIEWER_INPUT_TRANSCRIPT": str(transcript)}

    with Measured(command, log, environment) as run:
        def until(ready, seconds, failure):
            deadline = time.monotonic() + seconds
            while True:
                value = ready()
                if value:
                    return value
                require(run.child.poll() is None, f"viewer exited early: {failure}; see {log}")
                require(time.monotonic() < deadline, f"{failure} within {seconds} seconds")
                time.sleep(.1)

        window = until(lambda: desktop.find_window(run.tree), window_seconds,
                       "no visible Sirius viewer window appeared")
        desktop.focus(window)
        until(lambda: any(line.startswith("frame-published backend=Vulkan ")
                          for line in complete_lines(transcript)),
              frame_seconds, "no Vulkan frame was published")
        before = complete_lines(transcript)
        initial = initial_generation(before)
        require(initial is not None, "viewer recorded no initial tile generation")
        desktop.key(window, "w")
        desktop.drag(window)
        desktop.scroll(window)
        until(lambda: replacement_published(complete_lines(transcript)[len(before):], initial),
              frame_seconds, "no replacement tile followed the input")
        desktop.key(window, "escape")
        require(run.wait(frame_seconds) == 0, "viewer exited unsuccessfully after native input")
    check_transcript(complete_lines(transcript))
    return run


def viewer(args: argparse.Namespace) -> None:
    from viewer_win32 import Desktop

    session = Session(args.output)
    command = [str(session.candidate), "view", "--backend", "vulkan",
               "--width", "1024", "--height", "768"]
    binding = {**session.binding, "command": command}
    if completed_stage(session.output, "viewer", binding):
        print("viewer: already recorded")
        return
    transcript = session.output / "viewer-input.log"
    log = session.output / "viewer-session.log"
    print("viewer: leave the keyboard and mouse alone until the window closes", flush=True)
    run = viewer_session(command, session.environment, transcript, log, Desktop())
    write_json(session.output / "stage-viewer.state", {
        "binding": binding, "wall_seconds": run.wall_seconds,
        "peak_job_bytes": run.peak_job_bytes,
        "files": {path.name: record_of(path) for path in (transcript, log)}})


def kept_stages(session: Session) -> dict[str, dict]:
    stages = {}
    for state in sorted(session.output.glob("stage-*.state")):
        name = state.name.removeprefix("stage-").removesuffix(".state")
        binding = read_json(state)["binding"]
        require(all(binding.get(key) == value for key, value in session.binding.items()),
                f"kept stage {name} belongs to a different authority")
        stages[name] = completed_stage(session.output, name, binding)
    return stages


def build_document(upstream: dict, stages: dict[str, dict], output: Path) -> dict:
    """Claim only the domains whose stages all completed."""
    rendered = all(name in stages for name, *_ in RENDERS)
    viewed = "viewer" in stages
    require(rendered or viewed, "no physical stage has completed; nothing to seal")
    claims = dict(upstream["claims"])
    artifacts = dict(upstream["artifacts"])
    domains = ["windows-native-vulkan"]
    measured = [f"== bundle sealed for revision {upstream['source_revision']}"]

    def include(name: str) -> dict:
        stage = stages[name]
        artifacts.update(stage["files"])
        measured.append(f"== measured stage={name} wall_seconds={stage['wall_seconds']:.3f} "
                        f"peak_job_bytes={stage['peak_job_bytes']}")
        return stage

    if rendered:
        domains += ["physical-radeon-780m", "physical-imax-5616x4096"]
        claims["fp64_supported"] = upstream["device"]["supports_fp64"]
        for name, _, width, height, claim in RENDERS:
            stage = include(name)
            if claim:
                claims[claim] = {
                    "width": width, "height": height, "memory_budget_mib": 2048,
                    "wall_seconds": stage["wall_seconds"],
                    "peak_job_bytes": stage["peak_job_bytes"], "scene": SCENE}
    if viewed:
        domains.append("viewer-native-window-input")
        stage = include("viewer")
        frames = check_transcript(complete_lines(output / "viewer-input.log"))
        claims["viewer"] = {
            "backend": "Vulkan", "window_created": True, "frame_observed": True,
            "published_frame_count": frames, "keyboard_event_observed": True,
            "pointer_event_observed": True, "wall_seconds": stage["wall_seconds"],
            "peak_job_bytes": stage["peak_job_bytes"]}
    log = output / MEASUREMENTS
    log.write_text("\n".join(measured) + "\n", encoding="utf-8")
    artifacts[log.name] = record_of(log)
    return {**upstream, "domains": domains, "claims": claims, "artifacts": artifacts,
            "completed_utc": datetime.now(timezone.utc).isoformat()}


def seal(args: argparse.Namespace) -> None:
    session = Session(args.output)
    document = build_document(session.upstream, kept_stages(session), session.output)
    cases = list(ET.parse(session.output / "native-runtime-tests.xml").getroot().iter("testcase"))
    require(cases and not any(case.find(tag) is not None for case in cases
                              for tag in ("failure", "error", "skipped")),
            "the upstream JUnit estate is not completely green")
    target = session.output / RECORD
    verifier = reuse.load_verifier()
    verifier.verify_document_against_source(document, target, ROOT)
    write_json(target, document)
    session.native.clean_source_revision(session.revision)
    print(f"physical attestation recorded and verified: {target}")
    print(f"domains: {', '.join(document['domains'])}")


def status(args: argparse.Namespace) -> None:
    stages = kept_stages(Session(args.output, live=False))
    for name in [name for name, *_ in RENDERS] + ["viewer"]:
        stage = stages.get(name)
        print(f"{name}: " + ("pending" if stage is None else
                             f"{stage['wall_seconds']:.0f} s, "
                             f"peak {stage['peak_job_bytes'] / 1024 ** 3:.2f} GiB"))


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for name, action in (("prepare", prepare), ("render", render), ("viewer", viewer),
                         ("seal", seal), ("status", status)):
        command = commands.add_parser(name)
        command.set_defaults(action=action)
        command.add_argument("--output", type=Path, required=True)
        if name == "prepare":
            command.add_argument("--record", type=Path, required=True)
            command.add_argument("--device-pattern")
    args = parser.parse_args(argv)
    try:
        require(sys.platform == "win32", "physical evidence is produced on native Windows only")
        with operator_interrupts():
            lower_priority()
            args.action(args)
    except KeyboardInterrupt as interrupt:
        parser.exit(getattr(interrupt, "returncode", 130),
                    "physical attestation: interrupted; completed stages are kept\n")
    except (OSError, ValueError, KeyError, json.JSONDecodeError,
            subprocess.SubprocessError) as error:
        parser.exit(1, f"physical attestation: {error}\n")


if __name__ == "__main__":
    main()
