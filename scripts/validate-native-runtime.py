#!/usr/bin/env python3
"""Produce native Windows-Vulkan or macOS-MoltenVK runtime evidence.

This is an external-domain runbook, not a local substitute.  It runs only on
the native host being attested, binds every artifact to a clean Git revision,
and delegates final admission to verify-attestation.py.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from attestation_preflight import inspect_candidate_authority, run_preflight
from attestation_preflight import self_test as preflight_self_test
from reuse_qualification_evidence import self_test as qualification_reuse_self_test
from runtime_identity import capture as capture_runtime_identity
from runtime_identity import self_test as runtime_identity_self_test


ROOT = Path(__file__).resolve().parent.parent
VERIFIER_PATH = ROOT / "scripts" / "verify-attestation.py"
QUALIFICATION_RUNTIME_PRODUCTS = {
    "operating_model": Path("model/operating_model.json"),
    "starfield": Path("assets/Starfield.png"),
    "trace_fp32comp_spv": Path("kernels/trace_fp32comp.spv"),
    "trace_fp64_spv": Path("kernels/trace_fp64.spv"),
    "trace_spv": Path("kernels/trace.spv"),
    "viewer_rdsd003a_fragment": Path("shaders/RDSD003A.frag"),
    "viewer_rdsd003a_vertex": Path("shaders/RDSD003A.vert"),
}
NATIVE_COMPILE_TARGETS = (
    "SiriusAlignmentGate",
    "SiriusSourceGovernance",
    "sirius",
    "sirius_base_tests",
    "sirius_core_tests",
    "sirius_oracle_tests",
    "sirius_backend_tests",
    "sirius_app_tests",
    "sirius_render_tests",
)


@dataclass(frozen=True)
class RuntimeProfile:
    domain: str
    platform: str
    preset: str


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def profile_for_host(host: str) -> RuntimeProfile:
    if host == "win32":
        return RuntimeProfile("windows-native-vulkan", "windows", "windows-msvc")
    if host == "darwin":
        return RuntimeProfile("macos-moltenvk", "macos", "macos")
    raise ValueError(
        "native runtime attestation must run on Windows or macOS, not " + host
    )


def load_verifier():
    spec = importlib.util.spec_from_file_location("sirius_attestation", VERIFIER_PATH)
    require(spec is not None and spec.loader is not None,
            "could not load the attestation verifier")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(
    command: list[str],
    *,
    environment: dict[str, str] | None = None,
    accepted_returncodes: frozenset[int] = frozenset({0}),
    print_output: bool = True,
    live: bool = False,
) -> str:
    print("+ " + " ".join(command), flush=True)
    process = subprocess.run(
        command,
        cwd=ROOT,
        env=environment,
        text=True,
        stdout=None if live else subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    if print_output and process.stdout is not None:
        print(process.stdout, end="", flush=True)
    if process.returncode not in accepted_returncodes:
        raise ValueError(
            f"command failed with exit code {process.returncode}: {' '.join(command)}"
        )
    return process.stdout or ""


def run_frame(command: list[str], *, environment: dict[str, str], transcript: Path,
              header: str) -> str:
    print("+ " + " ".join(command), flush=True)
    with transcript.open("x", encoding="utf-8") as log:
        log.write(header)
        log.flush()
        with subprocess.Popen(command, cwd=ROOT, env=environment, text=True, errors="replace",
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT) as process:
            try:
                assert process.stdout is not None
                for line in process.stdout:
                    log.write(line)
                    log.flush()
                    print(line, end="", flush=True)
                return_code = process.wait()
            except BaseException:
                process.kill()
                raise
    require(return_code == 0,
            f"native Vulkan render failed with exit code {return_code}; see {transcript}")
    return transcript.read_text(encoding="utf-8")[len(header):]


def clean_source_revision(expected_revision: str | None = None) -> str:
    try:
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=normal"],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as error:
        raise ValueError(f"could not inspect the native source worktree: {error}") from error
    require(len(revision) in range(40, 65) and all(c in "0123456789abcdef" for c in revision),
            "native source revision is not a full lowercase hexadecimal revision")
    require(status == "", "native runtime attestation requires a clean source tree")
    if expected_revision is not None:
        require(revision == expected_revision,
                "expected revision differs from the native source worktree")
    return revision


def select_physical_device(
    inventory: dict, profile: RuntimeProfile, device_pattern: str | None
) -> dict:
    require(str(inventory.get("platform", "")).casefold() == profile.platform,
            "binary platform does not match the native attestation profile")
    require(inventory.get("wsl2") is False,
            "native Windows/macOS evidence may not be produced through WSL2")
    vulkan = inventory.get("backends", {}).get("vulkan", {})
    require(vulkan.get("compiled") is True and vulkan.get("available") is True,
            "the native Vulkan backend is not compiled and available")
    devices = vulkan.get("devices")
    require(isinstance(devices, list), "native Vulkan inventory has no device list")
    physical = [
        device for device in devices
        if isinstance(device, dict) and device.get("kind") in {"integrated", "discrete"}
    ]
    if device_pattern:
        pattern = device_pattern.casefold()
        physical = [
            device for device in physical
            if pattern in str(device.get("name", "")).casefold()
        ]
    require(len(physical) == 1,
            "native runtime selection must resolve exactly one physical Vulkan device")
    selected = physical[0]
    driver_identity = " ".join(
        str(selected.get(field, ""))
        for field in ("driver_name", "driver_info")
    ).casefold()
    if profile.domain == "windows-native-vulkan":
        require("dozen" not in driver_identity and "dzn" not in driver_identity,
                "native Windows Vulkan evidence may not use Dozen/dzn")
    else:
        require("moltenvk" in driver_identity,
                "macOS native runtime evidence requires MoltenVK identity")
    require(type(selected.get("index")) is int and selected["index"] >= 0,
            "selected Vulkan device has no valid index")
    return selected


def executable_for(profile: RuntimeProfile) -> Path:
    base = ROOT / "bin" / profile.preset / "src" / "sirius" / "app"
    if profile.platform == "windows":
        return base / "Release" / "sirius.exe"
    return base / "sirius"


def artifact_record(path: Path) -> dict:
    payload = path.read_bytes()
    return {
        "path": path.name,
        "bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }


def copy_qualification_products(resource_root: Path, output: Path) -> list[Path]:
    bundled = []
    for logical_name, relative_path in QUALIFICATION_RUNTIME_PRODUCTS.items():
        source = resource_root / relative_path
        require(source.is_file(), f"qualification product is missing: {source}")
        destination = output / f"qualification-product-{logical_name}"
        shutil.copy2(source, destination)
        bundled.append(destination)
    return bundled


def write_runtime_attestation(args: argparse.Namespace) -> Path:
    profile = profile_for_host(sys.platform)
    for command in ("cmake", "ctest", "git"):
        require(shutil.which(command) is not None,
                f"required native-attestation command is unavailable: {command}")
    revision = clean_source_revision(args.expected_revision)
    provider = None
    if profile.platform == "macos":
        import macos_moltenvk_provider as native_provider

        provider = native_provider.load(revision)
        native_provider.activate(provider)

    run_id = datetime.now(timezone.utc).strftime("%Y%m%d-%H%M%S-%f")
    output = args.output_root.resolve() / run_id
    output.mkdir(parents=True, exist_ok=False)
    inventory_path = output / "device-inventory.json"
    runtime_identity_path = output / "runtime-identity.json"
    report_path = output / "native-runtime-tests.xml"
    ctest_inventory_path = output / "ctest-inventory.json"
    transcript_path = output / "native-runtime-transcript.log"
    frame_path = output / "native-runtime-frame.png"
    attestation_path = output / "attestation.json"
    alignment_receipt_path = output / "alignment_receipt.json"
    mandatory_gate_path = output / "mandatory_gate.json"
    qualification_executable_path = output / "qualification-sirius.bin"
    qualification_gate_junit_path = output / "qualification-gate-junit"
    qualification_gate_log_path = output / "qualification-gate-log"

    configure_command = [
        "cmake",
        "--preset",
        profile.preset,
        "-DSIRIUS_ALIGNMENT_MODE=qualification",
        "-DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON",
    ]
    if profile.platform == "windows":
        configure_command.append("-DCMAKE_CONFIGURATION_TYPES=Release")
    run(configure_command, live=True)
    # Compile the complete strict topology without invoking the ALL Mandatory
    # target. Existing generators, governance and GTest discovery still run.
    run(["cmake", "--build", "--preset", profile.preset,
         "--target", *NATIVE_COMPILE_TARGETS], live=True)
    binary = executable_for(profile)
    require(binary.is_file(), f"native Sirius executable is missing: {binary}")
    preflight = run_preflight(argparse.Namespace(
        profile=profile.domain,
        candidate=binary,
        expected_revision=revision,
        device_pattern=args.device_pattern,
    ))
    print(json.dumps({"preflight": preflight}), flush=True)
    environment = os.environ.copy()
    environment["SIRIUS_VULKAN_DEVICE"] = str(preflight["device"]["index"])
    provider_binding = None
    if provider is not None:
        provider_binding = native_provider.bind_candidate(
            provider, revision, binary,
            ROOT / "bin/macos/tests/backend/sirius_backend_tests",
            preflight, environment, output,
        )
    # Preserve the original complete Mandatory build after exact-candidate
    # preflight, with the same selected device as the later runtime estate.
    run(["cmake", "--build", "--preset", profile.preset], environment=environment, live=True)
    require({"path": str(binary.resolve()), **inspect_candidate_authority(binary, revision)}
            == preflight["candidate"],
            "qualification candidate authority changed after exact-candidate preflight")
    if provider is not None:
        native_provider.verify_binding(provider, provider_binding, revision)
    shutil.copy2(binary, qualification_executable_path)
    qualification_products = copy_qualification_products(binary.parent / "resources", output)
    configured_receipt = (
        ROOT / "bin" / profile.preset / "generated" / "sirius" / "alignment_receipt.json"
    )
    require(configured_receipt.is_file(),
            f"compiled-authority alignment receipt is missing: {configured_receipt}")
    shutil.copy2(configured_receipt, alignment_receipt_path)
    configured_gate = (
        ROOT / "bin" / profile.preset / "generated" / "sirius" / "mandatory_gate.json"
    )
    require(configured_gate.is_file(),
            f"qualification build-gate receipt is missing: {configured_gate}")
    shutil.copy2(configured_gate, mandatory_gate_path)
    verifier = load_verifier()
    qualification_test_inputs = verifier.copy_qualification_test_inputs(
        mandatory_gate_path, ROOT / "bin" / profile.preset, output
    )
    configured_gate_junit = configured_gate.with_name("mandatory_gate_junit.xml")
    configured_gate_log = configured_gate.with_name("mandatory_gate_ctest.log")
    require(configured_gate_junit.is_file() and configured_gate_log.is_file(),
            "qualification build-gate JUnit or log artifact is missing")
    shutil.copy2(configured_gate_junit, qualification_gate_junit_path)
    shutil.copy2(configured_gate_log, qualification_gate_log_path)

    initial_inventory = json.loads(
        run([str(binary), "--json", "info", "system"], environment=environment)
    )
    selected = select_physical_device(initial_inventory, profile, args.device_pattern)
    require(selected == preflight["device"],
            "native runtime device differs from the exact-candidate preflight")
    environment["SIRIUS_VULKAN_DEVICE"] = str(selected["index"])

    inventory = json.loads(
        run([str(binary), "--json", "info", "system"], environment=environment)
    )
    selected = select_physical_device(inventory, profile, args.device_pattern)
    require(selected == preflight["device"],
            "bound native runtime device differs from the exact-candidate preflight")
    require(
        inventory["backends"]["vulkan"].get("selected_device_index")
        == selected["index"],
        "selected device did not remain authoritative in the bound inventory",
    )
    inventory_path.write_text(json.dumps(inventory, indent=2) + "\n", encoding="utf-8")
    runtime_identity = capture_runtime_identity(
        ROOT, revision, True, binary, True, "before_native_runtime_estate", inventory,
        environment=environment, output=runtime_identity_path
    )
    runtime_identity_path.write_text(json.dumps(runtime_identity, indent=2) + "\n", encoding="utf-8")

    readiness = json.loads(
        run(
            [str(binary), "--json", "info", "readiness"],
            environment=environment,
            accepted_returncodes=frozenset({0, 1}),
        )
    )
    vulkan_readiness = readiness.get("backends", {}).get("vulkan", {})
    require(
        readiness.get("evidence_generation_ready") is True
        and vulkan_readiness.get("ready") is True
        and vulkan_readiness.get("selected_device_index") == selected["index"],
        "native readiness did not bind the selected physical Vulkan device",
    )

    ctest_command = [
        "ctest",
        "--test-dir",
        str(ROOT / "bin" / profile.preset),
        "--output-on-failure",
        "--output-junit",
        str(report_path),
    ]
    if profile.platform == "windows":
        ctest_command[3:3] = ["-C", "Release"]
    inventory_command = [
        "ctest",
        "--test-dir",
        str(ROOT / "bin" / profile.preset),
        "--show-only=json-v1",
    ]
    if profile.platform == "windows":
        inventory_command[3:3] = ["-C", "Release"]
    ctest_inventory_path.write_text(
        run(inventory_command, environment=environment, print_output=False),
        encoding="utf-8",
    )
    run(ctest_command, environment=environment, live=True)
    verifier.copy_qualification_test_inputs(
        mandatory_gate_path, ROOT / "bin" / profile.preset
    )
    report = verifier.inspect_junit(report_path)
    require(report["skipped"] == 0,
            "native runtime evidence requires a non-skipping test estate")

    render_environment = dict(environment)
    if provider is not None:
        render_environment["DYLD_PRINT_LIBRARIES"] = "1"
    transcript_header = (
        f"== source revision: {revision}\n"
        f"== [1/6] configure + build ({profile.preset})\n"
        "== readiness: evidence_generation=true vulkan=true "
        f"selected_device_index={selected['index']}\n"
        f"100% tests passed, 0 tests failed out of {report['cases']}\n"
        "== native Vulkan probe output\n"
    )
    render_output = run_frame(
        [
            str(binary),
            "render",
            "--backend",
            "vulkan",
            "-m",
            "Kerr",
            "-a",
            "0.9",
            "-w",
            "512",
            "-h",
            "512",
            "-s",
            "1",
            "-d",
            "20",
            "-i",
            "64",
            "--no-disk",
            "-o",
            str(frame_path),
        ],
        environment=render_environment,
        transcript=transcript_path,
        header=transcript_header,
    )
    require(frame_path.is_file() and frame_path.stat().st_size > 0,
            "native Vulkan probe emitted no PNG")

    if provider is not None:
        native_provider.bind_frame(provider, provider_binding, revision, render_output, output)

    # Output is ignored by the default runbook location; a custom in-tree path
    # is accepted only when it likewise leaves the tested source identity clean.
    require(clean_source_revision(args.expected_revision) == revision,
            "source revision changed during native runtime validation")

    provider_artifacts = []
    if provider is not None:
        provider_artifacts = [native_provider.bundle_proofs(provider, provider_binding, revision, output)]
    artifacts = {
        path.name: artifact_record(path)
        for path in (
            frame_path,
            report_path,
            inventory_path,
            runtime_identity_path,
            transcript_path,
            alignment_receipt_path,
            mandatory_gate_path,
            ctest_inventory_path,
            qualification_executable_path,
            qualification_gate_junit_path,
            qualification_gate_log_path,
            *qualification_products,
            *qualification_test_inputs,
            *provider_artifacts,
        )
    }
    document = {
        "schema_version": 1,
        "status": "pass",
        "domains": [profile.domain],
        "source_revision": revision,
        "completed_utc": datetime.now(timezone.utc).isoformat(),
        "platform": {"os": profile.platform, "wsl2": False},
        "device": selected,
        "claims": {
            "preset": profile.preset,
            "test_estate_passed": True,
            "test_report": report,
            "qualification_executable": {
                "artifact": qualification_executable_path.name,
                "bytes": qualification_executable_path.stat().st_size,
                "sha256": hashlib.sha256(
                    qualification_executable_path.read_bytes()
                ).hexdigest(),
            },
            "runtime_ready": True,
            "runtime_identity": runtime_identity_path.name,
        },
        "artifacts": artifacts,
    }
    attestation_path.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    if provider is not None:
        native_provider.verify_binding(provider, provider_binding, revision)
    verifier.verify_document(document, attestation_path)
    require(clean_source_revision(args.expected_revision) == revision,
            "source identity changed while issuing native runtime evidence")
    return attestation_path


def self_test() -> None:
    from contextlib import redirect_stdout
    from io import StringIO
    from tempfile import TemporaryDirectory

    from governance.build_policy import verify_native_provider_policy, verify_native_runtime_preflight_policy

    verify_native_runtime_preflight_policy(Path(__file__).read_text(encoding="utf-8"))
    verify_native_provider_policy(
        Path(__file__).read_text(encoding="utf-8"),
        ROOT.joinpath("scripts/macos_moltenvk_provider.py").read_text(encoding="utf-8"),
        ROOT.joinpath("scripts/diagnose-macos-retained.py").read_text(encoding="utf-8"),
    )
    from macos_moltenvk_provider import self_test as native_provider_self_test

    native_provider_self_test()
    runtime_identity_self_test()
    preflight_self_test()
    qualification_reuse_self_test()

    # The child waits for its own output to reach the transcript, then exits.
    # A buffered producer cannot satisfy the handshake while the child is live.
    emit = """
import sys, time
from pathlib import Path
path = Path(sys.argv[1])
print('runtime-output', flush=True)
print('runtime-diagnostic', file=sys.stderr, flush=True)
deadline = time.monotonic() + 5
while time.monotonic() < deadline:
    if path.read_text(encoding='utf-8').endswith('runtime-output\\nruntime-diagnostic\\n'):
        raise SystemExit(int(sys.argv[2]))
    time.sleep(0.02)
raise SystemExit(99)
"""
    with TemporaryDirectory(prefix="sirius-native-transcript-") as directory:
        header = "== original probe header\n"
        lines = "runtime-output\nruntime-diagnostic\n"
        for status in (0, 23):
            transcript = Path(directory) / f"runtime-{status}.log"
            command = [sys.executable, "-c", emit, str(transcript), str(status)]
            with redirect_stdout(StringIO()) as console:
                try:
                    output = run_frame(command, environment=os.environ.copy(),
                                       transcript=transcript, header=header)
                except ValueError as error:
                    require(status == 23 and "exit code 23" in str(error),
                            "native transcript failed to retain live failure diagnostics")
                else:
                    require(status == 0 and output == lines,
                            "native transcript must return the complete successful child output")
            require(transcript.read_text(encoding="utf-8") == header + lines
                    and console.getvalue().endswith(lines),
                    "native output must be written to both the console and the transcript")

    windows = profile_for_host("win32")
    macos = profile_for_host("darwin")
    base_device = {
        "index": 0,
        "name": "Physical GPU",
        "kind": "integrated",
        "driver_name": "Native Vulkan",
        "driver_info": "runtime",
    }

    def inventory(platform: str, device: dict) -> dict:
        return {
            "platform": platform,
            "wsl2": False,
            "backends": {
                "vulkan": {
                    "compiled": True,
                    "available": True,
                    "devices": [device],
                }
            },
        }

    require(select_physical_device(inventory("Windows", base_device), windows, None)
            == base_device, "native Windows positive control failed")
    moltenvk_device = {**base_device, "driver_name": "MoltenVK"}
    require(select_physical_device(inventory("macOS", moltenvk_device), macos, None)
            == moltenvk_device, "MoltenVK positive control failed")
    controls = [
        ("unsupported host", lambda: profile_for_host("linux")),
        (
            "Windows through Dozen",
            lambda: select_physical_device(
                inventory("Windows", {**base_device, "driver_name": "Mesa Dozen"}),
                windows,
                None,
            ),
        ),
        (
            "macOS without MoltenVK",
            lambda: select_physical_device(inventory("macOS", base_device), macos, None),
        ),
        (
            "software Vulkan",
            lambda: select_physical_device(
                inventory("Windows", {**base_device, "kind": "software"}),
                windows,
                None,
            ),
        ),
        (
            "ambiguous physical devices",
            lambda: select_physical_device(
                {
                    **inventory("Windows", base_device),
                    "backends": {
                        "vulkan": {
                            "compiled": True,
                            "available": True,
                            "devices": [base_device, {**base_device, "index": 1}],
                        }
                    },
                },
                windows,
                None,
            ),
        ),
    ]
    for label, control in controls:
        try:
            control()
        except ValueError:
            continue
        raise ValueError(f"native runtime negative control was accepted: {label}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output-root",
        type=Path,
        default=ROOT / "renders" / "native-runtime-validation",
    )
    parser.add_argument("--device-pattern")
    parser.add_argument("--expected-revision")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    try:
        if args.self_test:
            self_test()
            print(
                "attestation preflight and native runtime producer rejected "
                "wrong-host, false-device, stale-reuse, and promotion controls"
            )
            return
        attestation = write_runtime_attestation(args)
        print(f"native runtime attestation recorded and verified: {attestation}")
    except (OSError, ValueError, json.JSONDecodeError) as error:
        parser.exit(1, f"native runtime attestation: {error}\n")


if __name__ == "__main__":
    main()
