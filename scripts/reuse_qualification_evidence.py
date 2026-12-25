#!/usr/bin/env python3
"""Reuse one verified native Windows runtime estate for physical evidence.

The helper never creates an attestation and never runs tests, rendering, or a
viewer.  It verifies an already complete native runtime record, proves that its
exact candidate/device/platform equal the live host, and hardlinks only the
sealed artifacts consumed by validate-physical.py.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import sys
from pathlib import Path

from attestation_preflight import (
    PROFILES,
    interactive_desktop,
    run_candidate_json,
    select_profile_device,
)


ROOT = Path(__file__).resolve().parents[1]
VERIFIER_PATH = ROOT / "scripts" / "verify-attestation.py"
PRODUCT_ARTIFACTS = {
    "qualification-product-operating_model": "model/operating_model.json",
    "qualification-product-starfield": "assets/Starfield.png",
    "qualification-product-trace_fp32comp_spv": "kernels/trace_fp32comp.spv",
    "qualification-product-trace_fp64_spv": "kernels/trace_fp64.spv",
    "qualification-product-trace_spv": "kernels/trace.spv",
    "qualification-product-viewer_rdsd003a_fragment": "shaders/RDSD003A.frag",
    "qualification-product-viewer_rdsd003a_vertex": "shaders/RDSD003A.vert",
}
# What validate-native-runtime.py records and a physical record carries forward.
FIXED_ARTIFACTS = (
    "native-runtime-tests.xml",
    "native-runtime-transcript.log",
    "native-runtime-frame.png",
    "device-inventory.json",
    "runtime-identity.json",
    "alignment_receipt.json",
    "ctest-inventory.json",
    "mandatory_gate.json",
    "qualification-sirius.bin",
    "qualification-gate-junit",
    "qualification-gate-log",
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_verifier():
    spec = importlib.util.spec_from_file_location("sirius_attestation", VERIFIER_PATH)
    require(spec is not None and spec.loader is not None,
            "could not load the attestation verifier")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# Reuse carries the same generated inputs as the qualification exporter.
FIXED_ARTIFACTS += tuple(load_verifier().QUALIFICATION_TEST_INPUT_EVIDENCE.values())


def classify_reusable_record(document: dict) -> dict[str, dict]:
    domains = document.get("domains")
    require(isinstance(domains, list)
            and "windows-native-vulkan" in domains
            and "viewer-native-window-input" not in domains
            and "physical-imax-5616x4096" not in domains,
            "physical evidence requires an upstream native Windows runtime record")
    platform = document.get("platform", {})
    require(str(platform.get("os", "")).casefold() == "windows"
            and platform.get("wsl2") is False,
            "physical evidence requires a native Windows host record")
    require(document.get("claims", {}).get("preset") == "windows-msvc"
            and document.get("claims", {}).get("runtime_ready") is True,
            "physical evidence requires a ready windows-msvc record")
    device = document.get("device", {})
    require(device.get("kind") in {"integrated", "discrete"}
            and "radeon 780m" in str(device.get("name", "")).casefold(),
            "physical evidence requires the exact physical Radeon 780M")
    identity = " ".join(
        str(device.get(field, "")) for field in ("driver_name", "driver_info")
    ).casefold()
    require("dozen" not in identity and "dzn" not in identity,
            "physical evidence may not use Dozen/dzn")

    artifacts = document.get("artifacts")
    require(isinstance(artifacts, dict), "upstream record has no artifact map")
    required = set(FIXED_ARTIFACTS) | set(PRODUCT_ARTIFACTS)
    missing = sorted(required - set(artifacts))
    require(not missing,
            "upstream runtime record lacks reusable authority artifacts: "
            + ", ".join(missing))
    return dict(artifacts)


def artifact_relative_path(record: dict) -> Path:
    relative = record.get("path")
    require(isinstance(relative, str) and relative,
            "upstream artifact has no relative path")
    return Path(relative)


def resolved_artifact(record_path: Path, record: dict) -> Path:
    path = (record_path.parent / artifact_relative_path(record)).resolve()
    require(path.is_relative_to(record_path.parent.resolve()) and path.is_file(),
            "upstream artifact escapes or is missing from its record bundle")
    require(type(record.get("bytes")) is int and path.stat().st_size == record["bytes"],
            "upstream reusable artifact byte count changed")
    require(sha256(path) == record.get("sha256"),
            "upstream reusable artifact digest changed")
    return path


def verify_live_identity(
    document: dict,
    expected_revision: str,
    inventory: dict,
    selected: dict,
) -> None:
    require(document.get("source_revision") == expected_revision,
            "upstream qualification record names a different source revision")
    require(document.get("device") == selected,
            "live viewer device differs from the upstream hardware device")
    upstream_platform = document.get("platform", {})
    require(str(upstream_platform.get("os", "")).casefold()
            == str(inventory.get("platform", "")).casefold()
            and upstream_platform.get("wsl2") is inventory.get("wsl2"),
            "live viewer platform differs from the upstream hardware platform")


def verify_current_volume(
    candidate: Path,
    document: dict,
    reusable: dict[str, dict],
    record_path: Path,
) -> None:
    claim = document.get("claims", {}).get("qualification_executable", {})
    require(candidate.is_file() and candidate.stat().st_size == claim.get("bytes")
            and sha256(candidate) == claim.get("sha256"),
            "live viewer candidate differs from the upstream qualification candidate")
    candidate_record = reusable["qualification-sirius.bin"]
    require(candidate_record.get("bytes") == claim.get("bytes")
            and candidate_record.get("sha256") == claim.get("sha256"),
            "upstream record does not bind its qualification candidate")
    resource_root = candidate.parent / "resources"
    comparisons = {
        "alignment_receipt.json": "model/alignment_receipt.json",
        "mandatory_gate.json": "model/mandatory_gate.json",
        **PRODUCT_ARTIFACTS,
    }
    for artifact_name, relative in comparisons.items():
        current = resource_root / relative
        source = reusable[artifact_name]
        resolved_artifact(record_path, source)
        require(current.is_file() and current.stat().st_size == source["bytes"]
                and sha256(current) == source["sha256"],
                f"live viewer resource differs from upstream authority: {relative}")


def select_live_device(candidate: Path, device_index: int,
                       device_pattern: str | None) -> tuple[dict, dict]:
    """Ask the candidate, without rendering, for the device it would use now."""
    environment = os.environ.copy()
    environment["SIRIUS_VULKAN_DEVICE"] = str(device_index)
    inventory = run_candidate_json(candidate, ("--json", "info", "system"), environment)
    selected = select_profile_device(
        inventory,
        PROFILES["windows-radeon-viewer"],
        host_platform=sys.platform,
        device_pattern=device_pattern,
        tools={command: shutil.which(command) is not None
               for command in ("cmake", "ctest", "git")},
        desktop=interactive_desktop(),
    )
    require(inventory.get("backends", {}).get("vulkan", {}).get(
        "selected_device_index") == selected["index"],
        "live candidate did not preserve the selected device")
    return inventory, selected


def prepare_reuse(
    record_path: Path,
    candidate: Path,
    output_dir: Path,
    expected_revision: str,
    device_pattern: str | None,
) -> dict:
    record_path = record_path.resolve()
    candidate = candidate.resolve()
    output_dir = output_dir.resolve()
    document = json.loads(record_path.read_text(encoding="utf-8"))
    verifier = load_verifier()
    verifier.verify_document(document, record_path)
    reusable = classify_reusable_record(document)
    verify_current_volume(candidate, document, reusable, record_path)
    inventory, selected = select_live_device(
        candidate, document["device"]["index"], device_pattern)
    verify_live_identity(document, expected_revision, inventory, selected)

    sources = {}
    for name, record in reusable.items():
        require(artifact_relative_path(record) == Path(name) and Path(name).name == name,
                f"upstream artifact is not stored under its own name: {name}")
        sources[name] = resolved_artifact(record_path, record)

    # The upstream verifier has sealed these inputs. Both bundles consume
    # them read-only, and new physical observations are written separately.
    output_dir.mkdir(parents=True, exist_ok=False)
    linked = []
    try:
        for name, source in sources.items():
            destination = output_dir / name
            destination.hardlink_to(source)
            linked.append(destination)
    except OSError:
        for destination in linked:
            destination.unlink()
        output_dir.rmdir()
        raise
    return {
        "schema_version": 1,
        "kind": "sirius-qualification-evidence-reuse",
        "source_revision": expected_revision,
        "upstream_domains": document["domains"],
        "selected_device_index": selected["index"],
        "copied_authority_artifacts": len(linked),
        "materialization": "hardlink",
        "promotable": False,
    }


def self_test() -> None:
    device = {
        "index": 0,
        "name": "AMD Radeon 780M Graphics",
        "kind": "integrated",
        "driver_name": "AMD proprietary driver",
        "driver_info": "native",
    }
    artifacts = {
        name: {"path": name, "bytes": 1, "sha256": "0" * 64}
        for name in set(FIXED_ARTIFACTS) | set(PRODUCT_ARTIFACTS)
    }
    valid = {
        "source_revision": "a" * 40,
        "domains": ["windows-native-vulkan"],
        "platform": {"os": "windows", "wsl2": False},
        "device": device,
        "claims": {"preset": "windows-msvc", "runtime_ready": True},
        "artifacts": artifacts,
    }
    require(len(classify_reusable_record(valid)) == len(artifacts),
            "qualification reuse positive control failed")
    live_inventory = {"platform": "Windows", "wsl2": False}
    verify_live_identity(valid, "a" * 40, live_inventory, device)
    controls = (
        ("viewer circularity", {**valid, "domains": ["viewer-native-window-input"]}),
        ("physical circularity", {**valid, "domains": [
            "windows-native-vulkan", "physical-imax-5616x4096"]}),
        ("WSL2 host", {**valid, "platform": {"os": "windows", "wsl2": True}}),
        ("Linux host", {**valid, "platform": {"os": "linux", "wsl2": False}}),
        ("Linux preset", {**valid, "claims": {"preset": "linux-ci", "runtime_ready": True}}),
        ("wrong driver", {**valid, "device": {**device, "driver_name": "Dozen",
                                              "driver_info": "Mesa dzn"}}),
        ("wrong device", {**valid, "device": {**device, "name": "Other GPU"}}),
        ("missing gate", {**valid, "artifacts": {
            name: value for name, value in artifacts.items()
            if name != "mandatory_gate.json"
        }}),
    )
    for label, document in controls:
        try:
            classify_reusable_record(document)
        except ValueError:
            continue
        raise ValueError(f"qualification reuse accepted false control: {label}")

    for missing_input in load_verifier().QUALIFICATION_TEST_INPUT_EVIDENCE.values():
        incomplete = {**valid, "artifacts": {
            name: record for name, record in artifacts.items() if name != missing_input
        }}
        try:
            classify_reusable_record(incomplete)
        except ValueError:
            continue
        raise ValueError(f"qualification reuse accepted missing generated input: {missing_input}")

    identity_controls = (
        ("stale revision", valid, "b" * 40, live_inventory, device),
        ("cross-device", valid, "a" * 40, live_inventory,
         {**device, "device_id": 0x1901}),
        ("cross-platform", valid, "a" * 40,
         {"platform": "Linux", "wsl2": False}, device),
    )
    for label, document, revision, inventory, selected in identity_controls:
        try:
            verify_live_identity(document, revision, inventory, selected)
        except ValueError:
            continue
        raise ValueError(f"qualification reuse accepted false identity: {label}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true", required=True)
    parser.parse_args()
    try:
        self_test()
        print("qualification reuse rejected stale, circular, and cross-device controls")
    except (OSError, ValueError) as error:
        parser.exit(1, f"qualification evidence reuse: {error}\n")


if __name__ == "__main__":
    main()
