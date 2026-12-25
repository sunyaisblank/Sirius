#!/usr/bin/env python3
"""Run, record, and verify the artifact-bound Sirius Mandatory build gate."""

from __future__ import annotations

import argparse
import functools
from codecs import getincrementaldecoder
import copy
import hashlib
import json
import os
import re
import stat
import subprocess
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace


SCHEMA_VERSION = 2
TEST_FLOOR = 700
NATIVE_BUILD_GATE_KIND = "sirius-native-build-gate"
NATIVE_BUILD_EVIDENCE_TESTS = (
    "OperationalEvidence.SourceAndIdealGovernanceRejectUncoveredClaims",
    "OperationalBuildPolicy.ReleaseCannotWeakenGates",
    "OperationalBuildGate.ReleaseInstallRequiresExactPassedEstate",
    "OperationalAttestation.FalseExternalEvidenceIsRejected",
    "OperationalAttestation.PreflightAndNativeRuntimeRejectFalseHostDevice",
    "OperationalAlignment.IncompleteOrAmbiguousAttestationSetIsRejected",
    "OperationalAlignment.InstalledReceiptTamperingBlocksReadiness",
    "AlignmentAuthority.CompiledReceiptMatchesTheStagedRuntimeAuthority",
    "BuildGateAuthority.ReleaseReceiptBindsEveryInstalledProductAtInitialisation",
)
TESTED_ARTIFACTS = {
    "sirius",
    "sirius_app_tests",
    "sirius_backend_tests",
    "sirius_base_tests",
    "sirius_core_tests",
    "sirius_oracle_tests",
    "sirius_render_tests",
}
# Keep generated originals at these canonical schema-v2 selectors. Test readers
# consume byte-identical executable-adjacent copies, checked separately before
# and after execution; unrelated stable files cannot substitute for either.
TEST_INPUT_PATHS = {
    "portable_binary32_reference": "tests/backend/portable_binary32_reference.bin",
    "retained_camera_fixture": "tests/backend/retained_camera/program_fixture.h",
    "retained_camera_fp32_spv": "tests/backend/retained_camera/program_camera_probe-fp32.spv",
    "retained_camera_fp32comp_spv": "tests/backend/retained_camera/program_camera_probe-fp32comp.spv",
    "smoke_spv": "kernels/smoke.spv",
    "parity_probe_spv": "kernels/parity_probe.spv",
    "parity_probe_fp32comp_spv": "kernels/parity_probe_fp32comp.spv",
    "parity_probe_fp64_spv": "kernels/parity_probe_fp64.spv",
    "infinity_probe_spv": "kernels/infinity_probe.spv",
    "infinity_probe_fp32comp_spv": "kernels/infinity_probe_fp32comp.spv",
    "infinity_probe_fp64_spv": "kernels/infinity_probe_fp64.spv",
    "metric_consistency_probe_spv": "kernels/metric_consistency_probe.spv",
    "metric_consistency_probe_fp32comp_spv": "kernels/metric_consistency_probe_fp32comp.spv",
    "metric_consistency_probe_fp64_spv": "kernels/metric_consistency_probe_fp64.spv",
    "camera_frame_probe_spv": "kernels/camera_frame_probe.spv",
    "camera_frame_probe_fp32comp_spv": "kernels/camera_frame_probe_fp32comp.spv",
    "camera_frame_probe_fp64_spv": "kernels/camera_frame_probe_fp64.spv",
    "coupled_probe_fp64_spv": "kernels/coupled_probe_fp64.spv",
    "trace_cuda": "kernels/portability/trace.cu",
    "trace_metal": "kernels/portability/trace.metal",
}
TEST_INPUT_ARTIFACTS = set(TEST_INPUT_PATHS)
BASE_PRODUCTS = {
    "alignment_receipt",
    "operating_model",
    "sirius",
    "starfield",
}
RELEASE_PRODUCTS = BASE_PRODUCTS | {
    "trace_fp32comp_spv",
    "trace_fp64_spv",
    "trace_spv",
    "viewer_rdsd003a_fragment",
    "viewer_rdsd003a_vertex",
}
PACKAGED_VULKAN_DRIVER = "packaged_vulkan_driver"
INSTALLED_PRODUCTS = {
    "alignment_receipt": "share/sirius/model/alignment_receipt.json",
    "operating_model": "share/sirius/model/operating_model.json",
    PACKAGED_VULKAN_DRIVER: "share/sirius/providers/linux-x86_64/libvulkan_lvp.so",
    "starfield": "share/sirius/assets/Starfield.png",
    "trace_fp32comp_spv": "share/sirius/kernels/trace_fp32comp.spv",
    "trace_fp64_spv": "share/sirius/kernels/trace_fp64.spv",
    "trace_spv": "share/sirius/kernels/trace.spv",
    "viewer_rdsd003a_fragment": "share/sirius/shaders/RDSD003A.frag",
    "viewer_rdsd003a_vertex": "share/sirius/shaders/RDSD003A.vert",
}
LOGICAL_NAME = re.compile(r"^[a-z][a-z0-9_]*$")
REVISION = re.compile(r"^[0-9a-f]{40}$")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def canonical_json(document: object) -> bytes:
    return json.dumps(document, sort_keys=True, separators=(",", ":")).encode("utf-8")


def parse_bool(value: str) -> bool:
    if value == "true":
        return True
    if value == "false":
        return False
    raise ValueError(f"expected true or false, got {value!r}")


def parse_artifacts(values: list[str], option: str) -> dict[str, Path]:
    artifacts: dict[str, Path] = {}
    for value in values:
        name, separator, raw_path = value.partition("=")
        require(separator == "=" and LOGICAL_NAME.fullmatch(name) is not None,
                f"{option} requires logical_name=path, got {value!r}")
        require(name not in artifacts, f"{option} repeats {name}")
        path = Path(raw_path).resolve()
        try:
            status = path.stat()  # One query: each costs milliseconds on Windows.
        except OSError:
            status = None
        require(status is not None and stat.S_ISREG(status.st_mode),
                f"{option} artifact is missing: {path}")
        require(status.st_size > 0, f"{option} artifact is empty: {path}")
        artifacts[name] = path
    return artifacts


def _locate_under_resolved_roots(path: Path, source_root: Path, build_dir: Path) -> tuple[str, str]:
    """Locate a canonical artifact path under this map's canonical roots."""
    for name, root in (("build", build_dir), ("source", source_root)):
        try:
            relative = path.relative_to(root)
        except ValueError:
            continue
        require(relative.parts and ".." not in relative.parts,
                f"artifact path escapes the {name} root: {path}")
        return name, relative.as_posix()
    raise ValueError(f"artifact is outside the source and build roots: {path}")


def artifact_records(artifacts: dict[str, Path], source_root: Path,
                     build_dir: Path) -> dict[str, dict[str, object]]:
    return _record_resolved_artifacts(
        {name: path.resolve() for name, path in artifacts.items()},
        source_root.resolve(), build_dir.resolve(),
    )


def _record_resolved_artifacts(artifacts: dict[str, Path], source_root: Path,
                               build_dir: Path) -> dict[str, dict[str, object]]:
    records = {}
    for name, path in sorted(artifacts.items()):
        root, relative = _locate_under_resolved_roots(path, source_root, build_dir)
        records[name] = {
            "root": root,
            "path": relative,
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
    return records


def resolve_record(record: dict[str, object], source_root: Path, build_dir: Path) -> Path:
    return _resolve_record_under_roots(record, source_root.resolve(), build_dir.resolve())


def _resolve_record_under_roots(record: dict[str, object], source_root: Path,
                                build_dir: Path) -> Path:
    require(set(record) == {"root", "path", "bytes", "sha256"},
            "artifact receipt has an unsupported shape")
    root_name = record["root"]
    relative = record["path"]
    byte_count = record["bytes"]
    digest = record["sha256"]
    require(root_name in {"source", "build"} and isinstance(relative, str),
            "artifact receipt has an invalid root or path")
    require(type(byte_count) is int and byte_count > 0,
            "artifact receipt has an invalid byte count")
    require(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest) is not None,
            "artifact receipt has an invalid SHA-256")
    relative_path = Path(relative)
    require(not relative_path.is_absolute() and relative_path.parts and
            ".." not in relative_path.parts,
            "artifact receipt path escapes its declared root")
    root = source_root if root_name == "source" else build_dir
    path = (root / relative_path).resolve()
    try:
        path.relative_to(root)
    except ValueError as error:
        raise ValueError("artifact receipt resolves outside its declared root") from error
    require(path.is_file(), f"recorded build-gate artifact is missing: {path}")
    require(path.stat().st_size == byte_count,
            f"recorded build-gate artifact size changed: {path}")
    require(sha256_file(path) == digest,
            f"recorded build-gate artifact hash changed: {path}")
    return path


def inspect_inventory(document: object) -> tuple[set[str], str]:
    require(isinstance(document, dict) and document.get("kind") == "ctestInfo" and
            document.get("version", {}).get("major") == 1,
            "CTest inventory has an unsupported schema")
    tests = document.get("tests")
    require(isinstance(tests, list) and len(tests) >= TEST_FLOOR,
            f"CTest inventory must contain at least {TEST_FLOOR} tests")
    names: list[str] = []
    for test in tests:
        require(isinstance(test, dict) and isinstance(test.get("name"), str) and
                test["name"], "CTest inventory contains a malformed test")
        names.append(test["name"])
        properties = test.get("properties")
        require(isinstance(properties, list),
                f"CTest test {test['name']} has no property inventory")
        labels: list[str] = []
        for prop in properties:
            if isinstance(prop, dict) and prop.get("name") == "LABELS":
                value = prop.get("value")
                if isinstance(value, list):
                    labels = [item for item in value if isinstance(item, str)]
        require("Mandatory" in labels,
                f"CTest registration escaped the Mandatory gate: {test['name']}")
    require(len(names) == len(set(names)), "CTest inventory contains duplicate test identities")
    return set(names), sha256_bytes(canonical_json(document))


def read_inventory(ctest: Path, build_dir: Path, config: str) -> tuple[dict, set[str], str]:
    command = [str(ctest), "--test-dir", str(build_dir), "--show-only=json-v1"]
    if config:
        command.extend(("-C", config))
    try:
        result = subprocess.run(command, check=True, capture_output=True, text=True)
        return _inspect_inventory_text(result.stdout)
    except (OSError, subprocess.CalledProcessError, json.JSONDecodeError) as error:
        raise ValueError(f"could not inventory live CTest registration: {error}") from error


@functools.lru_cache(maxsize=4)
def _inspect_inventory_text(text: str) -> tuple[dict, set[str], str]:
    """Identical CTest output is inspected once; callers must not alter the result."""
    document = json.loads(text)
    names, digest = inspect_inventory(document)
    return document, names, digest


def inspect_junit(path: Path) -> tuple[set[str], dict[str, int]]:
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError) as error:
        raise ValueError(f"Mandatory gate JUnit is invalid: {error}") from error
    cases = list(root.iter("testcase"))
    require(cases, "Mandatory gate JUnit contains no test cases")
    names = [case.get("name") for case in cases]
    require(all(isinstance(name, str) and name for name in names),
            "Mandatory gate JUnit contains an unnamed test case")
    require(len(names) == len(set(names)),
            "Mandatory gate JUnit contains duplicate test identities")
    failures = sum(case.find("failure") is not None for case in cases)
    errors = sum(case.find("error") is not None for case in cases)
    skipped = sum(case.find("skipped") is not None for case in cases)
    require(failures == 0 and errors == 0 and skipped == 0,
            "Mandatory gate JUnit is not a zero-failure, zero-error, zero-skip estate")
    return set(names), {
        "executed": len(cases),
        "failures": failures,
        "errors": errors,
        "skipped": skipped,
    }


def git_identity(source_root: Path) -> tuple[str, bool]:
    try:
        revision = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=source_root, check=True,
            capture_output=True, text=True).stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=normal"],
            cwd=source_root, check=True, capture_output=True, text=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as error:
        raise ValueError(f"could not establish build-gate source identity: {error}") from error
    require(REVISION.fullmatch(revision) is not None, "Git returned an invalid source revision")
    return revision, not status


def require_test_input_set(test_inputs: object, mode: str, products: dict) -> None:
    has_trace = bool({"trace_spv", "trace_fp32comp_spv", "trace_fp64_spv"} & set(products))
    expected = (TEST_INPUT_ARTIFACTS if mode != "development" or has_trace
                else {"portable_binary32_reference"})
    require(isinstance(test_inputs, dict) and set(test_inputs) == expected,
            "build gate does not bind the exact generated test input set")


def validate_test_input_records(test_inputs: object, mode: str, products: dict) -> None:
    require_test_input_set(test_inputs, mode, products)
    for name, record in test_inputs.items():
        require(isinstance(record, dict) and
                set(record) == {"root", "path", "bytes", "sha256"} and
                record.get("root") == "build" and
                record.get("path") == TEST_INPUT_PATHS[name] and
                type(record.get("bytes")) is int and record["bytes"] > 0 and
                isinstance(record.get("sha256"), str) and
                re.fullmatch(r"[0-9a-f]{64}", record["sha256"]) is not None,
                f"build gate test input {name} does not bind its generated kernel path and bytes")


def validate_product_set(products: object, mode: str) -> None:
    require(isinstance(products, dict), "Mandatory gate product artifacts are not an object")
    ordinary = set(products) - {PACKAGED_VULKAN_DRIVER}
    require(BASE_PRODUCTS <= ordinary <= RELEASE_PRODUCTS,
            "Mandatory gate has an invalid product artifact set")
    if mode in {"qualification", "release"}:
        require(ordinary == RELEASE_PRODUCTS,
                f"{mode} Mandatory gate does not bind the complete product")


def validate_packaged_driver_record(tested: dict, products: dict) -> None:
    if PACKAGED_VULKAN_DRIVER not in products:
        return
    executable = tested["sirius"]
    driver = products[PACKAGED_VULKAN_DRIVER]
    require(isinstance(executable, dict) and executable.get("root") == "build" and
            isinstance(executable.get("path"), str) and isinstance(driver, dict),
            "Mandatory gate has an invalid packaged software Vulkan driver record")
    relative = INSTALLED_PRODUCTS[PACKAGED_VULKAN_DRIVER].removeprefix("share/sirius/")
    expected = (Path(executable["path"]).parent / "resources" / relative).as_posix()
    require(driver.get("root") == "build" and driver.get("path") == expected,
            "Mandatory gate does not bind the executable-adjacent packaged Vulkan driver")


def validate_document(document: object) -> dict:
    require(isinstance(document, dict) and set(document) == {
        "schema_version", "status", "alignment_mode", "source", "ctest",
        "inputs", "tested_artifacts", "product_artifacts", "test_input_artifacts",
    }, "Mandatory gate receipt has an unsupported shape")
    require(type(document["schema_version"]) is int and
            document["schema_version"] == SCHEMA_VERSION and document["status"] == "passed",
            "Mandatory gate receipt is not a passing schema-v2 record")
    mode = document["alignment_mode"]
    require(mode in {"development", "qualification", "release"},
            "Mandatory gate receipt has an invalid mode")
    source = document["source"]
    require(isinstance(source, dict) and set(source) == {"revision", "clean"} and
            isinstance(source["clean"], bool) and
            isinstance(source["revision"], str) and
            REVISION.fullmatch(source["revision"]) is not None,
            "Mandatory gate receipt has an invalid source identity")
    if mode in {"qualification", "release"}:
        require(source["clean"], f"{mode} Mandatory gate receipt names a dirty source tree")

    ctest = document["ctest"]
    require(isinstance(ctest, dict) and set(ctest) == {
        "inventory_sha256", "junit", "log", "registered", "executed",
        "failures", "errors", "skipped",
    }, "Mandatory gate receipt has an invalid CTest summary")
    require(type(ctest["registered"]) is int and ctest["registered"] >= TEST_FLOOR and
            ctest["executed"] == ctest["registered"] and ctest["failures"] == 0 and
            ctest["errors"] == 0 and ctest["skipped"] == 0,
            "Mandatory gate receipt is not a complete zero-skip estate")
    require(isinstance(ctest["inventory_sha256"], str) and
            re.fullmatch(r"[0-9a-f]{64}", ctest["inventory_sha256"]) is not None,
            "Mandatory gate receipt has an invalid inventory digest")

    inputs = document["inputs"]
    require(isinstance(inputs, dict) and set(inputs) == {
        "operating_model_sha256", "alignment_receipt_sha256",
    }, "Mandatory gate receipt has an invalid input summary")
    for digest in inputs.values():
        require(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest) is not None,
                "Mandatory gate receipt has an invalid input digest")

    tested = document["tested_artifacts"]
    products = document["product_artifacts"]
    require(isinstance(tested, dict) and set(tested) == TESTED_ARTIFACTS,
            "Mandatory gate receipt does not bind every test executable")
    validate_product_set(products, mode)
    validate_packaged_driver_record(tested, products)
    validate_test_input_records(document["test_input_artifacts"], mode, products)
    return document


def validate_native_build_document(document: object) -> dict:
    """Validate the non-promoting gate for a native compilation claim.

    This gate deliberately proves less than the Mandatory release gate: it
    proves the complete strict product/test topology and the fixed non-render
    authority estate, but makes no runtime, image, or full-estate claim.
    """
    require(isinstance(document, dict) and set(document) == {
        "schema_version", "kind", "status", "alignment_mode", "source", "ctest",
        "inputs", "tested_artifacts", "product_artifacts", "test_input_artifacts",
    }, "native build gate receipt has an unsupported shape")
    require(type(document["schema_version"]) is int and
            document["schema_version"] == SCHEMA_VERSION and
            document["kind"] == NATIVE_BUILD_GATE_KIND and
            document["status"] == "passed",
            "native build gate receipt is not a passing schema-v2 record")
    require(document["alignment_mode"] == "qualification",
            "native build evidence must come from qualification mode")
    source = document["source"]
    require(isinstance(source, dict) and set(source) == {"revision", "clean"} and
            source.get("clean") is True and
            isinstance(source.get("revision"), str) and
            REVISION.fullmatch(source["revision"]) is not None,
            "native build gate does not name a clean exact source revision")

    ctest = document["ctest"]
    require(isinstance(ctest, dict) and set(ctest) == {
        "inventory_sha256", "junit", "log", "registered", "selected", "executed",
        "failures", "errors", "skipped", "selection",
    }, "native build gate has an invalid CTest summary")
    selection = ctest.get("selection")
    require(selection == sorted(NATIVE_BUILD_EVIDENCE_TESTS),
            "native build gate does not name the exact non-render authority estate")
    require(type(ctest.get("registered")) is int and ctest["registered"] >= TEST_FLOOR and
            ctest.get("selected") == ctest.get("executed") == len(selection) and
            ctest.get("failures") == ctest.get("errors") == ctest.get("skipped") == 0,
            "native build gate is not a complete zero-skip authority selection")
    require(isinstance(ctest.get("inventory_sha256"), str) and
            re.fullmatch(r"[0-9a-f]{64}", ctest["inventory_sha256"]) is not None,
            "native build gate has an invalid inventory digest")
    for key in ("junit", "log"):
        record = ctest.get(key)
        require(isinstance(record, dict) and
                set(record) == {"root", "path", "bytes", "sha256"},
                f"native build gate has an invalid {key} artifact record")

    inputs = document["inputs"]
    require(isinstance(inputs, dict) and set(inputs) == {
        "operating_model_sha256", "alignment_receipt_sha256",
    }, "native build gate has an invalid input summary")
    for digest in inputs.values():
        require(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest),
                "native build gate has an invalid input digest")

    tested = document["tested_artifacts"]
    products = document["product_artifacts"]
    require(isinstance(tested, dict) and set(tested) == TESTED_ARTIFACTS,
            "native build gate does not bind every compiled test executable")
    require(isinstance(products, dict) and set(products) == RELEASE_PRODUCTS,
            "native build gate does not bind the complete strict product")
    validate_test_input_records(document["test_input_artifacts"], "qualification", products)
    return document


def verify_recorded_files(document: dict, source_root: Path, build_dir: Path) -> None:
    source_root = source_root.resolve()
    build_dir = build_dir.resolve()
    tested_paths = {}
    for collection_name in ("tested_artifacts", "product_artifacts", "test_input_artifacts"):
        collection = document[collection_name]
        for name, record in collection.items():
            require(isinstance(record, dict), "artifact receipt entry is not an object")
            resolved = _resolve_record_under_roots(record, source_root, build_dir)
            if collection_name == "tested_artifacts":
                tested_paths[name] = resolved
            if collection_name == "test_input_artifacts":
                require(resolved == build_dir / TEST_INPUT_PATHS[name],
                        f"recorded test input {name} resolves to a substituted kernel path")
    verify_test_input_copies(tested_paths, document["product_artifacts"],
                             document["test_input_artifacts"])
    products = document["product_artifacts"]
    require(document["inputs"]["operating_model_sha256"] ==
            products["operating_model"]["sha256"],
            "Mandatory gate operating-model input is not the product model")
    require(document["inputs"]["alignment_receipt_sha256"] ==
            products["alignment_receipt"]["sha256"],
            "Mandatory gate alignment input is not the product receipt")
    for key in ("junit", "log"):
        record = document["ctest"][key]
        require(isinstance(record, dict), f"Mandatory gate {key} record is invalid")
        _resolve_record_under_roots(record, source_root, build_dir)


def verify_test_input_copies(tested_paths: dict[str, Path], product_records: dict,
                             test_input_records: dict) -> None:
    """Bind executable-adjacent consumed copies to the unchanged schema-v2 records."""
    expected = [(name, TEST_INPUT_PATHS[name], record)
                for name, record in test_input_records.items()]
    for name in ("trace_spv", "trace_fp32comp_spv", "trace_fp64_spv", PACKAGED_VULKAN_DRIVER):
        if name in product_records:
            expected.append((name, INSTALLED_PRODUCTS[name].removeprefix("share/sirius/"),
                             product_records[name]))
    for consumer in ("sirius_backend_tests", "sirius_render_tests"):
        require(consumer in tested_paths, f"test input consumer is absent: {consumer}")
        resource_root = tested_paths[consumer].parent / "resources"
        require(resource_root.is_dir(), f"test input volume is absent: {resource_root}")
        canonical_root = resource_root.resolve()
        for name, relative, record in expected:
            path = resource_root / relative
            resolved = path.resolve()
            # Match ResolveResourceFromRoot: a copy may resolve within its
            # selected resource root, but never through an escaping symlink.
            require(resolved.is_relative_to(canonical_root),
                    f"consumed test input escapes {consumer} resource volume: {name}")
            require(resolved.is_file(),
                    f"consumed test input is missing for {consumer}: {name}")
            require(resolved.stat().st_size == record["bytes"] and
                    sha256_file(resolved) == record["sha256"],
                    f"consumed test input differs from its gate for {consumer}: {name}")


def installed_product_path(root: Path, name: str, executable_suffix: str) -> Path:
    if name == "sirius":
        return root / "bin" / f"sirius{executable_suffix}"
    return root / INSTALLED_PRODUCTS[name]


def verify_installed(document: dict, installed_root: Path, stamp: Path,
                     executable_suffix: str) -> None:
    for name, record in document["product_artifacts"].items():
        path = installed_product_path(installed_root, name, executable_suffix)
        require(path.is_file(), f"installed product is missing: {path}")
        require(path.stat().st_size == record["bytes"],
                f"installed product size differs from the tested artifact: {path}")
        require(sha256_file(path) == record["sha256"],
                f"installed product differs from the tested artifact: {path}")
    installed_stamp = installed_root / "share/sirius/model/mandatory_gate.json"
    require(installed_stamp.is_file() and installed_stamp.read_bytes() == stamp.read_bytes(),
            "installed Mandatory gate receipt differs from the verified build receipt")


def atomic_write_json(path: Path, document: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(document, indent=2, sort_keys=True) + "\n"
    descriptor, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def verify_execution_inputs(
    args: argparse.Namespace, source_identity: tuple[str, bool], inventory_digest: str,
    tested_records: dict, product_records: dict, test_input_records: dict,
) -> None:
    """Reject persistent changes across CTest, allowing restored obstruction fixtures."""
    source_root = args.source_root.resolve()
    build_dir = args.build_dir.resolve()
    tested_paths = {}
    # Resolve the supplied paths again as well as hashing their contents: replacing
    # a symlink must not leave the check pinned to its former target.
    for values, option, expected in (
        (args.tested_artifact, "--tested-artifact", tested_records),
        (args.product_artifact, "--product-artifact", product_records),
        (args.test_input_artifact, "--test-input-artifact", test_input_records),
    ):
        paths = parse_artifacts(values, option)
        actual = _record_resolved_artifacts(paths, source_root, build_dir)
        require(actual == expected,
                f"{option} artifacts changed while CTest ran; no receipt was written")
        if option == "--tested-artifact":
            tested_paths = paths
    verify_test_input_copies(tested_paths, product_records, test_input_records)
    _, _, current_inventory_digest = read_inventory(args.ctest, build_dir, args.config)
    require(current_inventory_digest == inventory_digest,
            "CTest registration changed while CTest ran; no receipt was written")
    require(git_identity(source_root) == source_identity,
            "source identity changed while CTest ran; no receipt was written")


def run_ctest_logged(command: list[str], log: Path, failure_message: str) -> None:
    # Write child output directly to the regular file: interruption must not
    # discard a pipe captured only in the gate process's memory. Binary mode
    # preserves both streams' bytes, including undecodable or partial lines.
    with log.open("wb") as output:
        output.write((f"command: {' '.join(command)}\n"
                      "output: combined stdout/stderr (running)\n").encode("utf-8"))
        output.flush()
        header_end = output.tell()
        decoder = getincrementaldecoder("utf-8")(errors="replace")
        line_start = True

        # Redirected Windows consoles often use an ANSI code page which
        # cannot encode the decoder's replacement character. Preserve raw
        # bytes in the transcript, replacing unprintable console glyphs only.
        def display(text: str) -> None:
            try:
                sys.stdout.write(text)
            except UnicodeEncodeError:
                sys.stdout.write(text.encode(sys.stdout.encoding, "replace").decode(sys.stdout.encoding))

        def mirror(chunk: bytes) -> None:
            nonlocal line_start
            # Qualification runbooks also capture an independent CTest run.
            # Mark the console copy so its summary identifies the build gate.
            if line_start:
                sys.stdout.write("[CTest gate] ")
            display(decoder.decode(chunk))
            line_start = chunk.endswith(b"\n")

        with subprocess.Popen(command, stdout=output, stderr=subprocess.STDOUT) as process, \
                log.open("rb") as transcript:
            transcript.seek(header_end)
            while process.poll() is None:
                chunk = transcript.readline(65536)
                if chunk:
                    mirror(chunk)
                    sys.stdout.flush()
                else:
                    time.sleep(0.1)
            while chunk := transcript.readline(65536):
                mirror(chunk)
            display(decoder.decode(b"", final=True))
            sys.stdout.flush()
            return_code = process.returncode
        output.write(f"\nreturn_code: {return_code}\n".encode("utf-8"))
    if return_code != 0:
        raise ValueError(f"{failure_message}; diagnostics retained at {log}")


def run_gate(args: argparse.Namespace) -> None:
    source_root = args.source_root.resolve()
    build_dir = args.build_dir.resolve()
    stamp = args.stamp.resolve()
    junit = stamp.with_name("mandatory_gate_junit.xml")
    log = stamp.with_name("mandatory_gate_ctest.log")
    stamp.parent.mkdir(parents=True, exist_ok=True)
    for stale in (stamp, junit, log):
        stale.unlink(missing_ok=True)

    configured_clean = parse_bool(args.source_tree_clean)
    revision, clean = git_identity(source_root)
    require(revision == args.source_revision and clean == configured_clean,
            "source identity changed after Sirius configuration")
    if args.alignment_mode in {"qualification", "release"}:
        require(clean, f"{args.alignment_mode} Mandatory gate requires a clean source tree")

    tested = parse_artifacts(args.tested_artifact, "--tested-artifact")
    products = parse_artifacts(args.product_artifact, "--product-artifact")
    test_inputs = parse_artifacts(args.test_input_artifact, "--test-input-artifact")
    require_test_input_set(test_inputs, args.alignment_mode, products)
    require(set(tested) == TESTED_ARTIFACTS,
            "Mandatory gate invocation omitted a test executable")
    validate_product_set(products, args.alignment_mode)

    tested_records = _record_resolved_artifacts(tested, source_root, build_dir)
    product_records = _record_resolved_artifacts(products, source_root, build_dir)
    validate_packaged_driver_record(tested_records, product_records)
    test_input_records = _record_resolved_artifacts(test_inputs, source_root, build_dir)
    validate_test_input_records(test_input_records, args.alignment_mode, products)
    verify_test_input_copies(tested, product_records, test_input_records)

    _, registered_names, inventory_digest = read_inventory(args.ctest, build_dir, args.config)
    command = [
        str(args.ctest), "--test-dir", str(build_dir), "--output-on-failure",
        "--no-tests=error", "--stop-on-failure", "-L", "Mandatory", "--output-junit", str(junit),
    ]
    if args.config:
        command.extend(("-C", args.config))
    try:
        run_ctest_logged(command, log,
                         "Mandatory CTest gate failed; no receipt was written")
    except OSError as error:
        raise ValueError(f"could not execute the Mandatory CTest gate: {error}") from error
    executed_names, summary = inspect_junit(junit)
    require(executed_names == registered_names,
            "Mandatory JUnit identities do not equal live CTest registration")

    verify_execution_inputs(args, (revision, clean), inventory_digest,
                            tested_records, product_records, test_input_records)
    junit_record = artifact_records({"junit": junit}, source_root, build_dir)["junit"]
    log_record = artifact_records({"log": log}, source_root, build_dir)["log"]
    document = {
        "schema_version": SCHEMA_VERSION,
        "status": "passed",
        "alignment_mode": args.alignment_mode,
        "source": {"revision": revision, "clean": clean},
        "ctest": {
            "inventory_sha256": inventory_digest,
            "junit": junit_record,
            "log": log_record,
            "registered": len(registered_names),
            **summary,
        },
        "inputs": {
            "operating_model_sha256": product_records["operating_model"]["sha256"],
            "alignment_receipt_sha256": product_records["alignment_receipt"]["sha256"],
        },
        "tested_artifacts": tested_records,
        "product_artifacts": product_records,
        "test_input_artifacts": test_input_records,
    }
    validate_document(document)
    atomic_write_json(stamp, document)
    print(f"Mandatory gate receipt bound {len(registered_names)} zero-skip tests to "
          f"{len(products)} product artifacts and {len(test_inputs)} generated test inputs")


def run_native_build_gate(args: argparse.Namespace) -> None:
    source_root = args.source_root.resolve()
    build_dir = args.build_dir.resolve()
    stamp = args.stamp.resolve()
    junit = stamp.with_name("native_build_gate_junit.xml")
    log = stamp.with_name("native_build_gate_ctest.log")
    stamp.parent.mkdir(parents=True, exist_ok=True)
    for stale in (stamp, junit, log):
        stale.unlink(missing_ok=True)

    require(args.alignment_mode == "qualification",
            "native build gate requires qualification mode")
    configured_clean = parse_bool(args.source_tree_clean)
    revision, clean = git_identity(source_root)
    require(revision == args.source_revision and clean == configured_clean and clean,
            "native build source identity is dirty, changed, or not exact")

    tested = parse_artifacts(args.tested_artifact, "--tested-artifact")
    products = parse_artifacts(args.product_artifact, "--product-artifact")
    test_inputs = parse_artifacts(args.test_input_artifact, "--test-input-artifact")
    require_test_input_set(test_inputs, args.alignment_mode, products)
    require(set(tested) == TESTED_ARTIFACTS,
            "native build gate invocation omitted a compiled test executable")
    require(set(products) == RELEASE_PRODUCTS,
            "native build gate invocation omitted a strict product artifact")
    tested_records = _record_resolved_artifacts(tested, source_root, build_dir)
    product_records = _record_resolved_artifacts(products, source_root, build_dir)
    test_input_records = _record_resolved_artifacts(test_inputs, source_root, build_dir)
    validate_test_input_records(test_input_records, args.alignment_mode, products)
    verify_test_input_copies(tested, product_records, test_input_records)

    _, registered_names, inventory_digest = read_inventory(args.ctest, build_dir, args.config)
    selected_names = set(NATIVE_BUILD_EVIDENCE_TESTS)
    require(selected_names <= registered_names,
            "native build authority selection is absent from live CTest registration")
    expression = "^(" + "|".join(re.escape(name) for name in
                                     NATIVE_BUILD_EVIDENCE_TESTS) + ")$"
    command = [
        str(args.ctest), "--test-dir", str(build_dir), "--output-on-failure",
        "--no-tests=error", "-R", expression, "--output-junit", str(junit),
    ]
    if args.config:
        command.extend(("-C", args.config))
    try:
        run_ctest_logged(command, log,
                         "native build authority gate failed; no receipt was written")
    except OSError as error:
        raise ValueError(f"could not execute the native build CTest gate: {error}") from error
    executed_names, summary = inspect_junit(junit)
    require(executed_names == selected_names,
            "native build JUnit differs from the exact non-render authority selection")

    verify_execution_inputs(args, (revision, clean), inventory_digest,
                            tested_records, product_records, test_input_records)
    document = {
        "schema_version": SCHEMA_VERSION,
        "kind": NATIVE_BUILD_GATE_KIND,
        "status": "passed",
        "alignment_mode": "qualification",
        "source": {"revision": revision, "clean": clean},
        "ctest": {
            "inventory_sha256": inventory_digest,
            "junit": artifact_records({"junit": junit}, source_root, build_dir)["junit"],
            "log": artifact_records({"log": log}, source_root, build_dir)["log"],
            "registered": len(registered_names),
            "selected": len(selected_names),
            "selection": sorted(selected_names),
            **summary,
        },
        "inputs": {
            "operating_model_sha256": product_records["operating_model"]["sha256"],
            "alignment_receipt_sha256": product_records["alignment_receipt"]["sha256"],
        },
        "tested_artifacts": tested_records,
        "product_artifacts": product_records,
        "test_input_artifacts": test_input_records,
    }
    validate_native_build_document(document)
    atomic_write_json(stamp, document)
    print(f"native build gate bound {len(tested_records)} compiled executables and "
          f"{len(product_records)} products and {len(test_input_records)} generated test inputs "
          f"to {len(selected_names)} non-render controls")


def check_gate(args: argparse.Namespace) -> None:
    source_root = args.source_root.resolve()
    build_dir = args.build_dir.resolve()
    stamp = args.stamp.resolve()
    require(stamp.is_file(), "Mandatory gate receipt is missing; run the complete build gate")
    try:
        document = validate_document(json.loads(stamp.read_text(encoding="utf-8")))
    except json.JSONDecodeError as error:
        raise ValueError(f"Mandatory gate receipt is invalid JSON: {error}") from error
    require(document["alignment_mode"] == args.alignment_mode,
            "Mandatory gate receipt belongs to a different alignment mode")
    if args.installed_root is not None:
        require((PACKAGED_VULKAN_DRIVER in document["product_artifacts"]) ==
                args.packaged_vulkan_driver,
                "Mandatory gate receipt differs from the installed Vulkan driver configuration")
    revision, clean = git_identity(source_root)
    require(document["source"] == {"revision": revision, "clean": clean},
            "Mandatory gate receipt is stale for the current source identity")
    if args.source_revision is not None:
        require(revision == args.source_revision,
                "Mandatory gate receipt differs from the configured source revision")
    _, inventory_names, inventory_digest = read_inventory(args.ctest, build_dir, args.config)
    require(document["ctest"]["inventory_sha256"] == inventory_digest and
            document["ctest"]["registered"] == len(inventory_names),
            "Mandatory gate receipt is stale for live CTest registration")
    verify_recorded_files(document, source_root, build_dir)
    junit_path = resolve_record(document["ctest"]["junit"], source_root, build_dir)
    junit_names, summary = inspect_junit(junit_path)
    require(junit_names == inventory_names and
            all(document["ctest"][key] == value for key, value in summary.items()),
            "Mandatory gate JUnit no longer proves the registered zero-skip estate")
    if args.installed_root is not None:
        verify_installed(document, args.installed_root.resolve(), stamp,
                         args.executable_suffix)
    print(f"Mandatory gate receipt verifies {len(inventory_names)} tests and the exact product")


def check_native_build_gate(args: argparse.Namespace) -> None:
    source_root = args.source_root.resolve()
    build_dir = args.build_dir.resolve()
    stamp = args.stamp.resolve()
    require(stamp.is_file(), "native build gate receipt is missing")
    try:
        document = validate_native_build_document(
            json.loads(stamp.read_text(encoding="utf-8"))
        )
    except json.JSONDecodeError as error:
        raise ValueError(f"native build gate receipt is invalid JSON: {error}") from error
    revision, clean = git_identity(source_root)
    require(document["source"] == {"revision": revision, "clean": clean},
            "native build gate receipt is stale for the current source identity")
    if args.source_revision is not None:
        require(revision == args.source_revision,
                "native build gate differs from the configured source revision")
    _, inventory_names, inventory_digest = read_inventory(args.ctest, build_dir, args.config)
    require(document["ctest"]["inventory_sha256"] == inventory_digest and
            document["ctest"]["registered"] == len(inventory_names),
            "native build gate is stale for live CTest registration")
    verify_recorded_files(document, source_root, build_dir)
    junit_path = resolve_record(document["ctest"]["junit"], source_root, build_dir)
    junit_names, summary = inspect_junit(junit_path)
    require(junit_names == set(NATIVE_BUILD_EVIDENCE_TESTS) and
            all(document["ctest"][key] == value for key, value in summary.items()),
            "native build JUnit no longer proves the exact authority selection")
    print("native build gate verifies the complete compiled topology and exact "
          "non-render authority estate")


def expect_rejection(callback, description: str) -> None:
    try:
        callback()
    except ValueError:
        return
    raise ValueError(f"negative control accepted {description}")


def self_test_execution_inputs(source: Path, build: Path, tested: dict, products: dict,
                               test_inputs: dict, inventory: dict,
                               filesystem_symlinks: bool) -> None:
    from contextlib import nullcontext, redirect_stderr, redirect_stdout
    from io import StringIO
    from unittest.mock import patch

    revision = "a" * 40
    consumed = {}
    for consumer in ("sirius_backend_tests", "sirius_render_tests"):
        root = tested[consumer].parent / "resources"
        for name in test_inputs:
            consumed[(consumer, name)] = root / TEST_INPUT_PATHS[name]
        for name in ("trace_spv", "trace_fp32comp_spv", "trace_fp64_spv"):
            consumed[(consumer, name)] = root / INSTALLED_PRODUCTS[name].removeprefix(
                "share/sirius/")
    originals = {
        path: path.read_bytes()
        for path in (*tested.values(), *products.values(), *test_inputs.values(),
                     *consumed.values())
    }
    mutations = ["none", "restored", "tested", "product", "missing",
                 "revision", "dirty", "registration", "ctest_failure",
                 "input_missing", "input_restored", "input_selector",
                 "input_omitted", "input_extra", "input_wrong_selector"]
    mutations.extend(f"input_changed:{name}" for name in sorted(TEST_INPUT_ARTIFACTS))
    for consumer in ("sirius_backend_tests", "sirius_render_tests"):
        mutations.extend(f"copy_{phase}_{action}:{consumer}"
                         for phase in ("pre", "post")
                         for action in ("missing", "changed", "escape"))
        mutations.append(f"copy_restored:{consumer}")
    # Check every copy's bytes directly. The full producer controls above
    # separately cover both volumes, producers and execution phases.
    product_records = artifact_records(products, source, build)
    test_input_records = artifact_records(test_inputs, source, build)
    for index, name in enumerate((*sorted(TEST_INPUT_ARTIFACTS),
                                  "trace_spv", "trace_fp32comp_spv", "trace_fp64_spv")):
        consumer = ("sirius_backend_tests", "sirius_render_tests")[index % 2]
        path = consumed[(consumer, name)]
        try:
            replacement = bytearray(originals[path])
            replacement[-1] ^= 1
            path.write_bytes(replacement)
            expect_rejection(lambda: verify_test_input_copies(
                tested, product_records, test_input_records),
                f"changed {consumer} consumed copy {name}")
        finally:
            path.write_bytes(originals[path])
    verify_test_input_copies(tested, product_records, test_input_records)
    inventory_output = json.dumps(inventory)
    altered_inventory = {**inventory, "tests": [
        {**inventory["tests"][0], "command": ["replacement-test"]}, *inventory["tests"][1:],
    ]}
    altered_inventory_output = json.dumps(altered_inventory)
    for native, runner in ((False, run_gate), (True, run_native_build_gate)):
        for mutation in mutations:
            stamp = build / "execution-controls" / "gate.json"
            stamp.parent.mkdir(exist_ok=True)
            stamp.write_text("stale receipt\n", encoding="utf-8")
            live_inventory_output = inventory_output
            live_revision = revision
            live_status = ""
            executed = False
            changed_paths = set()
            escaped_copies = {}
            original_resolve = Path.resolve

            def resolve_copy(path, *args, **kwargs):
                if path in escaped_copies:
                    return escaped_copies[path]
                return original_resolve(path, *args, **kwargs)

            args = argparse.Namespace(
                source_root=source, build_dir=build, stamp=stamp,
                source_revision=revision, source_tree_clean="true",
                alignment_mode="qualification", ctest=Path("fixture-ctest"),
                config="Release",
                tested_artifact=[f"{name}={path}" for name, path in tested.items()],
                product_artifact=[f"{name}={path}" for name, path in products.items()],
                test_input_artifact=[f"{name}={path}" for name, path in test_inputs.items()],
            )

            def mutate_copy(action: str, consumer: str,
                            name: str = "portable_binary32_reference") -> None:
                path = consumed[(consumer, name)]
                changed_paths.add(path)
                payload = originals[path]
                if action in {"missing", "restored"}:
                    path.unlink()
                    if action == "restored":
                        path.write_bytes(payload)
                elif action == "changed":
                    replacement = bytearray(payload)
                    replacement[-1] ^= 1
                    path.write_bytes(replacement)
                else:
                    require(action == "escape", "unknown consumed-copy mutation")
                    outside = build / f"escaping-copy-{consumer}"
                    outside.write_bytes(payload)  # Hash-identical, outside the selected volume.
                    if filesystem_symlinks:
                        path.unlink()
                        path.symlink_to(outside)
                    else:
                        # A Windows host need not grant symlink creation.
                        # Simulate only this copy's resolved external path.
                        escaped_copies[path] = outside.resolve()

            # Invocation failures must be rejected before any CTest execution.
            if mutation == "input_omitted":
                args.test_input_artifact.pop()
            elif mutation == "input_extra":
                args.test_input_artifact.append(f"unexpected={test_inputs['smoke_spv']}")
            elif mutation == "input_wrong_selector":
                substitute = build / "unrelated-stable-kernel"
                substitute.write_bytes(originals[test_inputs["smoke_spv"]])
                args.test_input_artifact = [
                    f"{name}={substitute if name == 'smoke_spv' else path}"
                    for name, path in test_inputs.items()
                ]
            elif mutation.startswith("copy_pre_"):
                action, consumer = mutation.removeprefix("copy_pre_").split(":")
                mutate_copy(action, consumer)

            def external_command(command, **kwargs):
                nonlocal live_inventory_output, live_revision, live_status, executed
                if command[:3] == ["git", "rev-parse", "HEAD"]:
                    output = live_revision
                elif command[:2] == ["git", "status"]:
                    output = live_status
                elif "--show-only=json-v1" in command:
                    output = live_inventory_output
                else:
                    require("--output-junit" in command,
                            "unexpected self-test external command")
                    require(("--stop-on-failure" in command) == (not native),
                            "unexpected failure policy for the selected CTest gate")
                    executed = True
                    names = (set(NATIVE_BUILD_EVIDENCE_TESTS) if native else
                             {test["name"] for test in inventory["tests"]})
                    junit_path = Path(command[command.index("--output-junit") + 1])
                    junit_path.write_text(
                        "<testsuite>" + "".join(
                            f'<testcase name="{name}"/>' for name in sorted(names)
                        ) + "</testsuite>\n", encoding="utf-8")
                    if mutation == "ctest_failure":
                        kwargs["stdout"].write(
                            b"GateFixture.DiagnosticFailure ***Failed\n"
                            b"fixture CTest stderr diagnostic\n")
                        return subprocess.CompletedProcess(command, 8)
                    if mutation == "tested":
                        path = tested["sirius_core_tests"]
                        changed_paths.add(path)
                        path.write_bytes(b"x" * len(originals[path]))
                    elif mutation == "product":
                        path = products["trace_spv"]
                        changed_paths.add(path)
                        path.write_bytes(b"x" * len(originals[path]))
                    elif mutation in {"missing", "restored"}:
                        path = products["starfield"]
                        changed_paths.add(path)
                        path.unlink()
                        if mutation == "restored":
                            path.write_bytes(originals[path])
                    elif mutation.startswith("input_changed:"):
                        name = mutation.partition(":")[2]
                        path = test_inputs[name]
                        changed_paths.add(path)
                        payload = bytearray(originals[path])
                        payload[-1] ^= 1
                        path.write_bytes(payload)
                    elif mutation in {"input_missing", "input_restored"}:
                        path = test_inputs["parity_probe_spv"]
                        changed_paths.add(path)
                        path.unlink()
                        if mutation == "input_restored":
                            path.write_bytes(originals[path])
                    elif mutation == "input_selector":
                        # Identical bytes at a different resolved input selector
                        # must not be accepted as the original consumed path.
                        substitute = build / "substituted-kernel"
                        substitute.write_bytes(originals[test_inputs["smoke_spv"]])
                        args.test_input_artifact = [
                            f"{name}={substitute if name == 'smoke_spv' else path}"
                            for name, path in test_inputs.items()
                        ]
                    elif mutation.startswith("copy_post_"):
                        action, consumer = mutation.removeprefix("copy_post_").split(":")
                        mutate_copy(action, consumer)
                    elif mutation.startswith("copy_restored:"):
                        mutate_copy("restored", mutation.partition(":")[2])
                    elif mutation == "revision":
                        live_revision = "b" * 40
                    elif mutation == "dirty":
                        live_status = " M source.cpp"
                    elif mutation == "registration":
                        # Preserve names and labels while changing what CTest runs.
                        live_inventory_output = altered_inventory_output
                    kwargs["stdout"].write(b"fixture CTest passed\n")
                    return subprocess.CompletedProcess(command, 0)
                return subprocess.CompletedProcess(command, 0, stdout=output, stderr="")

            def ctest_process(command, **kwargs):
                result = external_command(command, **kwargs)
                kwargs["stdout"].flush()
                return nullcontext(SimpleNamespace(
                    returncode=result.returncode, poll=lambda: result.returncode))

            try:
                console = StringIO()
                resolver = (patch.object(Path, "resolve", resolve_copy)
                            if not filesystem_symlinks and "escape" in mutation
                            else nullcontext())
                with patch.object(subprocess, "run", side_effect=external_command), \
                     patch.object(subprocess, "Popen", side_effect=ctest_process), \
                     resolver, redirect_stdout(console), redirect_stderr(StringIO()):
                    if mutation in {"none", "restored", "input_restored"} or \
                            mutation.startswith("copy_restored:"):
                        runner(args)
                        receipt = json.loads(stamp.read_text(encoding="utf-8"))
                        require(receipt["status"] == "passed" and
                                receipt["test_input_artifacts"] ==
                                artifact_records(test_inputs, source, build),
                                "unchanged gate execution did not bind its generated test inputs")
                    else:
                        expect_rejection(lambda: runner(args),
                                         f"{runner.__name__} execution changed {mutation}")
                        require(not stamp.exists(),
                                "changed execution retained a promotable receipt")
                    if mutation == "ctest_failure":
                        log_name = ("native_build_gate_ctest.log" if native else
                                    "mandatory_gate_ctest.log")
                        retained = stamp.with_name(log_name).read_text(encoding="utf-8")
                        for diagnostic in ("GateFixture.DiagnosticFailure ***Failed",
                                           "fixture CTest stderr diagnostic"):
                            require(diagnostic in console.getvalue() and
                                    diagnostic in retained,
                                    "failed CTest diagnostics were lost from console or log")
                preflight_failure = mutation in {
                    "input_omitted", "input_extra", "input_wrong_selector",
                } or mutation.startswith("copy_pre_")
                require(executed != preflight_failure,
                        "input control did not enforce the CTest execution boundary")
            finally:
                # Reuse the immutable fixture instead of rewriting all its
                # artifacts after controls which leave most files untouched.
                for path in changed_paths:
                    if path.is_symlink():
                        path.unlink()
                    path.write_bytes(originals[path])
    for path, payload in originals.items():
        require(path.is_file() and not path.is_symlink() and path.read_bytes() == payload,
                f"execution controls did not restore their fixture: {path}")


def self_test_persistent_output(source: Path, build: Path, tested: dict,
                                products: dict, test_inputs: dict, inventory: dict) -> None:
    from contextlib import redirect_stdout
    from io import StringIO

    for return_code in (0, 7):
        command = [sys.executable, "-c",
                   "import os, sys; os.write(1, b'first-\\xff\\r\\n'); "
                   f"os.write(2, b'second-\\xfe'); sys.exit({return_code})"]
        log = build / f"completed-output-{return_code}.log"
        console = StringIO()
        with redirect_stdout(console):
            if return_code:
                expect_rejection(lambda: run_ctest_logged(command, log, "fixture failed"),
                                 "real child nonzero exit")
            else:
                run_ctest_logged(command, log, "fixture failed")
        payload = log.read_bytes()
        require(payload.endswith(b"first-\xff\r\nsecond-\xfe" +
                                 f"\nreturn_code: {return_code}\n".encode("utf-8")),
                "completed CTest output bytes or return code changed")
        require(console.getvalue() == "[CTest gate] first-\ufffd\r\n[CTest gate] second-\ufffd",
                "completed CTest console output was lost or duplicated")

    # Exercise the actual full/native gate until its real child is running.
    # Only source/inventory discovery and the CTest executable are substituted.
    worker = r"""
import argparse, importlib.util, json, subprocess, sys
from pathlib import Path
spec = importlib.util.spec_from_file_location("gate", sys.argv[1])
gate = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gate)
fixture = json.loads(Path(sys.argv[2]).read_text())
args = argparse.Namespace(**fixture["args"])
for key in ("source_root", "build_dir", "stamp", "ctest"):
    setattr(args, key, Path(getattr(args, key)))
gate.git_identity = lambda root: (args.source_revision, True)
names, digest = gate.inspect_inventory(fixture["inventory"])
gate.read_inventory = lambda *unused: (fixture["inventory"], names, digest)
original_popen = subprocess.Popen
child = r'''
import os, sys, time
from pathlib import Path
root = Path(sys.argv[1])
os.write(1, b"live stdout\r\npartial-stdout-\xff")
os.write(2, b"live stderr\r\npartial-stderr-\xfe")
(root / "ready").write_text(str(os.getpid()))
deadline = time.monotonic() + 15
while not (root / "release").exists() and time.monotonic() < deadline:
    time.sleep(0.01)
# Close inherited log handles before publishing completion, including on Windows.
sys.stdout.close()
sys.stderr.close()
os.close(1)
os.close(2)
(root / "finished.tmp").write_text("child released")
(root / "finished.tmp").replace(root / "finished")
'''
def real_child(command, **kwargs):
    return original_popen([sys.executable, "-u", "-c", child, fixture["control"]], **kwargs)
subprocess.Popen = real_child
runner = gate.run_native_build_gate if fixture["native"] else gate.run_gate
runner(args)
"""
    for native in (False, True):
        control = build / ("persistent-native" if native else "persistent-full")
        control.mkdir()
        stamp = control / "gate.json"
        stamp.write_text("stale receipt\n", encoding="utf-8")
        args = {
            "source_root": str(source), "build_dir": str(build), "stamp": str(stamp),
            "source_revision": "a" * 40, "source_tree_clean": "true",
            "alignment_mode": "qualification", "ctest": "fixture-ctest", "config": "Release",
            "tested_artifact": [f"{name}={path}" for name, path in tested.items()],
            "product_artifact": [f"{name}={path}" for name, path in products.items()],
            "test_input_artifact": [f"{name}={path}" for name, path in test_inputs.items()],
        }
        fixture = control / "fixture.json"
        fixture.write_text(json.dumps({"args": args, "inventory": inventory,
                                       "native": native, "control": str(control)}),
                           encoding="utf-8")
        log = control / ("native_build_gate_ctest.log" if native else
                         "mandatory_gate_ctest.log")
        with (control / "worker.log").open("wb") as worker_log:
            process = subprocess.Popen([sys.executable, "-u", "-c", worker,
                                        str(Path(__file__).resolve()), str(fixture)],
                                       stdout=worker_log, stderr=subprocess.STDOUT)
            try:
                deadline = time.monotonic() + 10
                while not (control / "ready").exists() and process.poll() is None:
                    require(time.monotonic() < deadline, "live CTest fixture did not start")
                    time.sleep(0.01)
                require(process.poll() is None and (control / "ready").exists(),
                        "gate exited before the live-output assertion")
                payload = log.read_bytes() if log.exists() else b""
                for marker in (b"live stdout\r\npartial-stdout-\xff",
                               b"live stderr\r\npartial-stderr-\xfe"):
                    require(marker in payload, "running child output was not persisted byte-for-byte")
                require(b"return_code:" not in payload and not stamp.exists(),
                        "running child produced completion evidence")
                worker_output = control / "worker.log"
                while b"partial-stderr-" not in worker_output.read_bytes():
                    require(process.poll() is None and time.monotonic() < deadline,
                            "live CTest output did not reach the build console")
                    time.sleep(0.01)
                process.terminate()
                require(process.wait(timeout=10) != 0, "terminated gate reported success")
                require(log.read_bytes() == payload and not stamp.exists(),
                        "gate interruption lost diagnostics or retained a receipt")
            finally:
                if process.poll() is None:
                    process.terminate()
                    process.wait(timeout=10)
                # Release the owned child even when an assertion fails. The
                # child's own deadline also bounds an interrupted self-test.
                (control / "release").write_text("release", encoding="utf-8")
                if (control / "ready").exists():
                    deadline = time.monotonic() + 10
                    while not (control / "finished").exists():
                        require(time.monotonic() < deadline, "live CTest fixture did not finish")
                        time.sleep(0.01)


def self_test() -> None:
    from contextlib import nullcontext
    from unittest.mock import patch

    # Qualification receipts must also be readable by the installed authority.
    # Catch additions that update the Python producer but strand the C++ reader.
    runtime_source = (Path(__file__).resolve().parents[1] /
                      "src/sirius/app/alignment_authority.cpp").read_text(encoding="utf-8")
    runtime_block = re.search(r"kTestInputArtifacts\s*=\s*\{\{(.*?)\}\};",
                              runtime_source, re.DOTALL)
    require(runtime_block is not None, "runtime test-input contract is unavailable")
    runtime_inputs = re.findall(r'\{\s*"([^\"]+)"\s*,\s*"([^\"]+)"\s*\}',
                                runtime_block[1])
    require(len(runtime_inputs) == len(TEST_INPUT_PATHS) and
            dict(runtime_inputs) == TEST_INPUT_PATHS,
            "build-gate producer and installed reader disagree on generated test inputs")
    with tempfile.TemporaryDirectory(prefix="sirius-build-gate-") as temporary:
        root = Path(temporary)
        source = root / "source"
        build = root / "build"
        installed = root / "installed"
        source.mkdir()
        build.mkdir()
        installed.mkdir()

        tested_paths = {}
        for name in TESTED_ARTIFACTS:
            path = build / "tests" / name
            if name in {"sirius_backend_tests", "sirius_render_tests"}:
                path = path / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(f"tested:{name}\n".encode())
            tested_paths[name] = path
        product_paths = {}
        for name in RELEASE_PRODUCTS:
            path = build / "products" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(f"product:{name}\n".encode())
            product_paths[name] = path

        test_input_paths = {}
        for name in TEST_INPUT_ARTIFACTS:
            path = build / TEST_INPUT_PATHS[name]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(f"test-input:{name}\n".encode())
            test_input_paths[name] = path

        # Distinct executable volumes expose omissions of either consumer.
        # The fixture copies retain the original canonical artifact selectors.
        for consumer in ("sirius_backend_tests", "sirius_render_tests"):
            resource_root = tested_paths[consumer].parent / "resources"
            for name, original in test_input_paths.items():
                destination = resource_root / TEST_INPUT_PATHS[name]
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(original.read_bytes())
            for name in ("trace_spv", "trace_fp32comp_spv", "trace_fp64_spv"):
                destination = resource_root / INSTALLED_PRODUCTS[name].removeprefix(
                    "share/sirius/")
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_bytes(product_paths[name].read_bytes())

        probe = build / "symlink-capability-control"
        try:
            probe.symlink_to(test_input_paths["portable_binary32_reference"])
            filesystem_symlinks = True
        except (OSError, NotImplementedError):
            filesystem_symlinks = False
        finally:
            if probe.is_symlink():
                probe.unlink()
        print("escaping-copy controls: " +
              ("filesystem symlinks" if filesystem_symlinks else
               "simulated resolved paths (filesystem symlink creation unavailable)"))

        names = set(NATIVE_BUILD_EVIDENCE_TESTS)
        names.update(
            f"GateFixture.Case{index}"
            for index in range(TEST_FLOOR - len(NATIVE_BUILD_EVIDENCE_TESTS))
        )
        inventory = {
            "kind": "ctestInfo",
            "version": {"major": 1, "minor": 0},
            "tests": [
                {"name": name, "properties": [{"name": "LABELS", "value": ["Mandatory"]}]}
                for name in sorted(names)
            ],
        }
        inventory_names, inventory_digest = inspect_inventory(inventory)
        junit = build / "mandatory_gate_junit.xml"
        junit.write_text(
            "<testsuite>" + "".join(f'<testcase name="{name}"/>' for name in sorted(names))
            + "</testsuite>\n", encoding="utf-8")
        log = build / "mandatory_gate_ctest.log"
        log.write_text("self-test pass\n", encoding="utf-8")
        junit_names, summary = inspect_junit(junit)
        require(junit_names == inventory_names, "self-test JUnit/inventory control diverged")
        tested = artifact_records(tested_paths, source, build)
        products = artifact_records(product_paths, source, build)
        test_inputs = artifact_records(test_input_paths, source, build)
        document = {
            "schema_version": SCHEMA_VERSION,
            "status": "passed",
            "alignment_mode": "release",
            "source": {"revision": "a" * 40, "clean": True},
            "ctest": {
                "inventory_sha256": inventory_digest,
                "junit": artifact_records({"junit": junit}, source, build)["junit"],
                "log": artifact_records({"log": log}, source, build)["log"],
                "registered": len(names),
                **summary,
            },
            "inputs": {
                "operating_model_sha256": products["operating_model"]["sha256"],
                "alignment_receipt_sha256": products["alignment_receipt"]["sha256"],
            },
            "tested_artifacts": tested,
            "product_artifacts": products,
            "test_input_artifacts": test_inputs,
        }
        validate_document(document)
        verify_recorded_files(document, source, build)
        qualification = copy.deepcopy(document)
        qualification["alignment_mode"] = "qualification"
        validate_document(qualification)

        native_junit = build / "native_build_gate_junit.xml"
        native_junit.write_text(
            "<testsuite>" + "".join(
                f'<testcase name="{name}"/>'
                for name in sorted(NATIVE_BUILD_EVIDENCE_TESTS)
            ) + "</testsuite>\n",
            encoding="utf-8",
        )
        native_log = build / "native_build_gate_ctest.log"
        native_log.write_text("self-test native build pass\n", encoding="utf-8")
        native_names, native_summary = inspect_junit(native_junit)
        require(native_names == set(NATIVE_BUILD_EVIDENCE_TESTS),
                "self-test native authority selection diverged")
        native = {
            "schema_version": SCHEMA_VERSION,
            "kind": NATIVE_BUILD_GATE_KIND,
            "status": "passed",
            "alignment_mode": "qualification",
            "source": {"revision": "a" * 40, "clean": True},
            "ctest": {
                "inventory_sha256": inventory_digest,
                "junit": artifact_records(
                    {"junit": native_junit}, source, build
                )["junit"],
                "log": artifact_records({"log": native_log}, source, build)["log"],
                "registered": len(names),
                "selected": len(native_names),
                "selection": sorted(native_names),
                **native_summary,
            },
            "inputs": {
                "operating_model_sha256": products["operating_model"]["sha256"],
                "alignment_receipt_sha256": products["alignment_receipt"]["sha256"],
            },
            "tested_artifacts": tested,
            "product_artifacts": products,
            "test_input_artifacts": test_inputs,
        }
        validate_native_build_document(native)
        verify_recorded_files(native, source, build)
        for authority, validator in ((document, validate_document),
                                     (native, validate_native_build_document)):
            for version in (1, 2.0, 2.5, "2", True, 2**64 + 2):
                invalid_version = copy.deepcopy(authority)
                invalid_version["schema_version"] = version
                expect_rejection(lambda: validator(invalid_version),
                                 f"non-v2-integer gate version {version!r}")
            absent = copy.deepcopy(authority)
            absent.pop("test_input_artifacts")
            expect_rejection(lambda: validator(absent), "absent test input map")
            extra = copy.deepcopy(authority)
            extra["test_input_artifacts"]["unexpected"] = test_inputs["smoke_spv"]
            expect_rejection(lambda: validator(extra), "extra test input")
            for name, path in test_input_paths.items():
                missing = copy.deepcopy(authority)
                missing["test_input_artifacts"].pop(name)
                expect_rejection(lambda: validator(missing), f"missing test input {name}")
                for field, value in (("root", "source"), ("path", "unrelated/kernel"),
                                     ("bytes", 0), ("sha256", "invalid")):
                    malformed = copy.deepcopy(authority)
                    malformed["test_input_artifacts"][name][field] = value
                    expect_rejection(lambda: validator(malformed),
                                     f"invalid {name} record {field}")
                altered = copy.deepcopy(authority)
                altered["test_input_artifacts"][name]["sha256"] = "0" * 64
                expect_rejection(lambda: verify_recorded_files(altered, source, build),
                                 f"altered test input digest {name}")
                original_input = path.read_bytes()
                path.unlink()
                expect_rejection(lambda: verify_recorded_files(authority, source, build),
                                 f"missing recorded test input file {name}")
                replacement = bytearray(original_input)
                replacement[-1] ^= 1
                path.write_bytes(replacement)
                expect_rejection(lambda: verify_recorded_files(authority, source, build),
                                 f"substituted recorded test input file {name}")
                path.write_bytes(original_input)
            for consumer in ("sirius_backend_tests", "sirius_render_tests"):
                consumed = (tested_paths[consumer].parent / "resources" /
                            TEST_INPUT_PATHS["portable_binary32_reference"])
                original_copy = consumed.read_bytes()
                consumed.unlink()
                expect_rejection(lambda: verify_recorded_files(authority, source, build),
                                 f"missing {consumer} consumed copy")
                outside = build / "escaping-recorded-copy"
                outside.write_bytes(original_copy)
                original_resolve = Path.resolve

                def resolve_copy(path, *args, **kwargs):
                    return outside if path == consumed else original_resolve(path, *args, **kwargs)

                if filesystem_symlinks:
                    consumed.symlink_to(outside)
                else:
                    consumed.write_bytes(original_copy)
                resolver = (nullcontext() if filesystem_symlinks else
                            patch.object(Path, "resolve", resolve_copy))
                with resolver:
                    expect_rejection(lambda: verify_recorded_files(authority, source, build),
                                     f"hash-identical escaping {consumer} consumed copy")
                consumed.unlink()
                replacement = bytearray(original_copy)
                replacement[-1] ^= 1
                consumed.write_bytes(replacement)
                expect_rejection(lambda: verify_recorded_files(authority, source, build),
                                 f"tampered {consumer} consumed copy")
                consumed.write_bytes(original_copy)
            verify_recorded_files(authority, source, build)

        development = copy.deepcopy(document)
        development["alignment_mode"] = "development"
        development["source"]["clean"] = False
        validate_document(development)
        development["test_input_artifacts"] = {}
        expect_rejection(lambda: validate_document(development),
                         "kernel-enabled development gate omitted test inputs")
        for name in ("trace_spv", "trace_fp32comp_spv", "trace_fp64_spv"):
            development["product_artifacts"].pop(name)
        expect_rejection(lambda: validate_document(development),
                         "kernel-free development gate omitted exact arithmetic expectations")
        development["test_input_artifacts"] = {
            "portable_binary32_reference": test_inputs["portable_binary32_reference"]}
        validate_document(development)
        verify_recorded_files(development, source, build)
        development["test_input_artifacts"] = test_inputs
        expect_rejection(lambda: validate_document(development),
                         "kernel-free development gate has unexpected test inputs")

        weakened_native = copy.deepcopy(native)
        weakened_native["ctest"]["selection"].pop()
        weakened_native["ctest"]["selected"] -= 1
        weakened_native["ctest"]["executed"] -= 1
        expect_rejection(lambda: validate_native_build_document(weakened_native),
                         "weakened native build authority selection")
        runtime_claim = copy.deepcopy(native)
        runtime_claim["kind"] = "sirius-native-runtime-gate"
        expect_rejection(lambda: validate_native_build_document(runtime_claim),
                         "native build gate relabelled as runtime evidence")
        dirty_qualification = copy.deepcopy(qualification)
        dirty_qualification["source"]["clean"] = False
        expect_rejection(lambda: validate_document(dirty_qualification),
                         "dirty qualification source")
        incomplete_qualification = copy.deepcopy(qualification)
        incomplete_qualification["product_artifacts"].pop("trace_spv")
        expect_rejection(lambda: validate_document(incomplete_qualification),
                         "incomplete qualification product")

        for key, value in (
            ("schema_version", 1),
            ("status", "claimed"),
            ("alignment_mode", "development"),
        ):
            mutated = copy.deepcopy(document)
            mutated[key] = value
            if key == "alignment_mode":
                mutated["source"]["clean"] = False
                mutated["product_artifacts"].pop("trace_spv")
                validate_document(mutated)
            else:
                expect_rejection(lambda item=mutated: validate_document(item), f"mutated {key}")
        dirty = copy.deepcopy(document)
        dirty["source"]["clean"] = False
        expect_rejection(lambda: validate_document(dirty), "dirty release source")
        missing_test = copy.deepcopy(document)
        missing_test["tested_artifacts"].pop("sirius_core_tests")
        expect_rejection(lambda: validate_document(missing_test), "missing test executable")
        traversal = copy.deepcopy(document)
        traversal["tested_artifacts"]["sirius"]["path"] = "../escape"
        expect_rejection(lambda: verify_recorded_files(traversal, source, build),
                         "artifact path traversal")

        original = product_paths["sirius"].read_bytes()
        product_paths["sirius"].write_bytes(b"tampered\n")
        expect_rejection(lambda: verify_recorded_files(document, source, build),
                         "tampered product")
        product_paths["sirius"].write_bytes(original)

        skipped = build / "skipped.xml"
        skipped.write_text('<testsuite><testcase name="skip"><skipped/></testcase></testsuite>\n',
                           encoding="utf-8")
        expect_rejection(lambda: inspect_junit(skipped), "skipped Mandatory test")

        stamp = build / "mandatory_gate.json"
        atomic_write_json(stamp, document)
        for name, record in products.items():
            destination = installed_product_path(installed, name, "")
            destination.parent.mkdir(parents=True, exist_ok=True)
            source_path = resolve_record(record, source, build)
            destination.write_bytes(source_path.read_bytes())
        installed_stamp = installed / "share/sirius/model/mandatory_gate.json"
        installed_stamp.parent.mkdir(parents=True, exist_ok=True)
        installed_stamp.write_bytes(stamp.read_bytes())
        verify_installed(document, installed, stamp, "")

        packaged = copy.deepcopy(document)
        relative = INSTALLED_PRODUCTS[PACKAGED_VULKAN_DRIVER].removeprefix("share/sirius/")
        driver = tested_paths["sirius"].parent / "resources" / relative
        destinations = [
            tested_paths[consumer].parent / "resources" / relative
            for consumer in ("sirius_backend_tests", "sirius_render_tests")
        ]
        installed_driver = installed_product_path(installed, PACKAGED_VULKAN_DRIVER, "")
        for path in (driver, *destinations, installed_driver):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"staged driver")
        packaged["product_artifacts"].update(
            artifact_records({PACKAGED_VULKAN_DRIVER: driver}, source, build))
        validate_document(packaged)
        verify_recorded_files(packaged, source, build)
        atomic_write_json(stamp, packaged)
        installed_stamp.write_bytes(stamp.read_bytes())
        verify_installed(packaged, installed, stamp, "")
        installed_driver.write_bytes(b"stale driver")
        expect_rejection(lambda: verify_installed(packaged, installed, stamp, ""),
                         "stale installed software Vulkan driver")
        destinations[0].unlink()
        expect_rejection(lambda: verify_recorded_files(packaged, source, build),
                         "missing test-consumed software Vulkan driver")
        packaged["product_artifacts"][PACKAGED_VULKAN_DRIVER]["path"] = (
            destinations[1].relative_to(build).as_posix())
        expect_rejection(lambda: validate_document(packaged),
                         "substituted software Vulkan driver selector")
        atomic_write_json(stamp, document)
        installed_stamp.write_bytes(stamp.read_bytes())

        (installed / "share/sirius/kernels/trace.spv").write_bytes(b"stale\n")
        expect_rejection(lambda: verify_installed(document, installed, stamp, ""),
                         "stale installed product")

        self_test_execution_inputs(source, build, tested_paths, product_paths,
                                   test_input_paths, inventory, filesystem_symlinks)
        self_test_persistent_output(source, build, tested_paths, product_paths,
                                    test_input_paths, inventory)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument(
        "--action",
        choices=("run", "check", "run-native-build", "check-native-build"),
    )
    parser.add_argument("--stamp", type=Path)
    parser.add_argument("--alignment-mode", choices=("development", "qualification", "release"))
    parser.add_argument("--source-root", type=Path)
    parser.add_argument("--build-dir", type=Path)
    parser.add_argument("--source-revision")
    parser.add_argument("--source-tree-clean", choices=("true", "false"))
    parser.add_argument("--ctest", type=Path)
    parser.add_argument("--config", default="")
    parser.add_argument("--tested-artifact", action="append", default=[])
    parser.add_argument("--product-artifact", action="append", default=[])
    parser.add_argument("--test-input-artifact", action="append", default=[])
    parser.add_argument("--installed-root", type=Path)
    parser.add_argument("--packaged-vulkan-driver", action="store_true")
    parser.add_argument("--executable-suffix", default="")
    args = parser.parse_args()
    try:
        if args.self_test:
            self_test()
            print("build-gate receipt rejected missing, stale, skipped, and tampered evidence")
            return 0
        required = (
            args.action, args.stamp, args.alignment_mode, args.source_root,
            args.build_dir, args.ctest,
        )
        if any(value is None for value in required):
            raise ValueError("--action, --stamp, --alignment-mode, --source-root, "
                             "--build-dir, and --ctest are required")
        if args.action in {"run", "run-native-build"}:
            if args.source_revision is None or args.source_tree_clean is None:
                raise ValueError("run requires --source-revision and --source-tree-clean")
            if args.action == "run":
                run_gate(args)
            else:
                run_native_build_gate(args)
        elif args.action == "check-native-build":
            check_native_build_gate(args)
        else:
            check_gate(args)
        return 0
    except ValueError as error:
        parser.exit(1, f"build gate: {error}\n")


if __name__ == "__main__":
    sys.exit(main())
