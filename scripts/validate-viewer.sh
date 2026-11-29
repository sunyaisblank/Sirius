#!/usr/bin/env bash
# Produce revision-bound evidence that a real GLFW window received keyboard and
# pointer events through the host window system. Headless handler tests are a
# prerequisite, but they are intentionally not accepted as this attestation.

set -euo pipefail

PRESET="${SIRIUS_PRESET:-linux-ci}"
EXPECTED_DEVICE="${SIRIUS_EXPECT_DEVICE_PATTERN:-Radeon 780M}"
OUT_ROOT="${SIRIUS_VIEWER_OUTPUT_DIR:-renders/viewer-validation}"
REUSE_QUALIFICATION_ATTESTATION="${SIRIUS_REUSE_QUALIFICATION_ATTESTATION:-}"
RUN_ID="$(date +%Y%m%d-%H%M%S)"

if [[ -n "$(git status --porcelain --untracked-files=normal)" ]]; then
    echo "source tree is dirty; commit or remove every tracked and untracked change before attestation"
    exit 1
fi
SOURCE_REVISION="$(git rev-parse HEAD)"

assert_source_identity() {
    if [[ "$(git rev-parse HEAD)" != "$SOURCE_REVISION" ]] ||
       [[ -n "$(git status --porcelain --untracked-files=normal)" ]]; then
        echo "source revision or cleanliness changed during viewer attestation"
        exit 1
    fi
}

for command in cmake python3 timeout xdotool; do
    command -v "$command" >/dev/null || {
        echo "required viewer-attestation command is unavailable: $command"
        exit 1
    }
done

[[ -n "${DISPLAY:-}" ]] || { echo "native viewer validation requires DISPLAY"; exit 1; }

mkdir -p "$OUT_ROOT"
OUT="$(mktemp -d "$OUT_ROOT/$RUN_ID-XXXXXX")"
OUT="$(cd "$OUT" && pwd -P)"
RUN_ID="$(basename "$OUT")"
LOG="$OUT/validation-$RUN_ID.log"
TRANSCRIPT="$OUT/input-transcript-$RUN_ID.log"
EVIDENCE_LOG="$OUT/validation-transcript-$RUN_ID.log"
DEVICE_JSON="$OUT/device-$RUN_ID.json"
TEST_REPORT="$OUT/viewer-tests.xml"
CTEST_INVENTORY="$OUT/ctest-inventory.json"
ATTESTATION="$OUT/attestation-$RUN_ID.json"

say() { echo "== $*" | tee -a "$LOG"; }

VIEWER_PID=""
stop_viewer() {
    if [[ -n "$VIEWER_PID" ]] && kill -0 "$VIEWER_PID" 2>/dev/null; then
        kill "$VIEWER_PID" 2>/dev/null || true
        wait "$VIEWER_PID" 2>/dev/null || true
    fi
}
trap stop_viewer EXIT

say "Sirius native viewer-input validation ($(date -u +%FT%TZ))"
say "host: $(uname -a)"
if ! timeout 10s python3 scripts/viewer-x11-pointer.py --check 2>&1 | tee -a "$LOG"; then
    say "X11 input preflight failed. Check DISPLAY and XTEST on the viewer desktop."
    exit 1
fi
if [[ -z "$REUSE_QUALIFICATION_ATTESTATION" ]]; then
    say "source revision: $SOURCE_REVISION"
else
    say "viewer source revision: $SOURCE_REVISION"
fi

SIRIUS="./bin/$PRESET/src/sirius/app/sirius"
QUALIFICATION_EXECUTABLE="$OUT/qualification-sirius.bin"
ALIGNMENT_RECEIPT="$OUT/alignment_receipt.json"
MANDATORY_GATE="$OUT/mandatory_gate.json"

select_physical_device() {
    SYSTEM_JSON=$("$SIRIUS" --json info system)
    if ! SELECTION=$(
        SYSTEM_JSON="$SYSTEM_JSON" EXPECTED_DEVICE="$EXPECTED_DEVICE" python3 - <<'PY'
import json
import os

data = json.loads(os.environ["SYSTEM_JSON"])
devices = data.get("backends", {}).get("vulkan", {}).get("devices", [])
physical = [item for item in devices if item.get("kind") in {"integrated", "discrete"}]
expected = os.environ["EXPECTED_DEVICE"].casefold()
matched = [
    item for item in physical
    if expected in str(item.get("name", "")).casefold()
]
if len(matched) != 1:
    names = ", ".join(str(item.get("name", "<unnamed>")) for item in physical)
    raise SystemExit(
        "physical viewer selection must resolve exactly one device matching "
        f"{os.environ['EXPECTED_DEVICE']!r}; found: {names}"
    )
selected = matched[0]
print(f"{selected['index']}\t{selected['name']}")
PY
    ); then
        say "physical Vulkan device selection failed"
        exit 1
    fi
    IFS=$'\t' read -r SELECTED_INDEX SELECTED_DEVICE <<<"$SELECTION"
    export SIRIUS_VULKAN_DEVICE="$SELECTED_INDEX"
}

if [[ -z "$REUSE_QUALIFICATION_ATTESTATION" ]]; then
    say "[1/6] configure + build ($PRESET)"
    cmake --preset "$PRESET" \
        -DSIRIUS_ALIGNMENT_MODE=qualification \
        -DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON 2>&1 | tee -a "$LOG"
    cmake --build --preset "$PRESET" --target SiriusAlignmentGate sirius -j"$(nproc)" \
        2>&1 | tee -a "$LOG"
    [[ -x "$SIRIUS" ]] || { say "sirius binary missing at $SIRIUS"; exit 1; }
    say "selecting the physical Vulkan device before Mandatory"
    select_physical_device
    cmake --build --preset "$PRESET" --target RunMandatoryTests -j"$(nproc)" \
        2>&1 | tee -a "$LOG"
    cp "$SIRIUS" "$QUALIFICATION_EXECUTABLE"
    ALIGNMENT_RECEIPT_SOURCE="bin/$PRESET/generated/sirius/alignment_receipt.json"
    [[ -s "$ALIGNMENT_RECEIPT_SOURCE" ]] || {
        say "compiled-authority alignment receipt missing at $ALIGNMENT_RECEIPT_SOURCE"
        exit 1
    }
    cp "$ALIGNMENT_RECEIPT_SOURCE" "$ALIGNMENT_RECEIPT"
    MANDATORY_GATE_SOURCE="bin/$PRESET/generated/sirius/mandatory_gate.json"
    [[ -s "$MANDATORY_GATE_SOURCE" ]] || {
        say "qualification build-gate receipt missing at $MANDATORY_GATE_SOURCE"
        exit 1
    }
    cp "$MANDATORY_GATE_SOURCE" "$MANDATORY_GATE"
    QUALIFICATION_RESOURCE_ROOT="$(dirname "$SIRIUS")/resources"
    QUALIFICATION_PRODUCTS=(
        "operating_model=model/operating_model.json"
        "starfield=assets/Starfield.png"
        "trace_fp32comp_spv=kernels/trace_fp32comp.spv"
        "trace_fp64_spv=kernels/trace_fp64.spv"
        "trace_spv=kernels/trace.spv"
        "viewer_rdsd003a_fragment=shaders/RDSD003A.frag"
        "viewer_rdsd003a_vertex=shaders/RDSD003A.vert"
    )
    for product in "${QUALIFICATION_PRODUCTS[@]}"; do
        logical_name="${product%%=*}"
        relative_path="${product#*=}"
        source_path="$QUALIFICATION_RESOURCE_ROOT/$relative_path"
        [[ -s "$source_path" ]] || {
            say "qualification product missing at $source_path"
            exit 1
        }
        cp "$source_path" "$OUT/qualification-product-$logical_name"
    done
else
    say "[1/6] verify and reuse exact hardware qualification authority ($PRESET)"
    [[ -x "$SIRIUS" ]] || { say "reusable sirius binary missing at $SIRIUS"; exit 1; }
    python3 scripts/reuse_qualification_evidence.py \
        --record "$REUSE_QUALIFICATION_ATTESTATION" \
        --candidate "$SIRIUS" \
        --output-dir "$OUT" \
        --expected-revision "$SOURCE_REVISION" \
        --device-pattern "$EXPECTED_DEVICE" 2>&1 | tee -a "$LOG"
    cat "$OUT/reused-qualification-transcript.log" >>"$LOG"
fi

say "[2/6] physical-device and readiness precondition"

if [[ -n "$REUSE_QUALIFICATION_ATTESTATION" ]]; then
    select_physical_device
fi
SYSTEM_JSON=$("$SIRIUS" --json info system)
printf '%s\n' "$SYSTEM_JSON" | tee -a "$LOG"
printf '%s\n' "$SYSTEM_JSON" >"$DEVICE_JSON"
say "selected device[$SELECTED_INDEX]: $SELECTED_DEVICE"

set +e
READINESS=$("$SIRIUS" --json info readiness)
READINESS_STATUS=$?
set -e
if [[ "$READINESS_STATUS" -ne 0 && "$READINESS_STATUS" -ne 1 ]]; then
    say "readiness command failed unexpectedly with status $READINESS_STATUS"
    exit 1
fi
READINESS="$READINESS" SELECTED_INDEX="$SELECTED_INDEX" python3 - <<'PY'
import json
import os

data = json.loads(os.environ["READINESS"])
vulkan = data.get("backends", {}).get("vulkan", {})
if not data.get("evidence_generation_ready") or not vulkan.get("ready"):
    raise SystemExit(f"Vulkan viewer backend is not ready: {vulkan.get('reason', '')}")
if vulkan.get("selected_device_index") != int(os.environ["SELECTED_INDEX"]):
    raise SystemExit("viewer readiness selected a different Vulkan device")
PY
if [[ -z "$REUSE_QUALIFICATION_ATTESTATION" ]]; then
    say "readiness: evidence_generation=true vulkan=true selected_device_index=$SELECTED_INDEX"
else
    say "viewer live readiness: evidence_generation=true vulkan=true selected_device_index=$SELECTED_INDEX"
fi

if [[ -z "$REUSE_QUALIFICATION_ATTESTATION" ]]; then
    say "[3/6] verify the full Mandatory test estate on the selected driver"
    ctest --test-dir "bin/$PRESET" --show-only=json-v1 >"$CTEST_INVENTORY"
    python3 - "$MANDATORY_GATE" "bin/$PRESET" "$CTEST_INVENTORY" \
        "$TEST_REPORT" "$SOURCE_REVISION" <<'PYTESTINPUTS' 2>&1 | tee -a "$LOG"
import importlib.util
from pathlib import Path
import sys
spec = importlib.util.spec_from_file_location("attestation", "scripts/verify-attestation.py")
verifier = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
gate, build, inventory, report_path = map(Path, sys.argv[1:5])
verifier.copy_qualification_test_inputs(gate, build, report_path.parent)
report = verifier.stage_qualification_ctest(gate, build, inventory, report_path, sys.argv[5])
print(f"100% tests passed, 0 tests failed out of {report['cases']}")
PYTESTINPUTS
else
    say "[3/6] exact full estate reused from verified hardware authority"
fi

say "[4/6] create a native Vulkan window, publish a frame, and inject host input events"
# GLFW can connect to the default Wayland socket even without WAYLAND_DISPLAY.
# Select X11 explicitly so discovery and native input use the same window system.
env -u WAYLAND_DISPLAY XDG_SESSION_TYPE=x11 SIRIUS_VIEWER_INPUT_TRANSCRIPT="$TRANSCRIPT" \
    "$SIRIUS" view --backend vulkan --width 1024 --height 768 >>"$LOG" 2>&1 &
VIEWER_PID="$!"

WINDOW_IDS=""
WINDOW_DEADLINE=$((SECONDS + 30))
while ((SECONDS < WINDOW_DEADLINE)) && kill -0 "$VIEWER_PID" 2>/dev/null; do
    if WINDOW_IDS="$(timeout 2s xdotool search --onlyvisible --all --pid "$VIEWER_PID" \
        --name '^Sirius -')" && [[ -n "$WINDOW_IDS" ]]; then
        break
    fi
    WINDOW_IDS=""
    sleep 0.1
done
if [[ -z "$WINDOW_IDS" ]]; then
    if kill -0 "$VIEWER_PID" 2>/dev/null; then
        say "no visible Sirius viewer window appeared within 30 seconds"
    else
        VIEWER_STATUS=0
        wait "$VIEWER_PID" || VIEWER_STATUS=$?
        VIEWER_PID=""
        say "Sirius viewer exited with status $VIEWER_STATUS before a visible window appeared"
    fi
    exit 1
fi
read -r WINDOW_ID _ <<<"$WINDOW_IDS"
[[ "$WINDOW_ID" =~ ^[0-9]+$ ]] || { say "xdotool returned no numeric window id"; exit 1; }

if ! timeout 10s python3 scripts/viewer-x11-pointer.py --locate "$WINDOW_ID" 2>&1 | tee -a "$LOG"; then
    say "The Sirius window has no usable client area. Run validation from an active X11 desktop."
    exit 1
fi

# Match the cold-pipeline allowance used by the progressive Vulkan gate.
FRAME_READY=0
FRAME_DEADLINE=$((SECONDS + 600))
while ((SECONDS < FRAME_DEADLINE)); do
    if grep -q '^frame-published backend=Vulkan ' "$TRANSCRIPT" 2>/dev/null; then
        FRAME_READY=1
        break
    fi
    kill -0 "$VIEWER_PID" 2>/dev/null || break
    sleep 0.1
done
[[ "$FRAME_READY" -eq 1 ]] || {
    say "the native Vulkan viewer published no frame within 600 seconds"
    exit 1
}

if ! timeout 10s xdotool windowactivate --sync "$WINDOW_ID" 2>>"$LOG"; then
    say "window activation could not be confirmed. Sending input to the selected X11 window."
fi
INPUT_START_LINE="$(wc -l <"$TRANSCRIPT")"
INITIAL_GENERATION="$(awk -F '[ =]' '/^tile-preview-published generation=/ {generation=$3} END {print generation}' "$TRANSCRIPT")"
[[ "$INITIAL_GENERATION" =~ ^[0-9]+$ ]] || {
    say "the native Vulkan viewer recorded no initial tile generation"
    exit 1
}
xdotool keydown --window "$WINDOW_ID" w
xdotool keyup --window "$WINDOW_ID" w
# Older xdotool builds call XWarpPointer even for absolute motion. Send
# motion and buttons explicitly through XTEST on the visible window.
python3 scripts/viewer-x11-pointer.py "$WINDOW_ID" 2>&1 | tee -a "$LOG"

REPLACEMENT_READY=0
REPLACEMENT_DEADLINE=$((SECONDS + 600))
while ((SECONDS < REPLACEMENT_DEADLINE)); do
    if awk -F '[ =]' -v start="$INPUT_START_LINE" -v initial="$INITIAL_GENERATION" '
        NR > start && /^pointer-callback kind=scroll / {scroll=1}
        NR > start && scroll && /^tile-preview-published generation=/ && $3 > initial {ready=1}
        END {exit !ready}
    ' "$TRANSCRIPT"; then
        REPLACEMENT_READY=1
        break
    fi
    kill -0 "$VIEWER_PID" 2>/dev/null || break
    sleep 0.1
done
[[ "$REPLACEMENT_READY" -eq 1 ]] || {
    say "the native Vulkan viewer published no replacement tile after input within 600 seconds"
    exit 1
}
xdotool key --window "$WINDOW_ID" Escape

if ! wait "$VIEWER_PID"; then
    VIEWER_PID=""
    say "viewer exited unsuccessfully after native input delivery"
    exit 1
fi
VIEWER_PID=""

say "[5/6] callback and progressive-frame transcript integrity"
[[ -s "$TRANSCRIPT" ]] || { say "viewer input transcript is missing or empty"; exit 1; }
grep -q '^window-created ' "$TRANSCRIPT" || { say "window creation was not recorded"; exit 1; }
grep -q '^frame-published backend=Vulkan ' "$TRANSCRIPT" || {
    say "no progressive Vulkan frame was recorded"
    exit 1
}
grep -q '^keyboard-callback key=87 action=press' "$TRANSCRIPT" || { say "no W press callback was recorded"; exit 1; }
grep -q '^keyboard-callback key=87 action=release' "$TRANSCRIPT" || { say "no W release callback was recorded"; exit 1; }
grep -q '^pointer-callback kind=cursor .* dragging=true' "$TRANSCRIPT" || { say "no cursor drag callback was recorded"; exit 1; }
grep -q '^pointer-callback kind=scroll ' "$TRANSCRIPT" || { say "no scroll callback was recorded"; exit 1; }
tee -a "$LOG" <"$TRANSCRIPT"
assert_source_identity

say "[6/6] machine-readable attestation"
# Freeze the evidence log before hashing it. Verifier output is appended only
# to the mutable operator log and therefore cannot invalidate the admitted file.
cp "$LOG" "$EVIDENCE_LOG"
python3 - "$ATTESTATION" "$TRANSCRIPT" "$EVIDENCE_LOG" "$DEVICE_JSON" \
    "$TEST_REPORT" "$ALIGNMENT_RECEIPT" "$MANDATORY_GATE" "$CTEST_INVENTORY" \
    "$SOURCE_REVISION" "$SYSTEM_JSON" "$SELECTED_INDEX" "$PRESET" "$SIRIUS" <<'PY'
import hashlib
import importlib.util
import json
import pathlib
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

(
    output_path,
    transcript_path,
    log_path,
    device_path,
    test_report_path,
    alignment_receipt_path,
    mandatory_gate_path,
    ctest_inventory_path,
    revision,
    system_text,
    selected_index,
    preset,
    candidate_executable_path,
) = sys.argv[1:]

spec = importlib.util.spec_from_file_location("attestation", "scripts/verify-attestation.py")
verifier = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verifier)
output = pathlib.Path(output_path)
root = output.parent
system = json.loads(system_text)
devices = system["backends"]["vulkan"]["devices"]
device = next(item for item in devices if item["index"] == int(selected_index))
test_cases = list(ET.parse(test_report_path).getroot().iter("testcase"))
test_report = {
    "cases": len(test_cases),
    "failures": sum(case.find("failure") is not None for case in test_cases),
    "errors": sum(case.find("error") is not None for case in test_cases),
    "skipped": sum(case.find("skipped") is not None for case in test_cases),
}
candidate_payload = pathlib.Path(candidate_executable_path).read_bytes()
if (test_report["cases"] == 0 or test_report["failures"] != 0
        or test_report["errors"] != 0 or test_report["skipped"] != 0):
    raise SystemExit(f"viewer JUnit report is not a complete green estate: {test_report}")
transcript_lines = pathlib.Path(transcript_path).read_text(encoding="utf-8").splitlines()
frame_count = sum(line.startswith("frame-published backend=Vulkan ")
                  for line in transcript_lines)
if frame_count < 1:
    raise SystemExit("viewer transcript contains no published Vulkan frame")
artifacts = {}
for source_text in (
    transcript_path,
    log_path,
    device_path,
    test_report_path,
    alignment_receipt_path,
    mandatory_gate_path,
    ctest_inventory_path,
    str(root / "qualification-sirius.bin"),
    str(root / "qualification-gate-junit"),
    str(root / "qualification-gate-log"),
    *(str(root / name) for name in verifier.QUALIFICATION_TEST_INPUT_EVIDENCE.values()),
    str(root / "qualification-product-operating_model"),
    str(root / "qualification-product-starfield"),
    str(root / "qualification-product-trace_fp32comp_spv"),
    str(root / "qualification-product-trace_fp64_spv"),
    str(root / "qualification-product-trace_spv"),
    str(root / "qualification-product-viewer_rdsd003a_fragment"),
    str(root / "qualification-product-viewer_rdsd003a_vertex"),
):
    source = pathlib.Path(source_text)
    payload = source.read_bytes()
    artifacts[source.name] = {
        "path": source.name,
        "bytes": len(payload),
        "sha256": hashlib.sha256(payload).hexdigest(),
    }

document = {
    "schema_version": 1,
    "status": "pass",
    "completed_utc": datetime.now(timezone.utc).isoformat(),
    "source_revision": revision,
    "domains": ["viewer-native-window-input"],
    "platform": {"os": system["platform"], "wsl2": system["wsl2"]},
    "device": device,
    "claims": {
        "preset": preset,
        "test_estate_passed": True,
        "test_report": test_report,
        "qualification_executable": {
            "artifact": "qualification-sirius.bin",
            "bytes": len(candidate_payload),
            "sha256": hashlib.sha256(candidate_payload).hexdigest(),
        },
        "runtime_ready": True,
        "viewer": {
            "backend": "Vulkan",
            "window_created": True,
            "frame_observed": True,
            "published_frame_count": frame_count,
            "keyboard_event_observed": True,
            "pointer_event_observed": True,
        },
    },
    "artifacts": artifacts,
}
output.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
PY

python3 scripts/verify-attestation.py "$ATTESTATION" 2>&1 | tee -a "$LOG"
assert_source_identity
say "PASS; log: $LOG"
say "PASS; attestation: $ATTESTATION"
