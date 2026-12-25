# Sirius external attestation domains

Local CPU and software-Vulkan evidence cannot close a native platform,
physical-device, native-window, or full-frame hardware claim. These domains
are `attestation_required` in `tests/operating_model.json`; an absent record is
`UNEXECUTED`, not a failure and not a pass.

Every admitted record uses schema version 1 and passes:

```bash
python3 scripts/verify-attestation.py \
  --source-root /path/to/clean/exact-revision-checkout \
  path/to/attestation.json
```

The verifier requires a passing domain-appropriate test estate, source revision,
UTC completion time, exact domain identity, and byte count plus SHA-256 for every
artifact. Standalone verification derives both the clean Git revision and model
identity from `--source-root`; omitting the option selects the verifier's own
checkout. It rejects an attested revision that differs from that selected
worktree. It independently hashes the selected checkout's canonical
`tests/operating_model.json` and rejects a bundle whose gated operating-model
product differs, even when the bundle's receipt and gate are internally
self-consistent. Aggregate admission passes that independently derived digest
into every record verification before admitting its domains; qualification and
release admission also require `--source-root` and refuse a selected model that
differs from that exact Git worktree. Native-build records bind the full
governed CTest registration, the
exact nine-case non-render authority estate, every compiled test executable, all
nine products, the alignment receipt, and the copied candidate. Runtime
records must additionally identify the physical device, driver, Vulkan API,
memory budget, and fp64 capability, and must hash the rendered PNG, execution
transcript, device inventory, configure-time alignment receipt, qualification
build-gate receipt, copied qualification executable, gate-generated JUnit/log,
and non-skipping independently rerun JUnit report plus CTest's machine-readable
registration inventory. Development and release artifacts are rejected as
evidence producers: the receipt and gate must both name `qualification`, the
source must be clean, and qualification must have enforced the same complete
build/product topology as release without claiming that pending external domains
were already satisfied. The local
operating-model gate independently parses the source estate and rejects fewer
than 700 enabled GoogleTests. This governed floor is not a historical fixed
estate count. Build-domain evidence must register the full governed estate and
execute the fixed non-render authority selection; runtime-domain JUnit case
names must equal every enabled registered test and meet that same floor. Both
contain the compiled-receipt authority witness;
the receipt must name the same clean revision and exact model-derived domains.
The gate-generated and rerun JUnit case-name sets and summaries must agree; the
gate must bind the submitted alignment receipt, operating-model digest, all
seven tested executables, all nine candidate products, and the actual copied
candidate bytes admitted as `qualification-sirius.bin`.
The report, inventory, revision, selected-device readiness, and required profile
are cross-checked rather than trusted from result booleans. Artifact paths must be
unique and remain inside the record bundle. Its Mandatory self-test proves that
software devices, missing hardware identity or upstream evidence, false test
state, wrong 1080p or IMAX dimensions, ambiguous or unbound revisions, aliased
artifacts, tampered hashes, and substituted models or revisions are rejected.
Repository source governance separately rejects a detached source-root CLI.

## Zero-render preflight

Keep hardware, native-runtime, and viewer qualification output on the same
filesystem as the checkout. These runbooks hardlink the read-only starfield
into each fresh evidence bundle before running Mandatory.

Before any expensive test estate, renderer, or native viewer is started,
`scripts/attestation_preflight.py` can prove that the exact qualification
candidate, compiled alignment receipt, governed resources, executing host,
selected physical Vulkan device, driver route, free output space, and required
operator tools agree. The script is non-promoting by construction: it executes
only `info system` and `info readiness`, emits `planned_domains` rather than
`domains`, carries no admissible artifact set, states `promotable=false` and
`external_execution_completed=false`, and refuses to write inside the clean
source worktree. A successful preflight is necessary preparation, never runtime
or image evidence.

For the Radeon, IMAX and viewer route, compile the candidate without invoking
the Mandatory target and keep the report outside the source:

```powershell
cmake --preset windows-msvc -DSIRIUS_ALIGNMENT_MODE=qualification `
  -DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON
cmake --build --preset windows-msvc --parallel 4 --target SiriusAlignmentGate sirius
python scripts/attestation_preflight.py --profile windows-radeon-viewer `
  --candidate bin/windows-msvc/src/sirius/app/Release/sirius.exe `
  --expected-revision (git rev-parse HEAD) --output $env:TEMP/sirius-preflight.json
```

The profile requires native Windows, one integrated or discrete Radeon 780M
without Dozen, at least the governed 2048 MiB render budget, a compiled viewer
and an unlocked interactive desktop. `windows-native-vulkan` accepts any one
physical device and also rejects Dozen. Omitting `--output` prints the report.

## Physical Radeon and IMAX

`scripts/validate-physical.py` produces the Radeon, IMAX and viewer evidence.
It starts from a verified `validate-native-runtime.py` record of the same clean
revision, which supplies the complete zero-skip test estate, build gate,
candidate, runtime identity, device inventory and transcript. The producer
verifies that record again, requires the built candidate, its resources and the
live Radeon 780M device and driver to equal it, and hardlinks its artifacts into
a new bundle, so keep both on one volume.

```powershell
python scripts/validate-physical.py prepare --record <native>/attestation.json `
  --output renders/physical/<name>
python scripts/validate-physical.py render --output renders/physical/<name>
python scripts/validate-physical.py viewer --output renders/physical/<name>
python scripts/validate-physical.py seal   --output renders/physical/<name>
python scripts/validate-physical.py status --output renders/physical/<name>
```

Nothing renders until `render` or `viewer` is given. `render` runs each precision
rung at 512x512 (fp64 may decline only if the device lacks `shaderFloat64`),
then the governed scene at 1920x1080 and 5616x4096 under a 2048 MiB budget. Both
governed frames disable disk emission so their structure must come from the
ray-bundle-filtered, display-calibrated 100,000-star point catalogue, combined
with a nonzero timelike camera velocity and the finite-aperture thin lens. Film
jitter and pupil position come from separate deterministic camera-sample
dimensions. The verifier requires those P3/P5 semantics, fully decodes the PNGs,
and requires one hashed typed-session scene event per resolution, the actual
host catalogue event, and a typed completion record of retained work on the
selected device with measured submission counts and times.

Each child runs at idle priority inside a Job Object, which gives its wall time
and peak committed memory; both enter the record. A stage is kept only after it
succeeds and is reused only for the same revision, candidate, device and command
with unaltered files. Resumption is per stage: an interrupted frame starts again
from its first ray. The source tree must stay clean throughout.

`seal` claims `windows-native-vulkan`, plus Radeon and IMAX if every render stage
completed, plus the viewer if its stage completed, then verifies the document
against the clean checkout. Submit the sealed record **instead of** the native
record it extends: admission requires each domain exactly once. The verifier
currently demands the `linux-ci` preset for Radeon, IMAX or viewer records that
do not also claim `windows-native-vulkan`, so seal all stages into one bundle.

### Cost

Times are estimates extrapolated from 8 to 66 rays per second measured for the
retained Vulkan path on the 780M on 25 December 2026, without ray bundles; no
producer stage has yet been run. Memory figures are admission requirements from
source, not measurements. The record holds the measured values afterwards.

| Stage | Rays | Time (estimate) | Memory | Disk (estimate) |
|---|---|---|---|---|
| native runtime record (prerequisite) | 0.26 million probe | 1 to 9 hours probe, plus build and full test estate (not timed) | 12 GiB free; 36 GiB job cap | 1 GiB build, under 0.2 GiB bundle |
| `prepare`, `seal`, `status` | none | under 5 minutes | under 1 GiB | hardlinks |
| `render`: each of three rungs | 1.05 million | 4 to 36 hours | 12 GiB free | under 2 MiB |
| `render`: 1920x1080 | 8.3 million | 1.5 to 12 days | 12 GiB free | under 10 MiB |
| `render`: 5616x4096 | 92 million | 16 to 133 days | 12 GiB free | under 100 MiB |
| `viewer` | small previews | 1 to 20 minutes | 12 GiB free | under 5 MiB |

At these rates the IMAX frame is not practical. It needs a much faster retained
path (or a faster device); the producer does not reduce the workload. Each stage
also refuses to start with less than 2 GiB free on the output volume.

## Windows

Release qualification covers Windows only. On explicit workflow dispatches and
protected-branch pushes, native CI can emit a downloadable
`windows-native-build` record after a clean strict qualification compilation and
the exact non-render build-authority estate succeed. The producer derives the
recorded commit from the tested Git checkout, requires that checkout to remain
clean after the tests, and cross-checks it against the workflow revision;
caller-provided text cannot name a different source. The record also carries the
configure-time alignment receipt, non-promoting native-build gate, gate
JUnit/log, all seven compiled executables, all nine products, copied candidate,
and current CTest registration. The verifier requires at least 700 governed
registered tests and the exact nine zero-skip authority cases; it rejects any
claim that this proves runtime or the unexecuted estate. It does not close native
Vulkan.

Pull requests and explicit integration dispatches use the same non-render Linux
and Windows jobs. Pull requests compile and exercise the authority controls but
cannot publish evidence. An explicit dispatch may additionally issue only the
Windows compilation domain through the separate native-build gate. Neither path
creates a Mandatory promotion receipt; runtime qualification requires an opted-in
CI dispatch, a protected-branch push, or the applicable external runbook. On a
clean candidate ref, `windows_qualification_only` runs the Windows build and
Mandatory job. Use `full_qualification` by itself for the full matrix. The
Windows job publishes its native-build record before setting up SwiftShader.
After preflight, one Mandatory run records the complete CTest estate and its
bound JUnit. The runtime producer streams native build and test progress to the
job console and records JUnit results and the gate log for verification.

`windows-native-vulkan` separately requires a native Windows host, a physical
Vulkan device, readiness, and runtime artifacts; Dozen is expressly rejected. It
must also bind a non-skipping JUnit estate, the selected-device inventory, exact
source revision, readiness marker, and the required native preset in hashed
evidence. A PNG and a success boolean alone are rejected.

Run the shared producer from a clean checkout on the native host:

```powershell
python scripts/validate-native-runtime.py --expected-revision $env:GITHUB_SHA
```

When more than one physical Vulkan device is present, pass `--device-pattern`
with an unambiguous substring. The producer chooses only one physical device,
rejects Dozen, binds that selection through inventory/readiness/tests/a small
native Vulkan probe, rechecks the clean revision, and verifies its own record
before reporting success.

## Native viewer input

Handler semantics for press, repeat, release, mouse drag, scroll, finite input,
and progressive restart are Mandatory-gated without a window. The
`viewer-native-window-input` domain remains separate: a record must show that a
GLFW/OpenGL window was created on the named physical Radeon target, that a
progressive Vulkan frame was published, and that native keyboard, cursor and scroll
callbacks were both observed. The verifier independently binds the selected
device, readiness marker, complete non-skipping JUnit report, inventory,
execution log, and callback/frame transcript by hash. Direct calls to handlers,
a CPU-only frame, software Vulkan, or unsupported booleans do not satisfy this
domain.

The viewer stage needs an unlocked interactive Windows desktop. It starts the
real viewer, finds its window among the processes of its own Job Object, and
requires a usable, uncovered client area and keyboard focus. After the first
Vulkan frame it delivers W press and release, a pointer drag and one wheel notch
through `SendInput`, requires a replacement tile after the scroll, and exits
with Escape. No event is sent unless the viewer owns the foreground, so leave
the keyboard and mouse alone. The viewer writes the transcript only when the
producer sets `SIRIUS_VIEWER_INPUT_TRANSCRIPT`.

## Record disposition

Attestations are evidence for their exact source revision and named domain
only. A workflow definition, historical report, record from another commit,
software Vulkan run, or successful memory-plan unit test cannot be promoted
into a physical/native pass.

The current admitted-domain count is external state and is deliberately not
hardcoded in source documentation. Editing source to record that count creates
a new source revision for which the records do not apply. Operators obtain the
live admitted and pending partition only by running `verify-alignment.py` over
the independently verified, same-revision bundles; its deterministic receipt
is the authority consumed by release configuration and the installed runtime.

An individual passing record also does not make a release aligned. Sirius
admits a set only when all five domains are covered exactly once and every
record passes this verifier for the same clean source revision. The release
configuration command is:

```powershell
cmake --preset windows-msvc -DSIRIUS_ALIGNMENT_MODE=release `
  -DSIRIUS_REQUIRE_VULKAN_RUNTIME=ON -DSIRIUS_ATTESTATION_ROOT=C:/attestation-bundles
```

`scripts/verify-alignment.py` derives those five domains from the exact
attestation-required capability profiles and binds the operating-model SHA-256
into the deterministic admission receipt. The governed model is checked out as
LF-terminated UTF-8 on every host, qualification rejects any platform-local
CRLF model identity, and the receipt is written as explicit UTF-8/LF bytes;
therefore the same revision, model, and admitted record set has one byte-level
authority across Linux and Windows.
Configuration fails on missing, duplicate, dirty, wrong-revision, or
non-qualification evidence;
it also refuses disabled tests, a weakened Mandatory/Werror/contract policy,
non-Release configurations, missing Vulkan/Slang or `spirv-val`, and a product
without the native viewer. The build rechecks it, the executable embeds it,
and the Mandatory target writes a deterministic build-gate receipt only after
live CTest registration exactly equals a zero-failure, zero-error, zero-skip
JUnit estate. It removes both prior canonical and staged receipts before CTest;
the release pre-gate controls require install/readiness to decline, and the new
receipt is staged only after the estate passes. That receipt hashes every test executable and release product;
install and CPack reject a missing or stale receipt and rehash the installed
volume, then execute the relocated binary's non-rendering `info capabilities`
initialisation and require it to report the aligned schema. Runtime readiness plus render/view initialisation compare the installed
alignment receipt with the compiled authority, parse the installed Mandatory
receipt, and rehash the running executable plus every installed product. A
missing receipt, any skipped case, or even a same-size product alteration fails
closed in release mode. Release lookup also ignores `SIRIUS_RESOURCE_DIR`, so an
environment-selected receipt/resource tree cannot replace the packaged volume.
Development mode retains the override and does not require a gate receipt,
records pending domains explicitly, and cannot produce a release package or an
admissible attestation. Qualification mode is the sole evidence-production
authority: it requires a clean source, strict release-equivalent product, and
fresh Mandatory gate while allowing pending domains and disabling packaging.
It exposes `evidence_generation_ready` while top-level `ready` remains false and
returns non-zero until the strict ideal is aligned; evidence generation is
therefore possible without either a circular release build or a development
artifact being promoted as release evidence.

Mandatory and native-build gate receipts use schema version 2. Their separate `test_input_artifacts` map binds the smoke kernel, three precision variants of the parity probe, and generated CUDA/Metal trace sources at canonical build paths. Gate execution and readback hash these inputs as well as test executables and products; external bundles preserve and independently verify the same hashes. Missing, substituted, changed or legacy input evidence cannot qualify. These test inputs are not installed runtime dependencies, and native-build evidence still makes no native runtime claim.
