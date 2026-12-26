# Development workflow

Work in the canonical checkout. Use the existing CMake presets, with generated
build files under `bin/<preset>`. Do not create sibling development workspaces.

## Files and ownership

| Path | Contents | Retention |
|---|---|---|
| `src/sirius/` | Production layers and the independent mathematical oracle | Tracked source |
| `tests/` | Behavioral tests, reference generators/fixtures, operating model, sanitizer suppression | Tracked source |
| `cmake/` | Toolchain, dependencies, policy, alignment, test gates, installation | Tracked build definitions |
| `scripts/` | Source governance, generated-kernel tooling, render examples, qualification producers | Tracked tools |
| `assets/`, `lib/` | Runtime assets and the closed live vendor set | Tracked inputs |
| `bin/<preset>/` | Build cache, compiled products, generated fixtures and build-gate records | Ignored; remove task-owned builds at closeout |
| `out/<task>/` | Disposable diagnostics, logs, inventories and temporary scripts | Ignored; remove after recording useful findings |
| `renders/<run>/` | Requested rendered images | Ignored; retain only useful outputs |
| `attestations/` | Verified bundles needed for current qualification | Ignored; separate from disposable diagnostics |

The repository gate rejects tracked workspace outputs. Keep runtime assets and
vendored libraries with their consumers. Keep the operating model and its
numerical test inputs in `tests/`.

## Provision and observe a release

Provision a clean revision after its qualification bundles are available.

```sh
python3 scripts/provision-release.py --preset linux-ci \
  --attestations /path/to/current/qualification-bundles \
  --output out/provision/current
```

The command configures release mode, runs the complete Mandatory gate, and
installs with CMake. It queries the relocated executable for release readiness
at the same revision and checks that a 128×128 CPU render from the shipped
starfield produces a complete, nonuniform RGB image. It then packages with
CPack and compares the ZIP contents with the verified installation. The output
contains an installable ZIP, the verified installed tree, their file hashes,
and the render check's image digest.

The macOS Vulkan CLI uses the installed SDK loader in `/usr/local/lib` or the
Homebrew loader in `/opt/homebrew/lib`. For an SDK in a private directory,
activate its environment before running the CLI or qualification. The build
and installed CLI use the same loader search paths so installation preserves
the executable bytes verified by the gate.

Add `--json` to stream provisioning events to stdout and child diagnostics
to stderr. The run also writes the same events to `events.jsonl`, with a run
ID, source revision, phase, UTC timestamp, result, exit status and duration.
The journal continues recording through completion if the stdout reader exits.
A phase reports success after its command and output checks finish. The
terminal `provision.finished` failure names the failed phase. Use that terminal
event and the process exit status to determine completion. A failed phase can
report its subprocess exit code. The terminal event reports the provisioning
command's own exit code and retains the final 4096 bytes of streamed child
diagnostics when available, including stderr from the relocated readiness
and render commands. Their stdout is reserved for the JSON result. If the
source checkout cannot be identified, the terminal phase is `prepare-source`
and the revision is `null`. The `publish` phase exposes the verified `release/`
directory after relocated readiness, the installed render, and package
verification pass.
CTest writes a transcript and a JUnit result for the build gate.

On Linux and macOS, Ctrl+C or a service manager's `SIGTERM` stops the active
phase's process group before staging is removed. `provision.finished` records
the interrupted phase and process exit code, 130 for Ctrl+C or 143 for
`SIGTERM`. The event log stays available to the caller.
On Windows, Ctrl+C or Ctrl+Break stops the phase's whole process tree and records
exit code 130 or 149. Terminating the command itself also ends the tree, but
cannot record the interruption or remove staging.

Use `sirius --json info readiness` for machine-readable health checks and
`sirius --json render …` for the render result. A failed render reports its
phase and error in the JSON result and exits nonzero. Failures reported by
the render session also include a `failure` object with `domain`, `operation`,
and `detail` when available. Provisioning carries the reason and any `failure`
object into its failed phase and terminal events. Runtime diagnostics use
standard error. The render session reports its terminal state once. Retained
Vulkan reports changing progress at 30-second intervals and reports once
while its counters stay unchanged. `--verbose` adds session setup details,
state transitions, and per-stage numerical and dispatch counters. The
interactive progress bar is drawn only on a terminal. The native viewer input
transcript records the first provisional tile for each generation and resolution, alongside
completed frames and input callbacks.

Pull requests run the three platform compile and authority checks. An explicit
CI dispatch can produce native build records and can opt into runtime and
sanitizer qualification. Pushes to `main` run the full configured CI jobs.
Release provisioning is an explicit operator command.

## Build only what changed

Configure when changing CMake, dependencies, options, or presets, and when the
alignment check requests a new source-revision receipt. Compile the affected
explicit target, then select tests as described in [the harness guide](../tests/README.md).

```sh
cmake --preset linux-gcc
cmake --build --preset linux-gcc --target sirius_core_tests -j4
```

Targets include `sirius`, `sirius_base_tests`, `sirius_core_tests`,
`sirius_oracle_tests`, `sirius_backend_tests`, `sirius_render_tests`, and
`sirius_app_tests`. Building an explicit target compiles its dependencies and
discovers its GoogleTests, without running the complete gate. A normal build
without `--target` retains the complete Mandatory gate; use that at an
appropriate integration boundary, not after every edit. Explicit targets do
not issue qualification receipts.

`sirius_backend_tests` is available even without Vulkan development files. In
that configuration it links the CPU backend and its mathematical dependencies;
it does not require the renderer, device loader or shader compilation.

The root CMake file sequences the layers. `sirius_build_policy.cmake` checks
configuration and product policy, `sirius_alignment.cmake` owns revision-bound
alignment, `sirius_testing.cmake` owns source/build gates, and
`sirius_install.cmake` owns installation and packaging. Each source layer owns
its translation units; `tests/CMakeLists.txt` owns test registration.

Source governance keeps its existing command entrypoints. The repository
verifier delegates to `scripts/governance/`: `repository.py` owns layer and
translation-unit checks, `build_policy.py` owns CI and immutable input policy,
and `colour_policy.py`, `transport_policy.py`, and `metric_policy.py` own their
physical source contracts. Each policy keeps its negative controls beside its
checks. Qualification producers and receipt verifiers remain separate tools
because issuing evidence and admitting it are distinct operations.

## Memory limits on Windows

Every render, view and test runs inside a Windows Job Object with a committed
memory limit. There are three kinds.

| Program | Admitted when | Job limit | One at a time |
|---|---|---|---|
| `sirius render`, `view` | the estimated need fits in free memory less a 2 GiB reserve | free memory less 2 GiB, at most 36 GiB | yes |
| `sirius_backend_tests`, `sirius_render_tests`, `sirius_app_tests` | 12 GiB of physical memory is free | 36 GiB | yes |
| `sirius_base_tests`, `sirius_core_tests`, `sirius_oracle_tests` | 2.25 GiB is free | 2 GiB or less | no |

"Free" is the lower of free physical memory and free commit. The estimate
(`RequiredRenderBytes` in `base/windows_workload.cpp`) is an approximation from
width, height, samples, threads, output images, sky size, star catalogue and
orbit cache budget, plus a quarter and 512 MiB. It has not been calibrated
against measured peaks. Retained Vulkan is always taken to need at least
10 GiB, so 12 GiB free, because what a driver commits cannot be predicted.

The three CPU-only test programs limit their own process and start no
supervisor, which saves a process launch per test case. Exceeding their limit
fails an allocation inside the test, and no line is added to
`workloads.jsonl`. A new test program is supervised in full until it is added
to the list in `tests/support/windows_main.cpp`; add only programs that link
neither a renderer nor a device backend.

Exit 75 means admission was refused, 137 that the job reached its memory limit
and 130 that the run was interrupted. A refusal states what is needed, what is
free and one thing to try.

To keep the computer responsive while rendering, add `--low-impact` to any
command, or set `SIRIUS_LOW_IMPACT=1`. Sirius then runs at below-normal
priority on half of the logical processors. This does not limit memory or GPU
use, and the render takes longer.

## Render examples deliberately

```sh
python3 scripts/render.py
python3 scripts/render.py --scene kerr --dry-run
python3 scripts/render.py --scene kerr --backend cpu
python3 scripts/render.py --preset windows-msvc --scene wormhole --dry-run
python3 scripts/render.py --scene kerr --scene schwarzschild --format exr \
  --width 512 --height 512 --samples 32
```

On Linux and macOS, Ctrl+C or `SIGTERM` stops the active example render before
its partial image is removed. The command records `interrupted` in `run.json`
and returns 130 for Ctrl+C or 143 for `SIGTERM`.
On Windows, Ctrl+C returns 130 and Ctrl+Break returns 149, with the same cleanup.

Use `python` instead of `python3` where that is the Python 3 executable.
No selection lists scenes and exits. `--all` explicitly selects the whole
catalogue. Defaults are 128×128, one sample per pixel, PNG, and CPU; these are
small operator examples, not scientific convergence or performance evidence.
Larger resolution and sample counts must be requested. Scene arguments still
participate in the application's normal configuration layering; parameters
they do not set retain the selected binary's configuration and environment.

The runner never configures, builds, discovers alternate binaries, or chooses
a different backend after an explicit backend failure. `--preset` selects one
build directory; `--config` selects its multi-configuration build type;
`--binary` selects an explicit executable. `--dry-run` prints argument arrays
without invoking the executable or creating files.

Each execution has a unique run directory. A case succeeds only if the child
exits zero and creates a nonempty image. Failure stops the batch, removes the
failed partial image, and retains completed images and diagnostic logs.
`out/render/<run>/run.json` records commands and completion state, but is not a
qualification manifest. A hard process kill may leave partial files; a run
still marked `running` is incomplete. Review or remove those outputs before
keeping them.

For a reproducible point catalogue, the application's `--config scene.json`
accepts the existing typed renderer controls as one JSON object:

```json
{
  "pointStarfield": true,
  "pointStarfieldConfig": {
    "starCount": 100000,
    "minDistancePc": 1.0,
    "maxDistancePc": 10000.0,
    "brightnessScale": 100.0,
    "seed": 42
  }
}
```

These are the defaults; omitted fields retain them. `starCount` admits 1 through
10,000,000, and `seed` admits any unsigned 32-bit integer. Neither field wraps or
truncates JSON numbers. Distances must be finite, with a minimum of at least
0.1 parsec and a strictly greater maximum. Brightness must be finite and between
0 and 1,000,000. Non-default catalogue controls require `pointStarfield: true`.

`skyFile`, or `--sky <file>`, replaces the bundled Milky Way texture with an
equirectangular PNG, JPEG, HDR or EXR image twice as wide as high. PNG and JPEG
are read as sRGB, HDR and EXR as linear light.
The session logs the actual catalogue count, brightness, seed and distance range.

## Finish a task

Preserve useful source and concise findings in Git. Remove task diagnostics and
temporary build output. Retain current deliverables with paths, sizes and
SHA-256 hashes in a small manifest.
Do not use a blanket ignored-file deletion: it would also remove useful builds,
images, toolchains, and qualification bundles.

Check `git status --short`, `git branch -vv`, and `git worktree list`. Identify
unfinished work on a development branch, and state whether commits are pushed.
Final integration belongs on `main` once the requested source work is complete.
Local source and focused tests do not establish full scientific, native-device,
or release qualification; those receipts follow [ATTESTATION.md](ATTESTATION.md).
