# Sirius Architecture

This document is the design authority for the rebuilt system. It records the layer structure, the single-authority seams, the kernel and backend strategy, the memory and precision design that reaches 2 GB integrated GPUs, the dependency decisions. The specification (`docs/SPECIFICATION.md`) says what must be true; this document says how the system makes it true.

## 1. Layers

The system keeps the July layering, orchestration above primitives, dependencies pointing downward only, and adds one layer the old system lacked: a device abstraction that makes every GPU vendor an adapter rather than an architecture.

```
sirius::app        CLI, external configuration, typed session projection, viewer
sirius::render     session lifecycle, tiles, memory governor, output writers
sirius::backend    device abstraction: CPU tracer, Vulkan compute, future adapters
sirius::kernels    Slang single-source device physics (+ generated tables)
sirius::core       metrics, geodesics, tensors, disk, spectral, camera, constants
sirius::oracle     double-precision Boyer-Lindquist validation stack (test-only)
sirius::base       contracts, error types, threading and SIMD seams
```

`core` and `oracle` compile and test with no GPU, no window, and no Slang toolchain present. `kernels` is source consumed by `backend` at build time; nothing above `backend` knows which device executes a render.

Each compiled implementation has one CMake owner. `sirius_backend_cpu` always
owns the CPU tracer; `sirius_backend` owns only the optional Vulkan device; and
`sirius_render` consumes those targets without compiling their source files.
Application JSON structs stay in `app/config`, retain the public camel-case JSON
wire keys for compatibility, and project once into closed render-domain enums
and snake-case values through `session_config_adapter`. Exceptions do not cross
that boundary: projection returns `std::expected<SessionConfig, Error>`.
Point-catalogue defaults and their represented domain live in the lightweight
`core/point_starfield_config.h`. The app's `pointStarfieldConfig` JSON object
preserves that typed configuration through loading, saving and projection;
catalogue construction and the scene transcript consume the same values.

The interactive viewer follows the same ownership rule. Its public header holds
declarations and state; `viewer/interactive_viewer.cpp` owns the threaded
refinement loop. CLI and test translation units therefore do not compile the
viewer implementation through an oversized header.

Within rendering, `session/render_session.cpp` owns lifecycle, scene setup,
worker scheduling and publication. `session/pixel_shading.cpp` owns the shared
CPU/retained-device pixel radiance, disk transfer and background sampling.
The physical point detector remains a separate adaptive estimator. Its bounded
coordinate index reuses only exactly equal original-camera probes, including
the two signs of zero; close image rays are never quantized into one key.
Index iteration never determines sampling or radiance-reduction order. The
cache-work regression counts comparisons rather than timing a particular host.

When a CPU image has fewer tiles than workers, ordinary tiles can share
their rows across the worker pool. Each worker shades a complete row in the
original sample order using its own tracer. Rows occupy disjoint ranges in
a private tile buffer. Only the last successful row can publish the tile,
advance progress and deliver the original rectangle to a preview callback.
A missing row withholds that entire tile. Staging uses fewer complete tile
buffers than workers, plus one scanline per active worker. Device workers
and the physical point detector retain their existing grouping.

Point-source image discovery is shared across canonical 32×32 screen regions
at each original pupil sample. A common chart encloses the original Gaussian
supports; each admitted image is traced and weighted through each original
kernel, frequency and transmission separately. Root tolerances scale to the
narrowest kernel, and hidden regions retain its spatial sampling depth.
Declined regions split along their widest film axis. Shared attempts have one
total probe budget, after which the original scalar detectors finish unresolved
footprints with their unchanged policies. Any failed leaf withholds the region.
Workers retain only completed region RGB, independent of image size and SPP;
retained-device work items own whole regions to avoid duplicated discovery.
CPU tiles smaller than a region are scheduled together with one worker, keeping
their requested bounds, separate publication and progress counts. Groups are
ordered from the image centre; the ordinary ungrouped path keeps its original
spiral sequence. A worker finishes neighboring tiles from the same completed
region cache, so small tile settings do not retrace that region on other workers.
Tile IDs index the completion ledger directly, avoiding a full tile-list scan
after each publication. No frame-sized detector cache is introduced.
This remains a finite adaptive estimator, not a global image-count certificate.

Independent cell probes can be submitted together, up to 13 original camera
coordinates per call. Exact cache lookup precedes submission, and results enter
the estimator in request order. Image-root iterations retain their sequential
dependencies. `session/ray_work_queue` owns a fixed worker pool and bounded
pending queue; each worker has an exclusive tracer. Sequential roots and
foreground point-scene rays use the same workers, bounding active trace work
by the configured worker count. Detector coordinators wait
for their own batch without holding the queue lock. Failed batches expose no
partial result, and session cancellation reaches both running and queued traces.
Parallel CPU sessions and retained-device sessions share this scheduling seam.
Device capacity accounts for independent probes within a region, while the
existing residency and dispatch governors retain their limits. A one-thread CPU
session keeps scalar execution. Probe and batch counts distinguish physical work
from opportunities to execute it concurrently.

Detector probes and foreground centre rays use `GeodesicTracer::TracePointSource`.
Sky-only point-source scenes need no additional centre geodesic: their radiance
is entirely the sum of traced image contributions. An accepted outward
vacuum-Kerr interval can hand off directly
to the existing radial-infinity solver after leaving all disk/volume radial
support. That solver checks the complete outward radial potential before
continuing direction, angular derivatives and frequency to infinity. A declined
handoff leaves the ordinary accepted trace intact. This removes travel needed
only for a finite diagnostic sphere; `Trace` retains that sphere's contract.
The Gaussian packet, its physical probes, root search and radiance budgets stay
unchanged. Both host and retained-device detector workers use this ownership
boundary; device-specific qualification remains separate from CPU comparisons.

The source repository contains only these durable top-level concerns:

| Path | Ownership |
|---|---|
| `src/sirius/` | First-party C++ and Slang, split by the layers above |
| `tests/` | Unit, oracle, backend, render, application, operational gates, and sanitizer suppression |
| `scripts/` | Source governance, generated-kernel tooling, render examples, and qualification producers |
| `cmake/` | Toolchain, dependencies, build policy, alignment, test gates, and installation |
| `assets/` | Required runtime assets installed with the executable |
| `lib/` | Only the four live header/source vendors enumerated in section 7 |
| `docs/` | Specification, architecture, style, development, qualification, and concise validation findings |

Generated files live in `bin/<preset>/`, disposable diagnostics in `out/`,
rendered images in `renders/`, and qualification bundles in `attestations/`.
[DEVELOPMENT.md](DEVELOPMENT.md) defines their workflow and retention.

`scripts/verify-repository-structure.py` makes this more than a diagram: normal
builds fail if a translation unit gains two owners, a lower layer reaches up, a
retired vendor/configuration path returns, or boundary identifiers regress.

External evidence has the same one-authority shape. Individual bundles are
validated by `verify-attestation.py`; `verify-alignment.py` admits exactly one
witness for each model-derived required domain at one clean revision and emits
the sole alignment receipt, including the exact operating-model digest. An
individual bundle's gated operating-model product must first byte-match that
independently hashed source model; agreement among a substituted bundle's own
receipt, gate, and product is insufficient. Standalone verification and native
evidence issuance derive both that model digest and the expected revision from
one selected clean Git source root; the CLI cannot silently fall back to the
verifier checkout after an operator supplies another exact-revision checkout.
An external witness is admissible
only from a strict, non-packageable qualification
build: its copied candidate executable, qualification gate, gate-generated
JUnit/log, independently rerun JUnit/live inventory, and configure-time
alignment receipt form one cross-checked byte and test-identity chain.
Development artifacts cannot enter that chain, while qualification may retain
pending domains so evidence production does not circularly require the release
it is intended to enable. Before that expensive authority executes,
`attestation_preflight.py` queries only the exact candidate's system and
readiness interfaces, cross-checks its compiled receipt/resources against the
clean worktree and physical host/device route, and emits a deliberately
non-promoting plan outside the source tree. It cannot replace any runtime,
image, or input witness. CMake
rechecks and embeds that receipt, while
`app/alignment_authority` compares the installed copy with the compiled bytes
before operational initialisation and exposes the exact admitted/pending/required
domain partition through readiness. Thus upstream evidence cannot drift from the
downstream runtime claim or collapse into an unactionable count.

External test-estate claims follow the same rule: CTest's JSON registration is
hashed beside JUnit, the enabled-name sets must be identical, and a local
source parser plus the external verifier independently enforce the model's
700-case floor so a trivially self-consistent subset cannot become an authority.
Runtime records additionally bind the clean
configure receipt to the JUnit case that compared it with the compiled binary.

## 2. Single authorities

The July remediation's central lesson was that every duplicated authority eventually drifts. The rebuild carries each existing authority forward and closes the one hole the inventory found.

| Concern | Authority | Change from July |
|---|---|---|
| Metric identity and natural scale | `core/metrics/registry.h`, closed `MetricId` enum | Carried and strengthened. The GPU kernel's former physics catalogue (including dead Gödel, Taub-NUT, and `Custom` branches) is deleted. A compact device-family ABI remains, but `MapMetric` exhaustively translates every registry identity to a represented family or an explicit decline, and parity probes pin those ABI values. Observer and trace-domain scaling share the same `M`, `b0`, or Alcubierre `max/min(R,1/sigma)` authority; the same registry also owns the scale-safe positive-$\Lambda$ Kottler roots, the `0.99*r_c` observer bound, and the cosmological trace clamp. |
| Kerr--Schild field-equation boundary | live `core/metrics/kerr_schild_family.h`; independent `tests/core/metric_curvature_oracle.h` and `kerr_schild_field_equation_test.cpp` | Strengthened. A fourth-order connection-difference Ricci oracle uses a generic inversion of the sampled live covariant metric, while an independently differentiated Kerr--Newman potential supplies $F_{\mu\nu}$ and $T^{\rm EM}_{\mu\nu}$. Vacuum, Einstein--Maxwell, source-free Maxwell, and spherical $\Lambda$ equations are Mandatory across signs, limits, and scales. Structural negative controls reject production-$H$ reuse, specialised-inverse coupling, oracle-only metric substitution, or removal of the Maxwell/cosmological branches. |
| Optional-feature parameter ownership | `core/camera.h`, `core/disk/disk_defaults.h`, `core/feature_defaults.h`, `app/config/config_schema.h`, and `render::SessionConfigIssue` | Lens, disk-emission, bloom, volumetric, temporal, point-catalogue, output, backend-specific CPU scheduling, and film-finish parameters have one explicit owner and neutral inactive state. CLI parameter flags select their owning feature; absent film overrides inherit the selected preset, while JSON and typed-session callers that retain non-default parameters under a different or disabled owner decline before work. Interactive projection preserves controls owned by the selected backend, changes only live viewer state, neutralises CPU-only scheduling controls for Vulkan, and preflights the resulting typed session before initialization. |
| Finite-pupil camera launch | `core/camera_sampling.h`, `core/camera.h`, `backend/cpu/geodesic_tracer.cpp`, `kernels/gr_camera.slang`, and `kernels/trace.slang` | The exact-count camera sampler emits separate film and pupil dimensions; an analytic joint-moment oracle and structural substitutions reject the former two-dimensional diagonal. ThinLens samples carry an explicit camera-rest-frame pupil displacement as well as their focus-directed tangent. CPU and Slang move the actual launch event across the boosted orthonormal up/right axes and rebuild the frame at that event; a bounded local-pupil rule declines geometry too large for the tangent-plane construction. Host focus-plane geometry and a direct non-render Slang probe prevent a direction-only pinhole from returning. |
| Host tolerances and constants | `core/constants.h` | Carried. Device-only fp32/fp64 controller tolerances have different accumulation semantics and therefore live once in `gr_integrator.slang`; production and the live P1 parity probe call the same policy functions, while the probe binds that accepted envelope to CPU/oracle invariants. |
| Host blackbody laws | `core/spectral/blackbody_laws.h`, consuming `core/constants.h` | Strengthened. Host colour integration and binned spectral radiance share a Planck spectral-radiance-per-metre authority with a guarded vector path for visible quadrature. Only the bin facade converts density to per nanometre. Wien peak wavelength and Stefan-Boltzmann hemispheric radiant exitance are unit-explicit fallible quantities. Repository governance rejects a second host Planck implementation, copied Wien constant, detached consumer, or the former exitance-as-radiance name; independent CODATA, quadrature, numerical-maximum, and Slang compute witnesses remain comparators. |
| Celestial tangent orientation | `core/celestial_tangent_basis.h`, mirrored by `gr_deviation.slang` and live parity-gated | The observer Sachs screen, terminal beam ellipse, and anisotropic point-catalogue filter select the same least-aligned coordinate axis, so an ellipse angle never crosses an implicit basis rotation. |
| Kerr circular orbits and frame transfer | `core/kerr_orbits.h`, `core/relativistic_transfer.h` | Strengthened. Metric identity, Page-Thorne disk setup, invariant frequency transfer, and CPU tracer emitter motion share one exact signed-spin ISCO/angular-velocity authority. Thin and volumetric frame frequencies use $E$, $L_z$, and the actual Boyer-Lindquist latitude; the diagnostic branch is a locally non-rotating ZAMO, never the radially moving Kerr-Schild slicing normal. The Boyer-Lindquist oracle and Slang implementation remain independent comparators, with cross-consumer, arbitrary-latitude, structural, and device-parity gates preventing reuse or drift. |
| Capture, topology, and causal-patch surfaces | `IMetric::InsideCaptureSurface`, `IMetric::IsotropicEllisThroatRadius`, analytic Kerr-Schild inverses, registry-owned exact Kottler black-hole/cosmological roots, `core/trace_boundary.h`, `kernels/gr_trace_event.slang`, `kernels/gr_ellis_topology.slang` | Strengthened. Kottler's smaller root owns capture and its larger root owns observer admission and the outer directional boundary. The horizonless Ellis metric exposes its regular isotropic throat without calling it capture. Its live host/device surface admits only the asymptotically normalised zero-tidal member; an independent connection-difference oracle recovers the exact Ricci scalar and radial null-energy-condition violation on both ends. `OneSheetCapture` uses complete accepted-segment root isolation, including hidden and tangent contact, and publishes a distinct dark throat event. `TwoSheet` crosses into $0<\rho<b_0/2$, reaches the inversion-matched second infinity, records the terminal sheet, and transforms its sky direction by the exact inversion Jacobian. Production rendering and the compute parity probe call the same device two-sheet trajectory authority. |
| Alcubierre geometry and stress-energy boundary | `core/metrics/registry.h`, `core/metrics/warp_drive_family.h`, mirrored by `gr_metrics.slang` and fallible `gr_integrator.slang` stages | Strengthened. One complete host domain governs finite velocity/radius/inverse-wall parameters and the jointly resolved $0.1\le\sigma R\le100$ wall; direct CPU setters cannot bypass it, and the Slang mirror rejects the same domain before metric, connection, or any RK stage can turn invalid data into flat motion. The exact unit-determinant $t$--$x$ block owns one analytic inverse on each backend. A shared test-only fourth-order connection-difference framework independently reconstructs the Einstein tensor and pins the negative Eulerian wall density, while repository negative controls reject a future domain bypass, determinant repair, or infallible stage. |
| Test labels | `scripts/generate-ctest-labels.py` | Carried. |
| CIE 1931 observer fit | `core/cie1931_observer.h`, mirrored by `gr_disk.slang` and live parity-gated | Strengthened. One explicitly approximate Wyman-Sloan-Shirley 2-degree observer fit serves both host spectral facades at their actual wavelengths; it is bounded across 380--780 nm against checksum-identified official CIE 018:2019 samples, and out-of-band input fails closed. The device disk path owns one fp32 mirror, direct compute parity pins it, and repository governance rejects the former wavelength-mislabeled table, detached facades, copied Gaussian lobes, or a missing parity route. |
| XYZ-D65 to linear sRGB | `core/xyz_srgb.h`, mirrored by `gr_disk.slang` and live parity-gated | Strengthened. The explicitly normalised host blackbody-colour path consumes one exact rational transform derived from the declared sRGB primaries and D65 white point. The binned physical-radiance facade stops at unnormalised XYZ. The device disk path owns one fp32 mirror, direct compute parity pins it independently, extended-gamut values remain linear instead of being hidden by this stage, and repository governance rejects rounded legacy coefficients, a second exact coefficient copy, or a detached consumer. |
| Binned spectral-to-display boundary | deliberately absent | Strengthened by removal. `SpectralRadiance::ToXyz()` retains physical radiometric scale, so a primary transform, clipping, and transfer curve alone cannot define an sRGB preview. The unused `ToSrgb()` facade and its arbitrary-scale range test are retired; repository governance rejects both that API and direct display encoding inside the physical-radiance facade until exposure or normalisation and display intent are explicitly represented. |
| Spectral-to-ACES boundary | deliberately absent | Strengthened by removal. `SpectralRadiance` carries physical radiance density and its integrated tristimulus values inherit that radiometric scale; an AP0 primary matrix alone cannot establish ACES2065-1 relative exposure. The unused `ToAces()` facade and detached matrix are retired, while repository governance rejects either returning without an explicitly represented exposure/encoding authority. |
| Fitted display tone curve | `core/postprocess.h` | Strengthened. `ACESFit` names the five-coefficient Narkowicz scalar fit exactly and owns its config spelling, parser, enum, coefficients, and dispatch. It makes no Academy ACES Output Transform or colour-management claim; bare `ACES` declines, while repository governance rejects a copied coefficient set, detached parser/session consumers, the former falsely broad internal name, or misleading CLI help. Source-derived samples and the positive analytic derivative pin the represented rational function. |
| Display transfer encode | `core/srgb_transfer.h` for host writers; `RDSD003A.frag` as the sole live-view mirror | Strengthened. One host IEC 61966-2-1 curve and clipped round-to-nearest 8-bit quantiser serve explicitly normalised blackbody previews, explicit byte views, PNG, and PPM. The live viewer consumes the already tone-mapped, graded, bounded display-linear frame and mirrors only that IEC curve in its installed fragment shader; hardware framebuffer sRGB is disabled to prevent a second encode. PNG/PPM still own their file encoding, EXR remains linear, non-finite byte input declines, and repository governance rejects a second production breakpoint, viewer tone map, approximate gamma, detached consumer, or direct encoding of binned physical radiance. Independent numerical, shader-source, and output decode/round-trip tests remain the comparators. |
| Device physics | one Slang kernel set under `src/sirius/kernels/` | New. Replaces the 6,561-line CUDA monolith that inlined its own drifted copies of metric and disk physics. |
| Dispatch work and timing | `render/dispatch_governor.h` (`BandController`) | Bounds submitted work and adjusts subsequent submissions from observed cost. It cannot preempt a running kernel or guarantee its duration; the memory governor owns residency. |

P2996 reflection is not available and is not simulated. The metric registry is
the C++ identity authority; configuration has explicit serializers and strict
shape validation; Slang constants and dispatch parameters have explicit
packing plus CPU/kernel parity witnesses. The compile-time language capability
authority reports this as `explicit-schema`, never as native reflection.

## 3. Kernel strategy

All device physics is written once, in Slang, as modules with interfaces per concern (metric family, integrator, disk emission, beam propagation). Slang was chosen over three alternatives: raw GLSL lacks the module and generics system a physics library needs; SYCL single-source C++ has no Metal path and weak Windows support outside oneAPI; WGSL has no 64-bit floating point at all. Slang compiles the same source to SPIR-V for Vulkan today, and to CUDA, Metal, and HLSL when a native adapter earns its keep by profiling; the compiler is Khronos-hosted, Apache-licensed, and ships prebuilt for all three desktop platforms.

Kerr-family Vulkan renders use retained Hamiltonian Dormand–Prince stages. The
central phase and all four physical film/pupil derivative columns share each
of seven stages. Three binary32 terms retain transport state; the camera uses
two terms. An explicit arithmetic radius accompanies each component. Both
`fp32` options select this path; `fp64` uses the same retained representation
with exact two-word integer products and independently rounded binary32 high
and residual parts. This avoids assuming 53-bit accuracy from Vulkan's Float64
and rounding-control flags. The existing FP64 capability refusal remains;
legacy metrics still use binary64 arithmetic on this rung.
Devices must expose the required subnormal and rounding controls. Arithmetic
radii bound arithmetic operations, not global ODE truncation error. Embedded
and independent-refinement comparisons of the complete expansion centers own
local step admission. After admission, those unchanged limbs define the next
local numerical initial value with a fresh arithmetic enclosure. Candidate
records retain their radii; private substages propagate them without a reset.
The enclosures are not substituted for the local truncation estimator.

The device computes camera frames, physical-to-Hamiltonian initialization,
private RK candidates, null projection and dense admission samples. A candidate
must satisfy its embedded estimate, physical-column budgets, an independent
half-step midpoint and a refined endpoint. Projection first bounds the
unprojected null defect and differentiates the represented root. The host
tracer owns accepted-segment event localization, source sampling and the
physical detector. Its worker-local retained phase survives accepted intervals
and explicit rollback. Accepted full endpoints are used directly instead of
reconstructing displacement columns from rounded increments. The host's affine
time ledger does not invalidate the autonomous phase cache.
Failed candidates and failed detector packets cannot publish partial radiance.

For a disk-free Minkowski texture render without bundles, the fixed orientation
seeds and observer boost give one orthonormal frame across the entire pupil.
CPU obtains the frame through its metric-aware camera launch. Vulkan dispatches
the retained ray camera once per pose and returns its frame to the shared
host source evaluator. Software Vulkan prepares only this stage. Each sample
still projects its own film and lens coordinates. The evaluator normalizes the
local direction, contracts it with the frame and samples the sky using the
resulting constant Cartesian direction. No adaptive intervals are required.
A failed launch prevents publication. Point catalogues and bundles continue
through the coupled path, where exact Minkowski formulas avoid evaluating
curved-metric expressions without changing the tableau, dense polynomial or
admission budgets.

For stationary non-flat Kerr-Schild texture sequences the optional orbit
cache uses the axial isometry. The local camera basis, velocity and pupil
rotate with the observer. Null geodesics and their disk events therefore
rotate by the same angle. A stationary axisymmetric disk has invariant
temperature and frequency transfer at the rotated event. The distant
texture is fixed in world coordinates. Each axial escape stores the tracer's
Eulerian direction. Each pose transforms this direction before texture
sampling and before spatial or temporal averaging.

A Kerr-Schild time slice has the spatial metric I + H l lᵀ, where l has unit
Euclidean length. The sky axes are its inverse square root,
e_i = δ_i − (1 − 1/√(1 + H)) l_i l. They are orthonormal, favour no coordinate
axis and rotate with every isometry of the metric. Under a rotation about Z
the stored components therefore rotate as an ordinary vector. This avoids
reevaluating the metric or tracing a ray on a cache hit. The projection test
compares against rotating the full terminal event and tangent and rebuilding
the observer frame. Axial records keep two scalar fields from the earlier
ordered axes. They now hold 0 and 1, and any other pair is declined.

With zero spin and no disk, arbitrary rotations preserve the scene
geometry. Trace from inclination π/2 and azimuth zero. At escape the
spatial metric is I + h n nᵀ with h = 2M/r − Q²/r² + Λr²/3 and radial unit
vector n. Charged and cosmological CPU scenes use the constructed metric's
scalar factor at the terminal event, including its physical charge Q.
The map key and header retain the requested Q/M or Λ as appropriate.
The local sky components of a spatial chart vector v are S v, where
S = I + (√(1 + h) − 1) n nᵀ. Solve for v once. Rotate n and v about Y
by the inclination offset and then about Z by the azimuth, rebuild S
from the rotated n and project the rotated v. Texture lookup normalizes
the result. The shutter can reuse these events across both angles.
A disk or nonzero spin restricts reuse to axial rotations.

Camera roll rotates the continuous film direction and four derivatives
in the local (down, right) plane. Apply the same rotation to the (right,
up) pupil pair and its derivatives before rebuilding the angular Jacobian.
The velocity components remain in the original observer basis. CPU and
retained Vulkan consume the resulting camera ray. For point catalogues, scalar and
batched detector probes use the same roll as the centre ray. Each rolled
ray carries the original float pupil offsets so fixed-pupil bounds can
subtract them before rotating the transverse film vector. This avoids
rounding from an inverse rotation and keeps capture tests and Kerr
candidate bounds consistent with the sampled launch.

For spherical maps the reference camera sits on the positive X axis.
With a centred pupil and zero transverse velocity, rotate both escape
vectors about X by the roll before applying inclination and azimuth.
For Ellis, rotate the stored direction including any reflection. A
transverse boost or thin lens keeps the roll in the traced camera.
Axial maps also keep it there. Nonzero traced rolls add a `roll-deg`
header field. Zero-roll references retain the original bytes. The
scene and shutter metadata use `camera_roll_degrees` with zero as
the default.

Sky orientation acts on the texture in fixed Cartesian axes as
Rz(yaw) Ry(pitch) Rx(roll). Every backend applies the inverse to the
terminal direction on the host, in `render/session/sky_texel.h`.
The direct Vulkan shader for Ellis and Alcubierre rotates the film and
pupil in the observer rest frame at launch. Its 87-float parameter buffer
keeps continuation action and epoch at 68 and 69. Slot 70 selects active
transforms and 71–72 carry the film rotation. Slots 35–37 and 73–86 are
unused: the shader returns each terminal event, and the host maps, filters
and colours the texture sky as the CPU session does. Point stars are still
shaded by that shader.

The sphere is seen from inside. Longitude φ grows to the left, so
u = 1 − φ/2π and v = θ/π, and the image centre lies towards −X. Bright
catalogue objects in the bundled Milky Way fix this sense. PNG and JPEG bytes
are decoded from sRGB to linear light before any filtering. HDR and EXR
values are already linear.

Each sample covers a cell of 1/N pixel. `SkyStencil` measures how far the sky
direction moves across that cell, from neighbouring samples when a pixel has
four or more at one pupil point, and from four extra rays otherwise. The
singular values of that map are the footprint's widths. `SkyImage` averages up
to 17 round lookups along the major width, from an area-weighted pyramid level
that matches the minor width. Longitude wraps, rows past a pole continue half a
turn away and rows near a pole average a wider span. Detail that the cell can
resolve is left alone. Beside a critical curve the map is not linear across
a cell, so the footprint there is an estimate.

The camera-to-source frequency ratio g comes from the ray's own momentum. The
source rests at infinity. With a cosmological constant or a warp bubble it is
the Eulerian observer at the escape surface, by convention. Three channels hold
no spectrum, so the shift is an approximation: each colour is read as a
blackbody at T and shown at gT, which includes the g³ change in radiance. It is
exact for a 6504 K sky and leaves g = 1 untouched. Aberration is already in
the ray direction. `dopplerBeaming` controls the disk only.

A ray whose trace fails is left out of its pixel's mean and counted. More than
one in 10,000 stops the render, so frames with fewer samples tolerate none. A
pixel with no valid ray is magenta. The `failed_rays_left_out` event reports both
counts. Direct Vulkan rays and physical point-star detectors still stop at the
first failure.

The endpoint sheet selects the orientation at each shutter phase.
The same sheet selects a linear gain applied to the filtered texture
sample before spatial and temporal integration. Changing gain alone
invalidates the stationary-sky shortcut on that sheet. Sky controls leave
geodesics, disk events and map identity unchanged.
EXR sequence metadata records active angles in degrees at the frame
centre and shutter poses. Omitted angles default to zero. The `sky_gain` and
`opposite_sky_gain` fields default to one when absent.

For uncharged Kerr CPU TrueColor texture shots without beams or
polarisation, `KerrFiniteImage` follows the central null ray in Mino time χ.
Both the shared central frame and every displaced pupil launch use the
dimensional spin a = M times the configured spin ratio when converting
the camera origin into Cartesian Kerr-Schild coordinates.

Scale lengths by M and the launch tangent by its positive Killing frequency,
so signed energy E = −1. With u = 1/r, w = −du/dχ, angular momentum L and
Carter combination K, define D = 1 − 2u + a²u² and P = −1 − a(a+L)u².
Advance the second-order radial equation from w² = P² − K u² D.
The oblate angular unit vector n evolves in a frame rotating about Z at
rate a(1 + F), where F = (P + w)/D. For B = K − 2aL − a² its acceleration
in that frame is −(B + 2a²n_z²)n + a²n_z e_z. This keeps polar motion
regular without dividing by sin θ. The ingoing clock for disk events
advances at −1/u² − a²n_z² + 2F/u. This clock does not enter the
spatial equations or the local frequency. For stationary thin-disk shading
the CPU skips its integration and step bound, marking disk hits as
`StationaryDisk` on the reference slice t=0. Moving spots and reusable
thermal events retain the ingoing emission time. Stationary disk maps
have a separate solver identifier because the accepted step sizes can differ.

For a timed ray the clock has poles at u=0 even when the spatial
trajectory is smooth. The radial quartic gives (w/u)′ = 1/u² − K u − c₄ u².
Choose d = −1 for an initially inward step and +1 otherwise. Rationalise
Q = (d w − 1)/u as u(c₂ + 2 K u + c₄ u²)/(1 + d w), so its denominator
at the expansion point is at least one. Then
F/u = Q − (1 − d)(log u)′ + (2 − a²u)F − a(a + L)u.
Integrate the smooth remainder by Taylor series and restore the change in
−w/u − 2(1 − d)log u at each endpoint or fractional crossing. Rechoose d
on the next step, keeping the full physical time continuous through turns.
Timed CPU Kerr maps use a distinct solver version for these steps.

Degree-18 local Taylor expansions supply dense positions and derivatives.
Each convolution has a compile-time extent and sums products in ascending
coefficient order. The angular force and ingoing clock share the coefficients
of n_z². The CPU sky and thin-disk solver caps the trial angular advance
at 0.6 radians under the bound on the vertical oscillation rate. Successive
equatorial crossings require at least π radians under that same bound.
A separate inward cap limits the change near the horizon.

Check the sum of the absolute terms of degrees 17 and 18 in each series.
The combined spatial and twist limit is 2×10⁻¹⁴. The clock limit is
10⁻¹² × (1 + |t₁|), where t₁ is the first-order clock coefficient.
For a rejected trial let R be the larger ratio of tail to limit. Reducing
the step by a factor f scales each coefficient of degree i by fⁱ. The
spatial tail ratio falls to at most f¹⁷ times its old value. The clock
limit can decrease by a factor f, so f¹⁶ bounds the change in both ratios.
For 1 ≤ R < 2¹⁶, choose the next strictly larger power of two 2ᵉ and
try f = 2^(−e/16). Recheck the tails, horizon and conserved quantities
before accepting the endpoint. Larger overruns and further retries use
binary halving. Nonfinite expansions require fresh evaluation. Volume
quadrature keeps its original 0.45 angular cap and binary retries because
it uses the accepted intervals as integration cells.

Search for the first opaque hit and localise escape on the finite
Cartesian sphere. Both searches retain the
midpoint of a sign bracket on the same 2⁻⁵² grid as 52 bisections. Up to
eight secant estimates use the last two evaluations. Each probe stays at
least one grid interval inside the bracket. A flat secant, an estimate
outside the bracket or an exhausted probe budget switches to integer-grid
bisection until one interval remains. An inward vacuum capture
requires a positive radial polynomial through the outer horizon, checked
at the endpoints and all interior extrema. With a disk this decision also
requires the ray to be inside the inner edge. Restore the rotation and
affine frequency before sampling the shared Eulerian sky or disk transfer.

For a volumetric disk, the CPU integrates through the midplane. Bounds
on the dense inverse-radius and polar polynomials exclude empty intervals.
Ambiguous boundaries are subdivided before midpoint quadrature. The
affine Jacobian converts each Mino interval to path length and the local
emitter frequency converts that length to the fluid frame. The shared grey
transfer law accumulates optical depth and emission in observer order.
Capture can end the march only inside the disk cavity. A failed march
discards partial transfer before Cartesian retry.

The image path returns no beam, affine length or horizon state. An
unsupported launch, unresolved step, coplanar disk ray, ambiguous edge or
exhausted step budget restarts the original Cartesian trace. Full trajectory
requests and the independent separated reference keep their own integrators.

For Schwarzschild CPU true-colour texture shots without beams or volume,
`SchwarzschildFiniteSky` uses the actual pupil launch in the public ingoing
Kerr-Schild chart. With b = L/(ME) and q = bM/r the squared azimuthal
derivative of q is 1 − q² + 2q³/b. Outside r = 3M, inward rays below
critical impact √27 are captured. Above it the smaller positive root
is the periapsis in q. Integrate each leg to that root with Carlson’s
symmetric integral, subtracting the launch leg for outward motion.
Reconstruct the escape position and the ingoing Eulerian sky direction
at the finite outer sphere for direct sampling and orbit replay.
A launch at or inside 3M, an impact within 10⁻⁷ r/M of √27, outward
subcritical motion or an unsupported state uses Cartesian tracing.
The vacuum solution supplies the total sweep for escapes and the capture
decision for rays that would otherwise reach the horizon.

For a thin disk, `SchwarzschildFirstDisk` checks equatorial nodes in
increasing orbital angle, spaced π apart. The first node inside the opaque
annulus wins. After an inward subcritical ray passes the inner edge no
later crossing can hit the disk. With u = M/r and primes denoting orbital
angle derivatives, advance u″ = 3u² − u by local Taylor series through
radial turns. Check the last two terms and radial first integral at each
step. Coplanar motion, uncertain edges and numerical declines return the
entire launch to Cartesian tracing.

For w = −b u′, integrate the regular remainder of Schwarzschild time,

    d(t_S/M + w/u + 2 atanh(w))/dφ = −b u − 6/(b(1−2u)).

Restore the endpoint terms and the ingoing chart shift 2M log(r/M − 2)
at both ends. The resulting event carries the actual ingoing time,
position and tangent. Apply the existing temperature and frequency
transfer at unit camera frequency. The `schwarzschild-disk-v1` tag keeps
older CPU disk maps separate from the new event calculation. Full
trajectories, polarisation, beams and point detectors retain their existing
transport paths.

In the isotropic Ellis chart the spatial metric is conformally Cartesian.
Both sky directions rotate with the camera. At the opposite end the tracer
has already applied the inversion's radial reflection, v − 2(n·v)n.
Rotating n and v together rotates the reflected vector by the same amount.
CPU replay therefore rotates the final unit direction once and samples
the corresponding sky texture. A one-sheet throat hit stays dark.

Disk-free CPU true-colour rays without beams need only a sheet and sky
direction. For these rays, `EllisFiniteSky` uses the launch event and tangent
to integrate the azimuth in the ray plane. With impact parameter h and
inverse areal radius u the integrand is h / √((1 − b₀²u²)(1 − h²u²)).
Carlson’s symmetric first integral gives the primitive at both finite
endpoints. Inward rays join two legs at areal radius max(h, b₀). The final
direction includes the outward angle asin(h / R_exit) in the exit chart.
Thin-lens samples use the displaced pupil event and its local frame.

Inward rays within 10⁻⁷ times the launch areal radius of critical impact,
or launches outside the solver domain, fall back to Cartesian tracing.
The Cartesian CPU Ellis path uses absolute and relative RK45 tolerances of 1e−11.
The Cartesian error controller can choose different intervals at different
orientations. Near the critical impact parameter, angular deflection
amplifies those differences into visible texture shifts at looser tolerances.
The direct Vulkan wormhole shader returns shaded pixels and cannot
populate these records.

A shared sequence texture can hold one idle direct Vulkan device with its
kernel and seven storage buffers between frames and shutter samples.
Each caller takes exclusive ownership before submitting work. Overlapping
calls create separate devices. Reuse requires a unique device and driver
identity, matching device inventory, index, precision, exact kernel bytes
and identical buffer sizes. Each pose checks the current allocation
limit, uploads fresh pose parameters and starts new continuations. CPU,
retained and direct sessions share the immutable RGBA decode at one
resolved path and a single indexed point catalogue keyed by the complete
request. Readers retain their snapshot across catalogue replacement.
Direct Vulkan uploads these read-only source buffers on device creation
or source change, including seed changes at identical byte counts.
Little-endian hosts upload RGBA directly from the decoder. The first sample
overwrites radiance. Only successful renders return the owner to the
sequence, which releases it when the last texture reference goes away.

For prescribed disk emission or orbiting spots, a disk slot retains the
nearest opaque intersection's ingoing time, Cartesian azimuth, radius,
baseline temperature and frequency transfer. Timed and stationary disk maps
use distinct keys. A pure camera orbit adds its azimuth to the stored
event angle. At absolute frame f and shutter offset u the source frame
defaults to f + u. A diskFrame curve instead maps the fractional shot-local
playback frame to an absolute source frame. Emission time in units of M
is the source frame times the programmed interval plus the signed terminal
coordinate time divided by M. This preserves differences in optical path
and pupil launch time. The angular frequency is 1 / (R^1.5 + spin), with
R in units of M. Rigid rotation uses the spot centre radius. Keplerian
rotation uses the opaque event radius, so the initial profile is advected
by the local circular flow. Both use the signed-spin circular orbit
authority. Each profile defines its initial angle at its own emission epoch.

Each disk event samples the strength envelope at its absolute emission
time. The epoch offsets only the orbital phase. At an exact key the new
strength applies, including after a hold. The Gaussian temperature excess
uses the shortest wrapped angular separation and the radial offset.
Strength scales that excess before adding the steady temperature. The shader
applies the temperature change before the visible-band integral at the
shifted temperature. Each subframe contributes linear radiance to the exposure.
Observer time participates in pose equality during shutter integration,
and drops out of the geometry key. Both render backends use this host
shader on the event returned by the selected transport.

All profiles share one observer clock. For individual temperature ratios
fᵢ at the same event, the combined temperature ratio is
(1 + Σ(fᵢ⁴ − 1))^(1/4). This counts the steady flux once. The sum is
scaled by the largest fourth power encountered so far to avoid overflowing
intermediate powers. A single active spot retains its exact factor.
Profiles share the same frequency transfer and one spectral evaluation.
The event map identifies an evolving disk independently of profile count.
Multi-profile scene evidence records `additive_excess_flux_v1` and the
ordered profiles. Single-profile evidence retains its original shape.

The radial temperature profile uses the same absolute emission clock and
the same linear, smooth and hold rules. Evaluate the two bounding ring
curves at the event time, then interpolate the temperature ratio in r/M.
Clamp each coordinate to its nearest endpoint outside the keyed range.
Multiply the combined spot and steady temperature by this ratio before
computing the spectrum. Zero leaves an opaque dark hit.
A timed map stores the unmodulated crossing, so changing ring curves,
radii or spot count reuses its geometry. CPU and Vulkan apply the same
host function. Scene evidence records `retarded_radial_temperature_ratio_v1`,
the ordered ring keys and the arrival time for each shutter pose.

TrueColor disk radiance is the CIE-weighted Planck integral at gT, divided by
the brightest channel at the disk's own temperature scale (at least 1,000 K).
A blackbody at T seen with frequency ratio g is a blackbody at gT, so no
separate power of g or T applies. The Slang kernel evaluates the same 32
midpoints and one reference per ray. Grey opacity does not depend on emission.
Scene evidence records `visible_band_v1` and the reference temperature. The
Bolometric mode scales the blackbody hue by g⁴T⁴ and records `bolometric_v1`.

The visible-band blackbody integral shares immutable wavelength factors
and CIE matching values across temperatures. The same 32 midpoints use
the scalar Planck evaluator with one temperature logarithm per integral
on the portable path. Linux x86-64 GCC and Clang builds select packed
evaluation at runtime for 140 through 10⁹ K in round-to-nearest mode.
AVX2 with FMA evaluates four wavelengths per vector. CPUs that also
support AVX-512F evaluate eight with the same coefficients and guard.
Each wavelength stores C₂/λ and C₁Δλ/λ⁵. A single reciprocal temperature
serves all 32 exponents. Both widths reduce their exponents
by the nearest multiple of ln 2 and evaluate expm1 through degree 12 in
binary64. Both ends of a relative ±2⁻⁴¹ guard interval must round to
identical binary32 bits for every quadrature weight. An ambiguous weight
sends the entire band to the scalar law. Below 140 K, even the largest
visible numerator divided by the smallest exponential denominator gives
a weight below half the smallest positive binary32 subnormal. The same
Linux builds return zero weights there in round-to-nearest mode.
The float XYZ sum follows wavelength order on both paths.

When an orbit map holds evolving disk events and a band has multiple
poses, each active tile keeps one entry per spatial sample of the current
pixel. Up to eight entries fit inline. Higher spatial counts use a temporary
array bounded by the 4096 sample limit, independent of tile dimensions and
shutter duration. Identical crossing radii reuse the bounding ring curves
and radial fraction. Keplerian spots reuse the local angular velocity only
for the same dimensionless radius and spin. The phase and envelope still
use each pose's signed emission time, including across holds and reversals.
These entries cache disk RGB only
when the binary32 emitted temperature, frequency shift and kelvin scale
match bit for bit. Other colour parameters are fixed for the tile. Every
shutter sample still participates in the ordered linear sum.

Readout duration and band count are resolved at the playback frame centre
before time remapping. A zero readout collapses the scan to one global
exposure. Held sample and band counts are checked together at every change
point, so a long take needs no frame expansion during parsing.

Rolling shutter poses are stored in top-to-bottom band order. Row `y`
belongs to band `b = floor(y * bands / height)`. The centre offset in
playback frames is `((b + 0.5) / bands - 0.5) * readoutFrames`. Each phase
adds its exposure offset before camera retiming and disk clock evaluation.
Coalescing and linear weight normalisation restart at each band boundary.
The shared orbit path selects a pose span by row. Uncached exposures
schedule tiles and allocate linear image storage in band coordinates.
The exposure coordinator drives each private sample synchronously. CPU
samples reuse a team of tile workers for the exposure. All workers must
finish a pose before its tracers or tile storage can be released. Cancellation
reaches the published sample even before its first state transition.
CPU and retained Vulkan workers translate back to full-frame rows before
anchoring detector blocks. Direct Vulkan dispatch uses the absolute row
origin and translates readback into the band's local buffer. Projection,
spatial samples and detector neighbours always use the complete image
geometry. Only the assembled frame enters postprocessing. The log prefixes
partial records with their inclusive exposure rows, keeping them separate
from full-frame qualification records.

Each shutter state includes disk temperature scale and the atmospheric
height ratio, flaring exponent and reference optical depth. EXR sequence
metadata records these inputs for the centre and each phase. A temperature
track on a Kerr or Schwarzschild thin disk selects the same event storage
used for orbiting spots. Its reference key fixes the kelvin scale at the
default because the crossing holds dimensionless temperature and redshift.
A volume integrates the spectrum and extinction along the ray, so the key
retains all four parameters. Different transfer states use independent
linear exposures with the same shutter weights. The CLI uses the same
reference rule for budgeting, shared file identities and range selection.

When shutter samples share the centre's normalized camera key, one
session owns the map for the whole exposure. On a cold map each worker
traces the first pose at the reference meridian and resolves subsequent
poses directly from its own completed pixel. CPU and Vulkan retain the
same spatial sample order and round each spatial mean to binary32 before
the weighted binary64 temporal sum. A custom profile supplies strictly
ordered phases inside the shutter and positive relative weights. The
default uses interval midpoints with unit weights. Both paths sum the
weights of consecutive identical poses and divide the resulting linear
exposure by the total weight across all pose groups. Cache hits count
distinct pose runs served without a trace. Progress and preview callbacks operate on finished exposure tiles.
Other shutters use separate linear renders and reuse one double-precision
RGB accumulator sized to the tallest band. Each normalised band enters a
private RGBA32F image. Only a completed finite image transfers into the
display buffer, so cancellation cannot expose the partially integrated shot.

Each process keeps maps keyed by the reference camera, scene, sample
count, dimensions and backend. The reference drops arrival time and
azimuth and fixes inclination at π/2 for spherical maps only.
The device key also binds the
selected inventory, precision and spherical continuation policy. A fresh
range uses the same zero-azimuth trace as a full run. An exclusive session
owns the cache while its workers fill disjoint sample slots. The planner
and renderer use the same least-recently-used order. Before allocating
an exact-size sample array they evict enough entries to meet the combined
record budget and a 32-map limit on metadata and lookup work. Plans only
keep identities and byte counts. With no budget specified, a plan assumes
one resident map. A hit promotes the existing array without copying it.
Cancellation or failure removes a pending build before releasing the lease.
Saving requires a successful selection, so it cannot accidentally export
an older survivor of a failed build. Import replaces the cache with one
locked map. Verification alone leaves the resident set unchanged.

A stationary CPU volume adds 16 resident bytes per spatial sample for
optical depth and foreground radiance. Both remain in the tracer's binary32
precision. Version 1 files retain a second 40-byte record plane, widening
depth to binary64 on export. Import checks that the depth round-trips
exactly. The loader and writer convert one bounded batch at a time.
Keeping the foreground separate lets the sky rotate or change gain behind
the absorbing material. Height, flare power, midplane optical depth
and integration sample count enter the map identity. Turbulence breaks
axial symmetry and disables map reuse.

The optional native `--map-runs` JSON plan describes consecutive frames
with one common map as [length, SHA-256 of the native header, file bytes].
A frame spanning several reference cameras uses an empty identifier and
zero bytes. The digest includes the selected device when applicable.
Repeated views retain the same identity after eviction. The launcher
selects a bounded set across the entire job before assigning chunks.
The manifest binds the selection and disk budget. A per-map byte lock
serializes producers. With multiple workers the first producer exports
one frame, publishes the file by hard link, then releases the lock before
other frames are rendered. Each consumer uses the native import checks.
Frame receipts remain independent of derived cache availability.

Adaptive sequence jobs use the native map identity to choose a rendering
path for each frame before splitting the job. Frames spanning distinct
geometries run without a map. Single-geometry frames that fit the budget
use private memory or a selected shared file. Oversized CPU and retained
Vulkan exposures can use the same reference meridian and weighted shutter
reduction with a worker-local array of one pixel's events. Clear each slot before
projection so inactive lens samples and empty volume paths cannot inherit
a previous pixel's radiance. Resolve every phase of the active row band
before reusing these slots. This path neither acquires a resident map
lease nor evicts an entry. Its map identifier is empty.

A mixed exposure can also share events between adjacent poses within
a row band. After coalescing identical poses, split on changes to the
reference camera and at every band boundary. A run containing multiple
distinct poses uses the first pose as its reference input. Its child
session projects full-frame coordinates but addresses a band-local slice
of the owner's binary64 RGB accumulator. Workers add each weighted
binary32 spatial mean directly to disjoint triples. The owner joins each
child before starting the next run and divides once at the end of the
band. This preserves shutter order and avoids rounding a run's mean.
Singletons follow the independent trace path. Failure or cancellation
discards the unpublished accumulator.

Retained Vulkan still prepares kernels and traces on the selected device.
Its host workers keep the event and disk shading arrays across work tiles,
including single-pixel tiles. Completion evidence records `streamed_orbit`
and the host event bytes per worker separately from device allocations.
Only a resident map hit can skip device transport. Ellis maps and
volume replay remain CPU-only.

The adaptive memory budget participates in the job hash. Changing worker
speeds or trace cost changes only scheduling.
The launcher intersects compressed pose, row, spatial, trace and geometry
runs without expanding the timeline. If a fresh sample costs N replay units,
a direct frame pays the row sample count plus (N − 1) per traced sample.
For direct frames `trace_pose_runs` counts the maximum number of geometry
runs across bands, including each independent trace. A cold map adds
(N − 1) units per spatial sample to the ordinary replay cost. Revisited
shared keys incur this charge only on first use. The estimator assumes a
continuous pass and makes no prediction about the order of lock acquisition.

Map persistence uses the same normalized key as in-memory reuse.
The v1 header encodes the requested key with exact hexadecimal floating
point values. Each 40-byte little-endian record starts with a binary64
scale. A positive value is the frequency ratio of a sky event. Three binary64
components of a unit direction and a packed 64-bit footprint follow, whose top
bit marks the opposite sheet and is valid only for traversing maps. Minus two
marks a failed ray. Every map carries `sky-footprint-v1`, so maps made with
earlier sky records are rebuilt. The tag `spherical-v2` is used
for CPU Schwarzschild sky maps. The `kerr-image-v2` tag binds CPU
Kerr maps, including zero spin. Other spherical Kerr-Schild maps use
`spherical-v1`. Stationary disk and volume
maps hold finished radiance. TrueColor ones carry `visible-band-v1`, and
Bolometric ones keep the untagged header of earlier maps. The separate
`ellis-v2` tag binds the throat radius and topology. Zero carries
three binary32 radiance channels. Minus one carries
two binary64 event coordinates and three binary32 disk quantities.
Unused bytes are zero. A SHA-256 digest covers header and records.
Loading, verification and saving stage at most 1,024 wire records
(40 KiB) at a time. The final batch contributes exactly its occupied
bytes. Every sample undergoes the same semantic checks during planning
and loading. On x86-64 GCC and Clang builds, runtime CPU feature checks
select SHA instructions for complete input blocks on supported machines.
Partial blocks and padding use the portable implementation.
The reader derives the record count from the validated scene and only
publishes the key after checking the entire stream. Increment the format
version whenever the wire layout, key interpretation, sampling, transport
or cached shading changes. The format does not certify equivalent floating
point behavior across toolchains or processors.

Vulkan maps have a distinct header. The device fingerprint covers the
inventory including device and driver UUIDs and the logical device's
enabled arithmetic features. Selection index, precision and certified
escape policy are also part of the key. Import checks this identity
against an opened device. The rendering worker repeats the key comparison
under its exclusive lease, so a later change cannot trigger a silent
rebuild. On hits, device admission and memory checks still run. The
worker skips pipeline preparation and resolves host samples in 32-pixel
square tiles with clipped edges. The completion signal wakes the owner
between cancellation polls.

Each coupled CPU RK45 attempt owns a private workspace. The full step
and the first half start with the same position, tangent and four variation
columns, so they share the initial geometry and variation derivative. The
second half starts at the first half's stage-seven position. It reuses only
that geometry and recomputes the derivative from the projected state.
The Hermite check uses the full step's original initial geometry and final
connection, then evaluates its own interpolated position independently.
Rejected attempts discard the workspace.

For an accepted step with analytic Hessians, the three seven-stage trials
consume 21 central and 21 variation stages. They evaluate 19 stage geometries,
three lower-order endpoint geometries, one Hermite event geometry and 20
Hessians. The metric evaluation counter records these 43 calls. Metrics
requiring a finite-difference Hessian count the actual stencil samples.
Independent public segment queries obtain their own geometry.

The CPU Kerr-Schild evaluator forms one retained sample for the metric,
inverse and first derivatives. The Hamiltonian path consumes it directly.
Public binary64 queries publish only the fields requested after validating
the whole sample. The scalar factor and null covector share the same
Cartesian ratio `z/r`. The temporal covector component is constant, so
its products reuse the other operand. Each spatial triangle keeps its
own multiplication order to preserve the low limbs. The outgoing chart
reflects the retained limbs by sign changes.

The CPU Ellis evaluator computes the spatial conformal factor and its
gradient once per retained event. It lifts the public binary64 coefficients
into both metric tensors and the derivative tensor and explicitly declares
the ultrastatic diagonal structure. Only this declaration permits the
central Hamiltonian stages to use four diagonal index products and the
three spatial diagonal contributions to the momentum derivative. Both
contractions preserve the dense order of the surviving terms. The full
tensors remain available for projection, event and variation calculations.

The CPU reference uses twofold working Hamiltonian arithmetic. A leading
product in the guarded normal range proves both leading limbs finite and
nonzero. Its residual comes from an explicit fused multiply-add. Extreme
products retain all four separate limb products. On Linux x86-64, GCC
dispatches the first-order metric arithmetic and RK45 contractions to FMA
implementations on capable processors. Ordinary expression contraction
remains disabled. On processors with AVX2 and FMA, four lanes compute
independent connection components, momentum derivatives and Jacobian
coefficients. The Jacobian and the derivative of the null projection act
on the four film and pupil variations in parallel. During Dormand-Prince
stage assembly, each lane instead holds one coordinate of the central
ray or a single variation. The central increments subtract the first
stage before weighting each later stage, preserving constant-field row
sums. Both layouts keep the scalar summation order and both limbs.
Stage scaling preserves the scalar sign of zero tails for factors of
one and minus one and canonicalizes zero tails for doubling and halving.
The Hessian coefficients are halved before contraction, the connection
after summation, and each momentum term before addition. Exact zero
factors can share a group with normal products. Underflow from nonzero
factors and other products outside the guarded range send the group
through scalar arithmetic. Other builds and processors use scalar
contractions throughout.

Both renderer paths share the 20,000-attempt render ceiling and the same host trace-domain,
event and source owners. Uncharged, zero-cosmological-constant Kerr-family point
scenes use the actual smooth camera and fixed pupil through adaptive detector
subdivision and image-root refinement, retaining each image's frequency and
transmission. Independent multiprecision stage and refinement fixtures judge
the numerical transport; shared source code is not an independent physics
oracle. The separate Boyer–Lindquist oracle retains its fixed-step symplectic
validation role. Legacy device metric shaders and direct legacy parity probes
continue to use Cartesian RK4 step doubling.

CPU and retained-device black-hole rays use an outgoing Kerr-Schild chart so past-directed capture
crosses the past horizon on an accepted finite segment. The direct Vulkan trace uses the
same chart for its supported Kerr and Schwarzschild scenes, represented through
a time and azimuth reflection so it can reuse the analytic metric and RK4 evaluator. The public metric's
ingoing chart remains the observer and exterior-output convention. The exact
exterior coordinate Jacobian transforms the original camera tetrad, tangent,
and screen before transport; the analytic metric and its derivatives transform
by tensor pullback. Catalogue screens and azimuth-dependent matter samples map
back to the original convention. Horizon endpoints explicitly identify their
outgoing chart: their ingoing time and azimuth need not be finite, so a failed
step is never replaced by an extrapolation or radial snap. All coupled consumers
use the accepted step's actual affine interval, with double accumulation and
publication. Direct metric and integrator probes still exercise the native ingoing
chart. The direct render probes keep the declared capture factor of 1.0. Their
continuation stores the reflected outgoing state through advance and maps
exterior sky and matter observations to the public convention. The outgoing chart follows the backward-ray analysis in
[Bozzola, Chan and Paschalidis (2023)](https://doi.org/10.1103/PhysRevD.108.084004).

The legacy host/device trace-parameter ABI has 68 occupied slots, numbered 0
through 67. Packing, bounds, and portability builds pin that literal boundary;
unused padding is not presented as a capability.

Precision inside kernels follows the ladder in section 6. Full-ray Mandatory
diagnostics independently measure energy, axial angular momentum, Carter Q,
and the null residual on CPU RK45 and direct Vulkan Cartesian-RK4 probes.
Production Kerr-family rendering uses the retained coupled path above. Constraint
drift participates in live step acceptance on both paths; accepted-state null
projection follows the bounded unprojected defect and preserves the selected
light-cone branch. These projected adaptive live methods do not claim the
fixed-step oracle's symplectic property.

## 4. Backends and platforms

`sirius::backend` exposes one interface: enumerate devices, report capabilities (memory budget, fp64 support, queue families), compile or load kernels, dispatch tiles, read back results. Selection order is explicit and user-overridable, never silent.

| Backend | Reaches | Status in this engagement |
|---|---|---|
| CPU tracer | every machine, no GPU or loader required | Ported live; the reference implementation |
| Vulkan compute | AMD, Intel, NVIDIA on Windows and Linux; Apple via MoltenVK; WSL2 via Dozen or Lavapipe; CPU-only machines via Lavapipe/SwiftShader | Required and non-skipping on Lavapipe in the current Linux operational profile. A 2026-07-28 Dozen/780M run is historical evidence; the current review does not present it as a fresh physical-driver attestation. |
| Slang→CUDA native | NVIDIA, if profiling shows Vulkan leaves performance unclaimed | Emission is a standing build gate: trace.slang → trace.cu every build, entry point pinned by the KernelPortability suite; adapter deferred |
| Slang→Metal native | Apple silicon | Emission is a standing build gate: trace.slang → trace.metal every build, entry point pinned by the KernelPortability suite; adapter deferred |

WSL2 is a named platform tier, not an afterthought: no native GPU kernel driver exists there, so the backend probes in order Dozen (Vulkan over the D3D12 paravirtual device), then Lavapipe, then declines to the CPU tracer with a clear message. The OptiX and CUDA host code, the PTX loader, and the vendored OptiX headers are retired with the kernel monolith; the Radeon 780M-class target is served by the Vulkan backend through the standard AMD drivers on Windows and RADV on Linux.

On WSL, Dozen's dynamically loaded `libd3d12.so` wrapper and
`libd3d12core.so` register a pthread TLS destructor. Sirius retains both
mappings for process lifetime after and only after the Vulkan driver identifies
itself as `VK_DRIVER_ID_MESA_DOZEN`; without the lease, destroying the instance
on a render worker can unmap the destructor before the worker exits. The backend
worker-thread dispatch gate exercises this ordering, while other Vulkan drivers
never enter the WSL-specific path.

## 5. Render orchestration

The session owns lifecycle, progress and image publication. CPU work follows
operator tiles with the detector-region ownership described above. Vulkan
selects retained coupled transport for Minkowski, Schwarzschild and Kerr; its
shared host tracer owns event localization and source evaluation while bounded
device stages advance the physical camera and transport state. Other represented
metrics use the legacy trace shader with separately governed residency tiles
and submission bands. The external Vulkan session constructs no duplicate CPU
scene before selecting its route.

After the temporal resolve, the display path applies exposure, then HDR bloom,
then tone mapping. The optional film finish runs halation, colour grade,
vignette, bloom and grain in that order; grain is last so that no filter blurs it.
The blurs use the separable Gaussian in `core/gaussian_halo.h`. HDR and film
bloom conserve energy: the intensity, clamped to one, is the fraction of
highlight light scattered, so none is added. The HDR threshold applies to exposed
luminance. With radius r in pixels and resolution scale s, HDR bloom and halation
use per-axis variance r(r + 1)s^2/3 and film bloom r(r + 1)s^2, capped at
256*257. The two film radii are pixels at 1080 lines. Halation is art: it adds
red light.
The sampled kernel is normalized after truncation at five standard deviations
rounded up to whole pixels. Reflection at pixel edges preserves constant fields
and total highlight energy up to floating-point rounding. The filter leaves alpha
alone. EXR output bypasses the display pipeline.

Film grain is art. A SplitMix64 hash of frame, pixel and channel feeds a
Box-Muller transform with sigma = intensity*sqrt(max(L, 0)), so it does not
depend on the worker count and black stays exactly black. The film finish keeps
black black unless a lift is asked for: the `LiftedShadows` preset raises it
deliberately.

The session shares its host worker limit with the display pipeline. Small
images stay on the caller. When the image permits, each additional worker
can take a share of at least 131072 pixels. Pointwise passes own contiguous
row ranges.

For kernel reach k and a team of n workers, the Gaussian filter processes
bands of b rows (one in serial, otherwise 4n). A shared ring holds
min(height, 2k + b) horizontal RGB rows. Each worker also has one padded
scratch row. All workers finish extracting and filtering new source rows
before writing to the current band. They finish the vertical pass before
reusing any ring slots. This keeps the order of the taps independent of
worker count. At 3840 pixels wide with the session radius of 12, k is 37.
The filter uses about 3.4 MiB of scratch in serial and 6.6 MiB with 15
workers. If thread creation fails, the threads already started and the
caller divide the work using the original allocation.

PNG output uses the same host worker limit. Each worker converts linear
RGB through the common sRGB quantizer and rounds alpha independently
in linear space. The PNG Sub predictor resets on each scanline. Whole
scanlines form strips of at most 256 KiB on supported session dimensions.
Strip boundaries depend only on image dimensions and channel count.

Each strip uses a fresh raw miniz DEFLATE stream. All but the last end in
a byte-aligned sync flush. The writer combines strip Adler-32 values in
scanline order and emits a single zlib stream in one IDAT chunk, keeping
the sequence assembler compatible. It retains the compressed strips
and one scanline-strip buffer per worker. The destination opens after
every strip succeeds, and the writer checks the final close. A failed
write can leave a partial file.

An edit overlap advances two clip iterators together. Each stops before
its outgoing overlap, so the assembler retains at most two active source
streams regardless of transition length. A transition of N frames samples
the incoming weight at i / (N + 1) for i from 1 through N. Smooth easing
uses t²(3 − 2t). A wipe evaluates coverage at pixel centres with the
feather extending behind the leading edge. The edge travels one image
extent plus the feather width.

The compositor inflates Sirius None or Sub scanlines in strips of up to
65,536 pixels, reconstructing each Sub row independently. It inverts the
sRGB transfer on RGB, multiplies by linear alpha and blends both terms.
After division by the combined alpha, inverse sRGB half-code thresholds
select the nearest display code. Fully transparent mixtures store zero
colour. Untouched pixels on either side of a wipe retain the source bytes.
This operation belongs to the display edit and leaves the ray sampling,
shutter integral and HDR output of each exposure unchanged.

Screen axes use the same least-aligned celestial tangent basis on host and
device. Thin and volumetric disk contributions accumulate along accepted
observer-to-scene segments before terminal horizon classification; captured
endpoints do not construct an invalid terminal Eulerian frame. Coupled transport
advances four canonical variation columns through the central Hamiltonian
Dormand–Prince stages and checks projected endpoints, midpoint refinement and
localized events before consumers commit an interval. Moving-event derivatives
use the physical geodesic vector field, avoiding second differentiation of a
cubic locator. Capture publishes the screen at the localized affine parameter.
Legacy direct shader probes still exercise reconstructed Jacobi RK4 stages;
that probe path is distinct from the production retained Kerr-family transport.
The independent double-precision beam oracle remains off the render path and
is checked against radial and circular Schwarzschild null congruences.

`render_evidence.cpp` owns the versioned wire records. Each external session
emits one scene request. The retained worker emits a separately scoped source
scene containing its actual catalogue count; it does not impersonate another
external session. Successful Vulkan completion records the selected device,
source owner, work-tile coverage, actual allocation, ray capacity and measured
stage counts/times. Human progress labels host work tiles and submitted rays
separately from device residency. The operational attestation check consumes
records emitted by the compiled serializers and rejects missing or mismatched
source ownership, empty device work, invalid budgets and inconsistent completion.

The CPU polarisation path carries two observer-screen vectors through the same
accepted central-ray segments, reconditions them within the local observer
screen only to remove integrator drift, and projects the circular-emitter disk
screen into that transported basis. Emission uses the flux-normalised
Chandrasekhar-Sobolev semi-infinite pure electron-scattering atmosphere; it
does not claim absorption, finite optical depth, returning radiation, or
magnetic/Faraday effects.
The live Kerr-Schild implementation conserves the Walker-Penrose constant and
agrees across charts with the independent Boyer-Lindquist oracle. That oracle
owns one finite off-axis chart domain end to end: null and screen initial-data
construction return absence for impossible or ambiguous requests, every
polarised RK stage is checked without angular clamping, and integration retains
the last represented state while distinguishing capture, escape, chart exit,
constraint failure, and exhaustion. The canonical oracle likewise validates
its chart before admitting a radial capture event, is history-free under an
explicit renormalization cadence, and reports midpoint nonconvergence or an
impossible null projection instead of accepting an unchanged non-null state. Stokes
crossings are accumulated before the bounded film-inspired display finish. Vulkan,
volumetric transfer, and temporal disk blur do not cross this capability
boundary.

The host and Slang disk integrals each evaluate the 16 Gauss–Legendre
nodes in radius. In M = 1 units set x = √r and D = x³ − 3x + 2a. Substitution
of the circular orbit laws gives (E − ΩL) dL/dr = (x⁴ − 6x² + 8ax − 3a²)
divided by 2rD. The factor −Ω′/(E − ΩL)² reduces to 3/(2rD). Both
implementations expand about x = a = 1 to reduce cancellation near
extremal prograde orbits. The independent oracle retains finite differences
of the original angular momentum and a composite midpoint integral.

The relativistic thin-disk default and physical parity authority remains the
zero-torque Page-Thorne profile integrated from the declared stable-orbit
inner edge, which must be at or outside the ISCO. CPU and Slang evaluate every
represented nonzero spin rather than substituting the Schwarzschild ISCO over
a low-spin interval. The CPU tracer constructs and invalidates its cached disk
profile from that declared edge, and both thin and volumetric Slang consumers
pass the same edge into their independent quadrature rather than recomputing an
ISCO at the shading boundary. A non-render live CPU trace witness covers a
larger truncated edge after `SetConfig`; source governance rejects either host
cache retention or a host/device ISCO substitution. `ShakuraSunyaev` is an
explicit, narrower substitution:
CPU and Slang evaluate the Newtonian zero-torque shape
$F(r)\propto r^{-3}[1-\sqrt{r_\mathrm{in}/r}]$ and define the operator
temperature at $1.5r_\mathrm{in}$. The shared normalisation and CPU/Slang
parity prevent the former bare power law from reappearing; this mode does not
represent relativistic flux or alpha-disk density, opacity, or vertical
structure.

## 6. Memory governor and precision ladder

Retained Kerr-family stages have fixed buffers for at most 64 active ray rows,
reduced further when the actual device budget requires it. Their embedded
programs and scratch buffers are included in the allocation plan; creation
checks the exact bytes against actual device allocations. Host source textures
and catalogues stay with the shared host source owner. Host work follows
detector-region ownership for point scenes and individual pixels otherwise.
The external image is published once only after every
sample completes. Cancellation and numerical failure leave its previous image
intact. Submission feedback reduces later batch sizes and recovers throughput
when timings fall below the soft target, preserving any safety reduction.
It does not change retained states, absolute camera coordinates or sample order.
A zero soft target disables
adaptation; the shared safety duration still limits later work and a single-ray
overshoot declines. Statistics separate all six stage submissions, preparation,
actual allocated bytes, overshoots and subdivisions. Each active ray owns a workgroup. The generated arithmetic DAG groups up to 64
independent expressions behind each barrier, retaining every expression's original
operands and arithmetic order. Its allocator verifies that simultaneous results
cannot overwrite their inputs or each other. Shared registers and status fit
Vulkan's [16 KiB required minimum](https://docs.vulkan.org/refpages/latest/refpages/source/Required_Limits.html).
RK state components also run independently within the group. Only requested rows
are dispatched; fixed buffer strides and immutable programs retain their capacity
layout. Projection evaluates only the metric/tangent prefix before selecting a
null root; its second pass evaluates all physical columns. These controls bound work;
they cannot preempt a submitted interval or establish native-driver qualification.
Before retained render workers start, software devices explicitly initialise
the six stages used by the renderer with one workgroup and a zero-row header.
Each entry point returns before program evaluation or output writes; the
capacity header is restored and the first physical submission still uploads its
complete input and immutable program. Preparation has a separate per-stage
transfer/dispatch ledger, remains inside render wall time, and never trains
physical feedback. Physical and unknown devices receive no preparation.
Constructing retained compute does not submit work. Every actual ray submission
retains the 1000 ms refusal. Timestamps around the commands supply the time
judged, so a thread that the host suspends for longer than the limit does not
end a render; such waits are counted and logged as host stalls. Driver work
deferred to submission is then a stall too. A queue without a usable timestamp
counter, or a reading of zero or beyond the host interval, is judged by host
submit/wait time, which includes that driver work. The legacy metric shaders
apply the same rule at the limit and keep sizing bands by host time. Device
errors and device times over the limit always end the render.

The governor exists because the 780M-class target has a 2 GB budget that a naive full-frame HDR pipeline exhausts (a 5616 by 4096 IMAX frame at RGBA32F is 368 MB per buffer before ray state, which at 96 bytes per ray for position, momentum, deviation vectors, and accumulators is another 2.2 GB full-frame). The design bounds device residency by construction rather than by hope.

- At Vulkan startup the backend reports the largest heap compatible with host-visible, host-coherent storage buffers. The governor uses that size, or the explicit `SIRIUS_MEMORY_BUDGET_MB` override, as its planning budget; it does not query current free memory through `VK_EXT_memory_budget`. It derives a tile whose conservative working-set estimate and fixed asset overhead fit the configured residency fraction, subject to submission-policy and image bounds. Allocation can still decline under external memory pressure. CPU tile/thread controls do not govern this path. Full-frame buffers live host-side only.
- Legacy metric shaders have three explicitly selected precision rungs, recorded in render metadata: plain fp32 by default, fp32 with Kahan compensation on Cartesian position and velocity state accumulation when requested, and fp64 when requested on a device with `shaderFloat64`. An unsupported requested rung declines. Full-ray diagnostics derive Hamiltonian/null residual, E, L_z, and Carter-Q drift from those states. Separate storage-buffer probe artefacts compile the same trajectory and controller authorities for all three rungs, prove the fp64 module actually declares SPIR-V `Float64`, and require physical capture or escape plus the stated invariant envelope without shading an image. Image comparisons remain render-behaviour evidence, not the precision authority: capture boundaries are discontinuous and each precision policy owns a distinct adaptive schedule.
- Progressive refinement increases samples per pixel across complete-image passes. Rendering runs separately from host input handling; frame publication waits for a complete pass, whose latency depends on the scene and device.
- Legacy metric shaders use the dispatch governor (`render/dispatch_governor.h`) to separate submission size from residency. The fp32 ray-bundle and point-catalogue paths use bands no larger than 64×4 (256 active pixels): physical Radeon/Dozen probes preserved exact output at that size, while a 512-pixel sample exceeded 1800 ms and stopped the probe. fp64 and the compensated-fp32 ray-bundle/catalogue paths retain the conservative 64×1 cap pending wider physical evidence; ordinary fp32 and compensated fp32 use a separate 512×16, 8192-active-pixel cap while retaining independently sized residency tiles. Unbounded ordinary-profile growth reached a 512×128 submission lasting 1948.7 ms on the physical route. Full 512×512 four-sample Kerr disk probes with the bounded profile peaked below 379 ms on both ordinary rungs, and fp32 retained identical PNG bytes. These scene-specific observations do not guarantee timing at larger resolutions or in other physical regimes. These hard caps remain active when `SIRIUS_DISPATCH_TARGET_MS=0` disables adaptation. When adaptation is enabled, every controller starts with one row; observations below the soft target double actual work, and observations above it halve work, subject to the independent shape and area caps. The fp32 ray-bundle/catalogue profile defaults to 750 ms: a complete physical 128×128 render preserved exact output with 288 submissions, a 777.5 ms maximum and no fallback. Other profiles retain the original 250 ms default; an explicit environment override takes precedence for every profile. Discrete growth avoids becoming trapped at one row when fixed submission cost prevents a useful fractional increase. Measurements cover Vulkan submit/wait wall time, excluding explicit pipeline setup but including any driver work deferred until submission. Software devices first initialise the actual trace kernel and bindings with one workgroup and zero active dimensions: every lane returns before camera, trajectory or radiance work. This isolates deferred compilation observed on cold llvmpipe from actual ray-band feedback. Initialization has separate count, wall-time and submit/wait fields, and remains included in complete render wall time; it never trains the governor. Physical and unknown devices receive no initialization dispatch. All actual ray submissions retain the same limits, including on software devices; compilation deferred beyond initialization can still cause a refusal. An observation above 1000 ms halves the actual submitted area into a safety ceiling that cannot grow again during that controller's lifetime; zero duration forces a one-pixel ceiling because it provides no usable timing. The controller covers one column of a residency tile and retains one-row logical bands after fallback. The unfinished band's private rectangle is split along rows and then columns until each child fits the current ceiling; every child restarts all film/pupil samples at index zero before its packed output is copied using that child's width. A later overshoot lowers the ceiling again, including for pending siblings. A single-pixel observation above 1000 ms declines further rendering, and invalid timing remains fatal. Halving reduces work, but can encounter additional over-limit submissions before reaching one pixel; it does not prove that the next submission will meet a duration bound. Ordinary soft-target feedback continues to adapt row count within the measured profile caps, preserving useful full-width work when fixed submission cost exceeds the soft target. Absolute coordinates, complete pixel coverage and per-pixel camera-sample order remain unchanged. Logs expose governed-ray count, total/max submission time, active-pixel maximum, target overshoots and fallbacks, separately from initialization. This bounds work and reacts to observed cost; it cannot preempt a trajectory or guarantee an unmeasured scene/device's watchdog safety. Final physical qualification must establish route timing and stability.

## 7. Dependencies

The vendored source set is deliberately small and closed: GLFW and glad serve
the optional OpenGL viewer, while stb and tinyexr/miniz serve image IO. FTXUI,
nlohmann_json, and GoogleTest are fetched at configure time with immutable
commit pins. Slang is a build-time compiler found at `/opt/slang` or
`SLANG_ROOT`; Vulkan's
loader and headers are system dependencies. GLM and Dear ImGui were removed
after a source/build audit proved they had no consumer; the viewer uses its own
small camera state and direct OpenGL blit. CUDA, OptiX, PTX host machinery, and
glad's former compute duties remain retired. GLFW's disabled upstream examples,
self-tests, and demo-only dependency copies are also omitted; its runtime,
platform, Wayland, and MinGW compatibility sources remain intact. No scene graph, ECS, renderer
framework, or unused prebuilt library is carried in the repository.

## 8. Validation architecture

Application and rendering tests run beside the strict candidate and inspect the same staged resources and receipt lifecycle, never an environment-selected substitute. Their execution boundary is structural: `sirius_app_tests` owns only parsing, validation, configuration/session projection, and input-state checks; every case that can enter a render session, dispatch CPU/Vulkan work, write a rendered output, or publish a completed frame is compiled only into `sirius_render_tests` and labelled `Rendering`. Shared source governance rejects the six governed rendering identities outside `tests/render`, any app-side viewer/session start, and every new unclassified `RenderCommand` or `ViewCommand` execution. This makes an unfiltered application-suite invocation non-rendering while preserving the complete rendering-inclusive Mandatory estate for external qualification and release.

Pull-request and explicitly dispatched integration are a deliberately non-render compile boundary. Linux and Windows each configure the strict qualification topology, compile the product and all six test executables, and run only nine named governance/authority controls. Pull requests cannot upload evidence. An explicit dispatch may issue only the Windows compilation domain through a separate non-promoting gate that binds the complete registration, compiled artifact topology and six generated test inputs while declaring runtime false. No integration path creates a Mandatory receipt; the complete runtime estate remains mandatory for physical/runtime domains and final release.

Six gate families. Unit and property gates cover textbook values, exact identities, registry round-trips, live-path conservation, and determinism. Oracle gates compare the live path with the independent double-precision Boyer-Lindquist stack. Backend gates compare CPU and Vulkan statistics and enforce the Vulkan capability boundary. Operational gates install to a staged volume, relocate it, initialise from a hostile working directory, render, remove a mandatory resource to prove fail-closed behaviour, require a real software-Vulkan dispatch, and repeat the P1 near-extremal classifier as burn-in. Attestation-admission gates keep physical and native evidence revision- and qualification-candidate-bound and make complete admission a configure/build/compile/runtime invariant for releases. Qualification and release build gates remove their prior runtime receipt, then emit a deterministic zero-skip JUnit schema-v2 receipt bound to live CTest registration, every test executable, every strict product, and six generated test inputs (smoke, three parity probes, CUDA and Metal emissions). The gate snapshots and rechecks those inputs at their canonical build paths before and after CTest, rejecting missing files, changed bytes or substituted selectors. Native-build and runtime evidence copy and verify the same input hashes. These build-only inputs remain separate from the installed product set; installed initialization checks their receipt identities and rehashes the deployed products; pre-gate strict-mode install/readiness are negative controls, and install rejects an absent, stale, or product-mismatched final receipt. CTest stdout and stderr are written directly to the gate log while tests run, preserving flushed child output if the gate is interrupted. The log records an actual return code only after CTest exits; partial logs cannot produce a passing receipt. Only after CTest succeeds is the new receipt staged beside the build-tree executable. Qualification cannot package or report top-level readiness, but it locks resource discovery to its executable volume and is the sole mode accepted by external-evidence admission. Release separately regenerates its own gate for the final product; release install/package creation, readiness, and render/view initialisation parse the installed receipt and independently rehash the running executable plus the complete installed product set. Qualification and release resource discovery ignore the development `SIRIUS_RESOURCE_DIR` override, preventing an environment-selected tree from substituting for that volume. Development initialisation remains receipt-optional and override-capable for local diagnosis, but its artifacts cannot be promoted to evidence. The sanitizer profile runs the Mandatory estate under ASan, UBSan, and LSan with one named software-Vulkan process-lifetime suppression. Historical image tapes remain useful forensic material, but no current executable byte-identity gate consumes them; files alone do not establish current-revision image identity.

The trace continuation record retains four seeded canonical transverse columns in fixed order: direction A/B followed by position A/B, with their covariant derivatives. The current beam consumer selects the same pair as its point-source or parallel-beam policy, while both pairs survive each accepted-segment update and dispatch boundary. The host checks all columns for finiteness and rejects any change to them during an unaccepted attempt. Record strides are272 bytes for either fp32 mode and480 bytes for fp64; residency allocation uses the shared host layout. This legacy record remains the ABI for direct probes and non-Kerr device metrics. Production Kerr-family rendering uses the retained stage and shared detector path described in section 3, including joint four-column admission and normalized low-part storage.

The CPU render session now launches the smooth film projection with four physical
columns: film x/y in pixels and Cartesian pupil right/up in geometric lengths.
`core/camera_launch.h` owns the nominal event/tangent and their derivatives. It
displaces the event in the boosted central pupil frame, rebuilds the observer
frame from the metric there, and differentiates that rebuild before forming
coordinate K and covariant V. Outgoing-chart changes transform both X and V as
vectors. The joint controller scales each column's error floor with its units;
legacy angular beam consumers receive the inverse film-to-angle transformation
only after transport. Pinhole pupil columns are exactly zero. This CPU integration
does not establish completion of the separate GPU and detector migrations above.
