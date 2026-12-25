# Sirius Rebuild Specification

This document is the mandate and target-state specification for the ground-up rebuild of Sirius. It follows the engagement structure of the Repository Remediation and Refactoring Specification (mandate, locked decisions, guardrails, baseline identity, phased execution behind verification gates) and it defines, in measurable terms, what parity with the Double Negative Gravitational Renderer means and what exceeding it requires. Everything downstream, the style guide, the architecture design, the build system, and the test estate, derives its authority from this document.

## 1. Mandate

### 1.1 Intent

Rebuild Sirius from the ground up as a C++26 codebase whose rendered output matches or exceeds the physical fidelity of DNGR, the renderer DNEG and Kip Thorne built for the film Interstellar, while running on hardware DNGR never targeted: consumer GPUs of every vendor, integrated graphics with a 2 GB memory budget, and bare CPUs, across Windows, Linux, WSL2, and the supported macOS/MoltenVK route.

### 1.2 Engagement classification

Architectural overhaul, entered deliberately by owner direction rather than earned by a diagnostic matrix. The July 2026 structural remediation (commits `58f96a2..1cc9e2a`) already collapsed the system to single authorities and verified it against a 757-test gate; this engagement builds on that verified state rather than on an unaudited one. Per the specification's Profile O, the overhaul decomposes into independently gated programmes, listed in section 6.

### 1.3 Locked owner decisions

1. The rebuild targets C++26. Where the toolchain or third-party ecosystem cannot yet support a C++26 construct, C++23 is the accepted floor, and every such fallback sits behind a feature-test macro so the code upgrades itself as toolchains mature.
2. The style guide combines the Google C++ Style Guide and the C++ Core Guidelines with rules for C++26 features, prioritising compile-time safety. It lives in `docs/STYLE.md`.
3. The renderer is hardware-agnostic through multiple backends, in the manner of Blender Cycles, rather than pinned to one vendor's API. NVIDIA-exclusive design is explicitly rejected.
4. AMD Radeon 780M-class integrated graphics with 2 GB of budget is a supported render target, not merely a supported install target.
5. Windows is the qualified release platform. Linux, WSL2 and macOS (through MoltenVK) remain supported source platforms without release qualification. A platform that was not run is recorded as unexecuted, never inferred as a pass.
6. Existing open-source libraries are preferred over reimplementation wherever they fit.

### 1.4 Decisions taken by the agent under the mandate

These follow Prompt.md section 15: determinations the evidence supports, recorded rather than deferred.

1. Slang is the single source language for GPU kernels. One kernel codebase compiles to SPIR-V for Vulkan today and to CUDA, Metal, and HLSL when native adapters justify themselves. This kills the CPU/GPU physics-drift failure mode structurally: the July remediation found the CUDA kernel carrying its own inlined, drifted copies of the metric physics, and no discipline short of a single source fixes that permanently.
2. Vulkan compute is the primary GPU backend, because it is the one API that reaches AMD, Intel, and NVIDIA silicon on Windows and Linux, reaches Apple silicon through MoltenVK, and reaches WSL2 through Dozen or Lavapipe. Vendor-native adapters are optional accelerations behind the same seam, never requirements.
3. The CUDA/OptiX backend is retired. Geodesic rendering intersects analytic surfaces, not triangle meshes, so OptiX's ray-tracing hardware acceleration structure buys nothing here; NVIDIA hardware is served by the Vulkan backend and, later, by Slang's CUDA emission if profiling justifies it.
4. Source files take descriptive snake_case names. The `[Domain][Category][Sequence][Variant]` codename scheme documented in the pre-rebuild README is superseded by the owner's adoption of a Google-style base. The retired mapping remains in Git (`git show 9e20150:docs/ARCHITECTURE.md`) for historical traceability.
5. The test estate is re-founded with the rebuild. Physics gates carry over with their tolerances intact (conservation drift, oracle agreement, exact Kerr-Schild identities); raw test counts do not, and the new baseline is recorded when the port completes.
6. The double-precision Boyer-Lindquist oracle stack survives the rebuild unchanged in role: deliberately off the render path, the standard the live path is tested against.

### 1.5 Out of scope

- Distributed or farm rendering. DNGR ran on a render farm; Sirius targets single machines, and that difference is a design constraint, not a gap.
- GRMHD-driven disks (imported simulation data). The disk models are analytic.
- ~~Flipping any behaviour flag that gates GPU auto-selection before the parity suites pass on real hardware.~~ Superseded by owner decision, 2026-07-18: go-live executed with the parity suites green on Lavapipe (software Vulkan; CPU/Vulkan shadow-fraction gap ~1e-3, background luminance parity ~5e-6 mean); physical-GPU validation runs via scripts/validate-hardware.sh when silicon is available, and `--cpu` remains the pinned reference path.
- Publishing, packaging for distribution channels, or repository hosting changes.

### 1.6 Guardrails

- Programme work must remain reviewable and release only from one exact clean revision. Branch integration and deployment remain owner decisions; the enforcement model does not infer correctness from a branch name.
- The pre-rebuild render outputs in `renders/` are read-only forensic tapes. They are not current pass evidence without a checked manifest and executable comparator, and are never regenerated in place.
- The oracle stack and the single-authority seams (metric registry, tolerance constants, ISCO, capture surfaces, transfer encodes) survive the port; a change that would fork one of them halts for redesign.
- Every stage lands behind the strict-build and test gates of section 7. Behaviour-preserving claims require executable semantic/oracle evidence; byte identity may be claimed only when a checked manifest and comparator make it reproducible.

### 1.7 Baseline identity

- Repository HEAD at engagement start: `1cc9e2a` on `main`, working tree clean.
- Test estate: 757 tests registered, 756 enabled, 100 per cent passing in 12.6 seconds; 436 labelled Mandatory; one disabled by design (`GeodesicPathTests.PhotonSphereRadius`); one self-skipping without CUDA.
- Build: C++17, CMake 3.28.3, GCC 13.3 default; CUDA kernel present but uncompiled (no nvcc on this machine).
- Toolchain installed for the rebuild: GCC 14.2, Clang 21.1.8, Ninja 1.11.1, Slang 2026.12.0.1 at `/opt/slang`, Mesa 25.2.8 with Lavapipe exposing Vulkan 1.4, glslang and SPIR-V tools.
- C++26 feature surface measured on this toolchain: pack indexing, deducing this, placeholder variables, user-message static_assert, and `= delete("reason")` are usable under `-std=c++2c`; neither measured release compiler defines `__cpp_contracts` or a P2996 reflection macro. Section 5 states the checked-macro and explicit-schema policy this implies.

## 2. The reference standard: DNGR

DNGR (James, von Tunzelmann, Franklin and Thorne 2015, Classical and Quantum Gravity 32, 065001) is the fidelity bar because it is the best-documented cinematic gravitational renderer: it produced the Gargantua imagery in Interstellar at IMAX resolution and yielded two physics papers. Its defining technique separates it from every per-pixel ray tracer, including present-day Sirius: instead of tracing one ray per sample, DNGR propagates a ray bundle, the central null geodesic plus the geodesic deviation equation governing an elliptical cross-section around it. The image of a pixel on the celestial sphere is then a filtered ellipse rather than a point, which eliminates the star-field flicker and aliasing that made point sampling unusable on a cinema screen, at IMAX's roughly 23 million pixels per frame.

The capabilities that constitute DNGR, extracted from the paper, are: Kerr spacetime with spin to the Thorne limit; camera on an arbitrary timelike worldline with relativistic aberration; ray-bundle propagation by geodesic deviation; a lensed accretion disk in both infinitely thin and volumetric forms; gravitational and Doppler frequency shifts applied to disk emission, with the Doppler brightness asymmetry artistically suppressible (the film suppressed it; the physics mode keeps it); a star field sampled through the beam footprint; and high-dynamic-range output into a film compositing pipeline.

The production Cartesian Kerr--Schild family is also constrained by its
defining field equations rather than by component identity alone. For
$Q=\Lambda=0$, its live metric must recover $R_{\mu\nu}=0$. For the
asymptotically flat charged sectors it must recover
$G_{\mu\nu}=8\pi T^{\rm EM}_{\mu\nu}$ from the independently implemented
potential $A_\mu=-Qr l_\mu/\Sigma$, while that potential obeys
$\nabla_\mu F^{\mu\nu}=0$ outside the ring. The spherical cosmological sector
must recover $R_{\mu\nu}=\Lambda g_{\mu\nu}$ and $R=4\Lambda$. The gate
differentiates the live analytic connection with a fourth-order stencil,
inverts the sampled covariant metric through the generic tensor authority, and
derives the Maxwell field from the independent potential; it never calls the
metric-specific analytic inverse or production $H$ as an oracle. Both signs of
spin and charge, a second geometric scale, flat and spherical limits, de
Sitter, and Kottler are represented. The electromagnetic and cosmological
source magnitudes must exceed the numerical envelope sufficiently to prove
that omitting either source would fail the test.

Metrics outside that DNGR parity core remain explicit bounded capabilities. The CPU cosmological sector is the exact spherical positive-$\Lambda$ Kottler metric in horizon-penetrating Cartesian Kerr-Schild coordinates. Its smaller positive root is the black-hole capture surface and its larger root is the cosmological causal-patch boundary; pure de Sitter has only the latter. Named Schwarzschild-de Sitter requests require $9\Lambda M^2<1$. The ADM/Eulerian launch radius must remain at or below $0.99r_c$, and the ordinary finite directional-sky boundary is clamped to $r_c$ rather than being traced through the cosmological horizon as though the spacetime were asymptotically flat. Every accepted CPU segment is parameterised by its actual per-step affine interval. A segment that crosses the finite bound is clipped back onto it before its Jacobi map, polarisation frame, volume transfer, or disk-event search advances, and the sky direction is sampled at that same event. Negative $\Lambda$, rotating/charged cosmological sectors, Nariai/super-Nariai requests, and observers outside the governed patch decline. The camera is not an implied static observer and the celestial texture remains a finite directional boundary condition, not a cosmological radiative-transfer claim.

The rendered Morris--Thorne capability is the asymptotically normalised
zero-tidal Ellis member, $g_{tt}=-1$, in its exact isotropic Cartesian chart.
With isotropic radius $\rho$, its areal radius
and spatial conformal factor are
$r=\rho+b_0^2/(4\rho)$ and
$A=1+b_0^2/(4\rho^2)$, so
$g_{ij}=A^2\delta_{ij}$. The shared CPU/Vulkan scale domain is
$0.1\le b_0\le1000$. The throat is the regular sphere $\rho=b_0/2$ and
$0<\rho<b_0/2$ is the exact second asymptotic end. The declared
curvature is independently recovered from finite differences of the analytic
connection: $R=-2b_0^2/r^4$, and a unit-frequency radial null vector obeys
$R_{\mu\nu}k^\mu k^\nu=-2b_0^2/r^4<0$ on both ends. Thus the represented
traversable geometry explicitly carries the radial null-energy-condition
violation required by Einstein's equation rather than merely reproducing its
coordinate shape. Nonzero constant lapse, non-Ellis shape, and irrelevant
shape-callback requests are outside the live parameter surface and decline.
The declared
In the Cartesian tracer, the `OneSheetCapture` topology finds the observer-nearest root of the accepted
cubic-Hermite segment against the throat, including enter/exit and tangent
contacts whose endpoints remain outside, clips every downstream consumer to
that event, and publishes the distinct dark `Throat` outcome rather than an
intrinsic horizon. `TwoSheet` crosses the regular throat and terminates at
$\rho_-=b_0^2/(4\rho_+)$, the inversion-matched second-end cutoff with the same
areal radius as the observer-side boundary $\rho_+$. Its terminal direction is
mapped into the opposite asymptotically Cartesian frame by the inversion
Jacobian $I-2nn^T$, and the same catalogue is used on both ends as an explicit
symmetric boundary condition. Distinct second-universe content remains
unrepresented. The singular spherical areal chart and $\rho=0$ are never
repaired by coordinate clamps.

For disk-free CPU true-colour rendering without beams the separated Ellis
integral may supply the terminal sky direction and sheet directly at the
same finite boundary. A throat crossing remains dark in one-sheet mode.
Full trajectories, event records and transported variations retain the
Cartesian contract.

The represented Alcubierre capability is
$ds^2=-dt^2+[dx-v_s f(r_s)dt]^2+dy^2+dz^2$, with the bubble centre following
$x_s(t)=x_{s0}+v_st$ and the declared smooth tanh top-hat $f$. Its spatial
slices are flat, its lapse is one, and its $t$--$x$ block has exact determinant
$-1$ with a closed-form inverse. The registry, direct CPU metric, device
metric/connection, and every device RK stage share the complete domain
$|v_s|\le10$, $0<R,\sigma\le1000$, and $0.1\le\sigma R\le100$; malformed or
unresolved profiles decline rather than receiving a repaired denominator or a
zero connection. In geometrised units, the ADM Hamiltonian constraint fixes
the Eulerian energy density to
$T_{\mu\nu}n^\mu n^\nu=-v_s^2[(\partial_yf)^2+(\partial_zf)^2]/(32\pi)$.
An independent fourth-order finite-difference derivative of the analytic
connection reconstructs the Ricci and Einstein tensors and matches that law
for scaled, subluminal, superluminal, and reversed-velocity walls. Thus the
advertised warp geometry explicitly carries its required off-axis negative
energy; no propulsion feasibility or matter-construction claim is inferred.

## 3. Parity criteria

Each criterion is a testable postcondition. Build-gated parity evidence must pass
on the CPU and required Vulkan profiles without skips. P3 and P5 additionally
quantify physical full-frame behaviour and therefore remain unexecuted until a
revision-bound physical-device attestation passes; software Vulkan evidence is
never promoted into that result.

- P1, geodesic accuracy. On the double-precision oracle, energy, axial angular momentum, and Carter constant drift below one part in 10^10 over a ray's full integration in Kerr at spin 0.998; its history-free canonical integrator distinguishes physical capture from Boyer-Lindquist chart exit, midpoint nonconvergence, and failed null projection. On the live path, drift remains below the existing Mandatory tolerance of one part in 10^4. Each accepted device RK4 state must bound the unprojected local null defect and then project the temporal component onto the nearest represented null root while retaining the spatial tangent and chosen light-cone branch; the exact linear $g_{00}=0$ case is represented and an absent root declines. Each declared device precision rung must also complete the same storage-buffer conservation probe to physical capture or escape, so a stricter controller cannot strand a valid trajectory and masquerade as better precision. The Kerr shadow boundary at 1080p matches the Bardeen analytic curve to sub-pixel displacement. CPU and Vulkan share mass-scaled step bounds and an observer-enclosing far boundary across the public $M\in[0.1,100]$ domain; the $M=1$ defaults remain unchanged.
- P2, ray bundles. The renderer propagates the geodesic deviation equation alongside the central ray and derives each sample's footprint from the deviation solution. Both singular axes and the output-plane angle reach catalogue sampling in the exact deterministic celestial tangent basis in which that angle was measured; CPU and Slang share the least-aligned-axis convention. At a finite causal boundary, the CPU Jacobi map terminates on exactly the same localised accepted-segment event as its central ray. Gate: against analytic deviation solutions in Schwarzschild (radial and circular-orbit congruences) the propagated cross-section agrees to one part in 10^6 on the oracle; a deliberately overshooting flat-space segment recovers the exact boundary Jacobi map; the live device basis agrees with the host authority; and a rotating-camera star-field sequence shows bounded per-star brightness variance where per-pixel point sampling measurably flickers.
- P3, star field. Stars render as filtered point sources through the beam ellipse, not as texture lookups; a catalogue of at least 10^5 stars renders without aliasing at 1920 by 1080 and 5616 by 4096 under the memory governor.
- P4, disk. The physical relativistic default uses the zero-torque Page-Thorne flux integrated from a declared stable-orbit inner edge at or outside the ISCO, evaluates every represented nonzero spin without aliasing it to Schwarzschild, and applies invariant circular-emitter frequency transfer exactly once. The CPU metric, disk, invariant transfer, and tracer consume one exact signed-spin ISCO/angular-velocity authority; the Boyer-Lindquist oracle and Slang implementation remain independent comparators. Thermally emitted host colour and binned spectra consume one Planck spectral-radiance-per-metre authority; a stored per-nanometre density differs only by the exact $10^{-9}$ unit conversion. Wien peak wavelength and Stefan-Boltzmann hemispheric radiant exitance have unit-explicit names, consume the physical-constants authority, and decline malformed or unrepresentable domains. The normalised Slang blackbody remains an independent comparator rather than host authority reuse. TrueColor disk radiance is the CIE-weighted Planck integral at $gT$ relative to the unshifted disk at its declared temperature scale, floored at 1,000 K; the earlier $g^4T^4$ scaling remains only as the named `Bolometric` mode. The explicit `ShakuraSunyaev` substitute uses the Newtonian zero-torque shape $F(r)\propto r^{-3}[1-\sqrt{r_\mathrm{in}/r}]$, with the operator temperature defined at $1.5r_\mathrm{in}$; it claims neither relativistic flux nor alpha-disk vertical structure. The bounded volumetric mode uses the explicitly selected radial temperature only under a stationary, vertically isothermal Gaussian grey closure truncated at $|z|\le3H$. Its opacity is normalised by $\sqrt{2\pi}\,\mathrm{erf}(3/\sqrt2)H$, so the unmodulated column through the represented finite support is exactly $\tau_\mathrm{ref}(r/r_\mathrm{ref})^{-3/2}$; optional procedural turbulence perturbs that baseline. Every accepted CPU and device segment is midpoint-sampled: endpoint membership is not used as an intersection proxy because a finite step can enter and leave the atmosphere with both endpoints outside. Observer-to-source grey transfer adds $\Delta I_\mathrm{obs}=e^{-\tau}S_\mathrm{obs}[-\operatorname{expm1}(-\Delta\tau)]$ and retains every finite positive represented $\Delta\tau$, including the first-order optically thin limit. At every volume sample, the physical circular-emitter and diagnostic locally non-rotating frequencies use the actual Boyer-Lindquist latitude and the invariant Killing quantities $E=-p_t$ and $L_z=p_\phi$. The full circular-emitter transfer is the physical default; suppression substitutes the exact ZAMO frequency as a named nonphysical diagnostic and never imports the radial motion of the Kerr-Schild slicing normal. Gates cover cross-consumer orbit identity, independent Page-Thorne quadrature at the ISCO and a truncated edge, a live non-render CPU trace after a changed truncated edge, independent Slang truncated-edge parity, source rejection of host-cache and host/device ISCO substitutions, independent Planck/Wien/Stefan-Boltzmann oracles, exact binned-spectrum delegation, direct Slang blackbody comparison, the Newtonian cubic tail, the Shakura-Sunyaev inner boundary, accepted-segment sampling governance, stable optically thin host/device transfer, finite-column quadrature and CPU/Slang opacity parity, independent arbitrary-latitude Boyer-Lindquist contraction, CPU/Slang ZAMO parity, Killing-field transfer, both live backends, and the measured diagnostic effect.
- P5, camera. Arbitrary camera four-velocity with aberration applied in the camera's local frame; pinhole and finite-aperture models; resolution to 5616 by 4096 within the memory governor. The deterministic exact-count camera sequence treats film jitter and pupil position as four distinct low-discrepancy dimensions; reusing the film pair for the pupil would sample only a diagonal of the lens integral and is rejected by an analytic joint-moment oracle. A finite-aperture sample starts at its metric-aware camera-rest-frame pupil event and points to the requested focus-plane point; direction jitter at one pinhole event is insufficient. The virtual pupil is bounded to $r_\mathrm{pupil}\le0.1\min(r_\mathrm{observer},d_\mathrm{focus})$, keeping the represented construction inside its local tangent-plane domain. Host focal convergence, direct Slang compute parity, and source negative controls gate that geometry before the physical full-frame requirement can be admitted.
- P6, output. Linear HDR EXR remains untouched by the display pipeline. Both host spectral integrations evaluate the explicitly approximate Wyman-Sloan-Shirley CIE 1931 2-degree observer fit at their actual represented wavelengths; it is not described as the official tabulation. Independent samples spanning 380--780 nm from [CIE 018:2019 Table 6](https://cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer), including the fit's worst x-bar region and bound to the published CSV MD5 `17cca777db64b17170f06f67ce9d3ab7`, constrain every sampled channel to absolute error below 0.014; wavelengths outside that band decline to zero, and a direct compute probe judges the fp32 Slang mirror. CIE XYZ relative to D65 reaches linear-light sRGB through one host transform whose exact rational matrix is derived from the declared sRGB primary and white-point chromaticities; the explicitly normalised blackbody-colour path and one parity-gated fp32 Slang mirror consume it. The binned facade's integrated tristimulus scale remains inherited from its physical spectral-radiance density and stops at `ToXyz()`: [sRGB is a D65, display-referred space with a defined in-gamut reference range](https://www.w3.org/TR/css-color-4/#predefined-sRGB), so without an explicitly represented exposure or normalisation and display intent, a primary transform, clipping, and transfer curve do not establish sRGB display values. Its former unused `ToSrgb()` facade and arbitrary `1e-12` range test are retired, and source governance rejects direct display encoding from returning. Sirius likewise does not relabel an AP0 matrix product as [ACES2065-1](https://docs.acescentral.com/encodings/aces2065-1/) because no scene-relative exposure normalisation is represented. The former unused `ToAces()` facade and detached matrix are retired, and source governance rejects their return. The default `ACESFit` display curve is exactly the five-coefficient 2016 Narkowicz scalar rational fit to sampled ACES 1 RRT plus Rec.709 D65 ODT output after removal of the encoding power, with the fit author's baked exposure. It is applied independently per working-RGB channel and is explicitly not the Academy's target-dependent ACES Output Transform: no ACES interchange/working-space, chroma or gamut mapping, display-primary/white-point, viewing-condition, or display-encoding semantics are inferred. Bare `ACES` therefore declines instead of aliasing the fit; the canonical name, parser, enum, coefficients, and dispatch share one host authority, and source governance rejects a copied curve or falsely advertised ACES path. Explicitly normalised blackbody previews, explicit 8-bit views, PNG, and PPM consume one host IEC 61966-2-1 sRGB curve and clipped round-to-nearest quantisation authority; each display writer invokes that transfer mathematics exactly once at its owned output boundary, while non-finite input declines. The live viewer receives the same display-linear postprocess result, including the configured tone mapper and bounded film finish, and its sole installed fragment shader mirrors only the exact IEC transfer curve into an fp32 OpenGL texture with hardware framebuffer re-encoding disabled. Unreachable lens-flare/bloom shader assets and their independent tone/gamma curves are absent from the product. Independent observer samples, primary/white reconstruction, direct device parity, source-derived fit samples, live-shader coefficient comparison, and output decode/round-trip gates judge the shared transforms rather than restating them in production.

## 4. Exceedance criteria

DNGR was a Kerr-family instrument on a render farm. Sirius exceeds it on four axes, each already partially banked by the existing system and each verifiable without DNEG's hardware.

- E1, spacetime catalogue. Nine metric families against DNGR's Kerr (plus the wormhole DNEG built separately for the film): the full existing registry, with the exact isotropic Cartesian Ellis chart completing Morris-Thorne CPU support.
- E2, polarised transport. Physical propagation of polarisation along geodesics (Walker-Penrose transport in the Kerr family), which DNGR did not publish. Gate: the live Kerr-Schild path transports an observer-screen basis on each accepted central-ray segment, conserves the Walker-Penrose complex constant to the live tolerance, and agrees across charts with the independent Boyer-Lindquist oracle. That oracle constructs null/screen initial data as fallible values, checks every RK stage against its finite off-axis chart, retains the last valid state on exit, and never clamps a coordinate failure back into evidence. Thin-disk Stokes emission applies the flux-normalised Chandrasekhar-Sobolev semi-infinite pure electron-scattering atmosphere, explicitly excluding absorption, finite optical depth, returning radiation, and magnetic/Faraday effects. Any backend or transfer model without that full chain declines.
- E3, hardware reach. Interactive progressive preview on a 2 GB integrated GPU and a functional CPU-only path on machines with no GPU at all, where DNGR required a farm.
- E4, verification. A physics test estate with build-failing Mandatory gates and a published oracle stack. DNGR published papers; it did not publish tests.

## 5. Language standard policy

The build compiles as `-std=c++2c` on GCC 14 and Clang 21 and equivalent on MSVC. C++26 constructs divide into three tiers. Tier one, usable now on the measured toolchain, is adopted directly. Tier two, contracts, is wrapped: `SIRIUS_PRE`, `SIRIUS_POST`, and `SIRIUS_ASSERT` compile to native contract syntax when `__cpp_contracts` reports P2900 semantics, and to a checked implementation with enforce/observe/ignore build modes otherwise. Tier three, static reflection, is not adopted or implied: CLI/config binding and Slang parameter packing remain explicit, independently tested authorities. `language_capabilities.h`, the build gate, and `info system` distinguish native support from these substitutes.

## 6. Programmes

The overhaul decomposes into six programmes, each a gated workstream.

1. Foundations: this specification, the style guide, the architecture design, and the repository skeleton (build system, presets, dependency acquisition, formatting and linting configuration, packaging target).
2. The port: Core physics, CPU render path, infrastructure, and test estate move to the new layout and style, behaviour-preserving, gated by registration-complete tests, independent physics oracles, and output encoding/round-trip invariants.
3. The kernel programme: Slang single-source kernels, the Vulkan compute backend, and the kernel-versus-oracle parity suites, gated on Lavapipe since no discrete GPU is present.
4. The memory programme: VRAM budget governor, tiled progressive rendering, and the precision ladder, validated under constrained budgets.
5. The physics programme: ray bundles, filtered star field, camera worldlines, Doppler toggle; the DNGR-parity items P2, P3, P5.
6. Closure: CI matrix, release-aligned packaging, README rewrite, current evidence report, and the parity/exceedance scorecard; historical tapes remain contextual rather than self-authenticating evidence.

Programmes 3 and 4 depend on 2; programme 5 depends on 2 and partially on 3; closure depends on everything. Within each programme, behaviour-preserving stages land before behaviour-changing ones, and the riskiest change (the live-path reroute onto ported code) carries the identity gates of the governing specification.

## 7. Verification gates

- Strict build: zero warnings under `-Wall -Wextra -Wpedantic` treated as errors, on GCC 14 and Clang 21.
- Integration boundary: pull requests and explicit integration dispatches configure the strict qualification topology on Linux, Windows, and macOS and compile every product and test executable, but execute only the named non-render governance and fail-closed authority controls. They must prove that no Mandatory-gate receipt exists before or after that run. Pull requests may not publish evidence; an explicit dispatch may publish only the native Windows compilation domain through a separate gate that binds the full registration, exact nine-case authority selection, all compiled executables, and all products while stating `runtime_ready=false`. Complete Mandatory/runtime evidence remains a protected-push or external-runbook concern.
- External-execution preflight: before a physical/native estate is allowed to spend rendering or viewer resources, a non-promoting exact-candidate preflight executes only machine-readable system/readiness queries and rejects wrong hosts, software/ambiguous devices, wrong native drivers, missing WSL2/display/input prerequisites, insufficient governed memory, missing candidate resources, dirty or mismatched revisions, in-tree reports, and every render/view/test command. Its report names only planned domains and can never satisfy attestation admission.
- Consolidated WSL2 authority: after one exact Radeon/Dozen/IMAX hardware record passes independent verification, the viewer producer may reuse its identical qualification candidate, complete test/JUnit registration, Mandatory gate, receipts, device inventory, and governed products rather than rebuild and rerun the estate. Reuse requires byte-identical live resources and complete device/platform identity, carries the verified upstream execution transcript, and fails before window creation on stale/circular/cross-device input; the viewer frame and native callbacks remain fresh, separate evidence.
- Build-input gate: remote GitHub Actions and FetchContent dependencies use immutable full-commit identities; directly downloaded qualification tools use versioned URLs plus checked-in SHA-256 values, and repository governance rejects movable tags, latest-release routes, or unchecked direct downloads.
- Test gate: live CTest registration equals a zero-failure, zero-error, zero-skip Mandatory JUnit estate; a deterministic receipt binds that execution to all test executables and strict-mode products. The application executable is a structurally non-rendering parsing/validation/projection/input suite; render-session entry, CPU or Vulkan dispatch, rendered-output, and progressive-frame tests are owned only by the rendering executable and carry the `Rendering` label, with source governance rejecting any unclassified app-side execution. Both test executables run beside the candidate and inspect that exact volume without a development resource override. Any prior runtime copy is removed before CTest, qualification/release pre-gate installation and readiness must decline, and only the newly issued receipt is staged afterward, avoiding a receipt that depends on itself.
- Parity gates: kernel-versus-oracle agreement suites for every quantity the kernel computes; beam propagation against analytic deviation solutions.
- Output-evidence gates: physics is checked against independent analytic/numerical oracles, CPU/Vulkan agreement uses claim-scoped statistical tolerances, encoders use decode/round-trip invariants, and physical full-frame claims use decoded dimensions plus governed morphology. Pixel identity is not claimed without a checked manifest and executable comparator.
- Hardware-envelope gate: build evidence proves a viable 2 GB plan and a CPU-only render with no GPU; revision closure additionally requires the same disk-free, beam-filtered 100,000-star moving-ThinLens Vulkan scene to complete at 1920 by 1080 and 5616 by 4096 on the named physical floor device under a 2048 MiB governed budget.
- Qualification-to-release alignment gate: development artifacts are local diagnostics and are never admitted as external evidence. Every external producer first configures the exact clean revision in non-packageable `qualification` mode with warnings-as-errors, enforce-mode contracts, Vulkan/Slang kernels, SPIR-V validation, and the release product topology. Native-build records use a non-promoting gate that hashes the full governed registration, exact nine-case non-render authority selection, all seven compiled executables, all nine products, alignment receipt, and copied candidate; it cannot claim runtime. Physical, runtime, image, and viewer records additionally require the complete Mandatory gate and independently rerun zero-skip estate. Admission cross-binds revision, model digest, test identities, counts, and candidate bytes. A release configuration then requires one verified authority for every domain at that same clean revision and independently reruns the fresh complete Mandatory gate before install/package/readiness.

## 8. Completion

The engagement is complete when every P-item and E-item reports green from the gates above for one exact clean revision, all model-derived external domains are admitted by the release-alignment gate, the six programmes are present and reviewable, the README describes the rebuilt system accurately, and the current evidence report is complete. Branch integration and any deployment are separate owner decisions.
