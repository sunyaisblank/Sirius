# Programmable Camera Sequences

> See [README.md](../README.md) for building, basic rendering, and physics overview.

The [four-second orbit](../scripts/scenes/orbit.json) animates the camera around
a fixed scene. Preview its framing against the flat-space sky, then render
a selected interval with the Kerr disk and linear HDR output.

```bash
mkdir -p renders/orbit
sirius render --cpu -m Minkowski --no-disk -w 320 -h 180 -s 1 \
  --sequence scripts/scenes/orbit.json -o 'renders/orbit/sky-{frame}.png'
sirius render --cpu -m Kerr -a 0.9 -w 320 -h 180 -s 4 \
  --sequence scripts/scenes/orbit.json --frames 36 40 -o 'renders/orbit/kerr-{frame}.exr'
```

The program declares a positive integer `frames`, a positive playback rate
`fps`, and independent `tracks`. Each key is `[frame, value]` or
`[frame, value, curve]`. Use increasing zero-based indices. The outgoing
curve defaults to `linear`. Use `smooth` for cubic ease-in and ease-out, or
`hold` to cut at the next key. Values outside each keyed interval hold
the nearest endpoint. Tracks override the corresponding still settings.

For a continuous move through several marks, use `monotone` on each
outgoing segment of the move. For example, `[[0, 0, "monotone"],
[12, 15, "monotone"], [48, 60]]` passes through 15 at 1.25 units per
frame. Sirius eases the run in and out, carries speed through intermediate
keys, and stops at reversals and plateaus. Each segment stays between
its endpoint values. Leave the last key of the track without a curve.
The same rule works for unwrapped angles, focus distance and `diskFrame`.

For custom easing, set the outgoing curve to `["bezier", c1, c2]`.
Sirius evaluates a cubic Bézier in value with uniform time. Both controls
use the track's units. For example, `[[0, 18, ["bezier", 18, 31]], [23, 32]]`
pulls focus from 18 to 32 with zero initial speed and a slower finish.
The final key must not start a Bézier segment. A curve can overshoot
its endpoints, so the renderer checks sampled values during preflight.

- `distance` uses geometric coordinates. `inclination`, `azimuth` and `fov`
  use degrees. Azimuth interpolates the angles as written, including sign.
- `cameraRoll` rotates the film about the optical axis in degrees.
  A positive quarter-turn sends the right-hand ray toward the original
  top of the image. Angles interpolate as written, including multiple
  turns. Set `observer.cameraRoll` in JSON or use `--camera-roll 30`
  for a still. Roll keeps the observer velocity fixed and rotates the
  sampled pupil with the film. Both texture skies and point catalogues
  support roll on CPU and Vulkan within their existing lens and metric
  limits. Each shutter sample traces the rolled view of a fixed catalogue.
  Sky rotation, sky gain and orbit maps remain texture-only features.
- `skyYaw`, `skyPitch` and `skyRoll` rotate the observer-side TrueColor
  texture in degrees. Use `oppositeSkyYaw`, `oppositeSkyPitch` and
  `oppositeSkyRoll` for the far side of a TwoSheet Morris-Thorne scene.
  Angles interpolate as written, so 0 to 720 makes two turns. The same
  fields work under `observer` in JSON. For stills, use
  `--sky-rotation Y P R` and `--opposite-sky-rotation Y P R`.
- `diskTemperature` sets the temperature scale in kelvin at 1.5 times the
  disk inner radius (100 to 100,000,000 K). It changes the observed spectrum.
  Brightness is the visible-band radiance relative to an unshifted disk at
  this temperature, so animating the track does not change overall exposure.
  Below 1,000 K the reference stays at 1,000 K and the disk fades to black.
  `--color-mode Bolometric` or `"colorMode": "Bolometric"` restores the
  earlier look, whose brightness follows g⁴T⁴ at every wavelength.
- With `--volumetric`, `hOverR` sets the reference thickness ratio (0.01 to
  0.5), `hPower` the radial flaring exponent (−2 to 4), and `tauMidplane`
  the reference column optical depth (0 to 1,000,000). These tracks and
  `diskTemperature` are sampled at every shutter phase. They prescribe
  instantaneous profiles in playback time. They do not solve for fluid
  evolution or propagation delays across the atmosphere.
- `skyGain` and `oppositeSkyGain` set independent linear brightness
  multipliers on those textures. Use 0 for black, 1 for the original sky
  and 2 for one stop brighter. The range is 0 through 65504. Set the
  same fields under `observer` or pass `--sky-gain` and
  `--opposite-sky-gain`. These controls leave disk emission unchanged.
- `cameraBetaForward`, `cameraBetaUp` and `cameraBetaRight` specify local
  aberration independently of the camera path. Sirius does not infer a
  physical worldline or emission time from playback speed.
- With `--lens ThinLens`, animate `focalLength`, `aperture` and `focusDistance`
  in the same units as their CLI options.
- Animate `exposure`, `contrast`, `saturation`, `bloom`, `bloomThreshold`,
  `grain`, `halation` and `vignette` for PNG and PPM. The bloom controls
  enable bloom. The last three enable the film finish. All display tracks
  use the frame centre after shutter integration. Film grain uses the
  absolute frame index, so renders split across workers match a single run.
  EXR retains linear radiance and stores the display exposure, projected
  camera, frame index and playback rate in the JSON string attribute
  `siriusSequenceFrame`.

The filename must contain one `{frame}`, expanded to eight digits.
`--frames 36 40` renders frames 36 through 39 with the same absolute
sampling as a full run. Assign disjoint ranges to separate workers and
use matching scene inputs, precision and backend for continuity. Each
process renders one frame at a time and checks the requested range for
configuration errors and existing destinations before starting. A runtime
failure stops the range. Inspect the last file before resuming in a fresh
range. CPU and retained Vulkan sessions share one decoded sky across
the sequence. Each frame has its own render session and workload controls.
For flat-space texture previews without ray bundles, both backends compute
one observer frame per camera pose. The lens still projects every sample,
and the constant ray direction gives the exact escape direction.

## Regrade linear renders without tracing again

Put `--develop` first after `render`. A still needs only its source EXR,
a new PNG path and the desired display options. For a sequence, supply
`--frames FIRST END` for a constant grade or `--sequence` for display
tracks. Combine both to develop a subrange. This example assumes a
72-frame EXR job from `scripts/scenes/kerr-flyby.json` at 24 fps.

```bash
sirius render --develop still.exr --exposure 0.65 --bloom 0.1 -o still.png
sirius render --develop 'job/frame-{frame}.exr' --film \
  --sequence scripts/scenes/kerr-grade.json -o 'grade-{frame}.png'
python3 scripts/assemble-sequence.py 'grade-{frame}.png' --frames 0 72 --fps 24 -o grade.png
```

To reproduce a direct render, supply the original display options and
sequence. The EXR records only part of the display configuration. The
sequence supplies display tracks and their timing. Camera, shutter and
emission changes require new radiance frames. Use trusted Sirius session
EXRs with ZIP scanlines, float RGBA and the Sirius linear RGB tag.
Development checks dimensions, frame numbers, rate, settings and unused
destinations across the range before decoding one frame at a time. It
does not establish that all frames belong to the same scene. Keep job
checksums for that purpose. Publication requires hard links. After a
decode or write failure, resume from the first missing output.

## Resuming a sequence or sharing it across workers

Use [render-sequence.py](../scripts/render-sequence.py) for PNG or EXR jobs
on a filesystem that supports hard links. Run the following command
again after interruption. It checks completed frames and renders gaps.
Use a dedicated output directory for each job.

```bash
python3 scripts/render-sequence.py --sequence scripts/scenes/orbit.json \
  -o renders/flat-job --chunk-size 12 -- -m Minkowski --no-disk -w 640 -h 360 -s 4
python3 scripts/render-sequence.py --sequence scripts/scenes/orbit.json \
  -o renders/flat-job --verify-only -- -m Minkowski --no-disk -w 640 -h 360 -s 4
python3 scripts/assemble-sequence.py 'renders/flat-job/frame-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/flat-job/preview.png
```

For two workers on shared storage, add `--worker 0 2` on the first and
`--worker 1 2` on the second before the `--` separator. Workers take
alternating chunks. Keep the same chunk size across simultaneous workers.
After they stop, you can change worker count and chunk size. Omit
`--worker` when verifying the entire job. Standard output reports the
number of frames rendered and the number verified from existing files.

**Sharing a grade across workers.** Pass the EXR job directory to
`--develop` and choose a separate PNG job directory for each look.
Use a completed source job on shared storage and leave its files unchanged.
The following commands trace the scene once and develop it with a
separate 72-frame display program.

```bash
python3 scripts/render-sequence.py --sequence scripts/scenes/kerr-flyby.json \
  --adaptive-orbit-mib 16 --format exr -o renders/flyby-raw -- \
  -m Kerr -a 0.9 -w 384 -h 192 -s 4 --tile-size 16
python3 scripts/render-sequence.py --develop renders/flyby-raw \
  --sequence scripts/scenes/kerr-grade.json -o renders/flyby-grade -- --film
python3 scripts/render-sequence.py --develop renders/flyby-raw \
  --sequence scripts/scenes/kerr-grade.json -o renders/flyby-grade --verify-only -- --film
```

Omit `--sequence` for constant display settings. The default range comes
from the source manifest. Select a subset with `--frames`, or use
`--edit` with clips referencing the PNG destination. Weighted development
divides frames by worker speed since every frame has the same dimensions.
Use `--plan-only` to inspect the allocation. This checks headers, frame
numbers, playback rate and display settings. It skips pixel decoding and
source hashes. During development and verification, each worker verifies
the source checksums for its assigned chunks and records the EXR hash in
each PNG receipt. Resume with the same job arguments after interruption.
Run `--verify-only` without worker options for a complete check.

**Allocating work by sample count.** For a shot with changing spatial or temporal
sampling, give every worker the same `--worker-weights` list before the
`--` separator. Supply one positive integer per worker in index order.
For example, use `--worker 0 2 --worker-weights 1 5` on the first machine
and `--worker 1 2 --worker-weights 1 5` on a machine that processes five
times as many samples per second. Use `1 1` for equal throughput.

Each worker receives a contiguous range. The launcher places each cut
at the whole frame boundary nearest the cumulative target sample count.
The `primary` result gives the assigned `first`, exclusive `end` and
`poses`. Short jobs can leave some workers empty. The chunk size still
limits frames per invocation. After workers stop, changing weights or
returning to alternating chunks preserves verified frames.

Sample counts estimate work best when all workers reuse the same orbit
map. Geometry changes, disk shading and image encoding can change the
cost per pose. Combine weights with `--balance` to recover idle capacity.
To inspect the counts, add `--pose-runs` to a native
`sirius --json render ... --plan-sequence` command. Each `pose_runs`
pair gives the number of successive frames and poses per frame after
coalescing adjacent identical poses, starting at the selected first frame.
Each `spatial_runs` pair gives the number of successive frames and the
spatial samples per pixel for each pose. For rolling shutters the launcher
uses the maximum poses per row from `row_pose_runs`. It multiplies the
temporal and spatial counts per frame. The plan reports their sum as
`total_samples_per_pixel`.
This measures requested sampling work before orbit reuse. For eligible
sequences, `orbit_cache.traced_samples_per_pixel_if_enabled` counts
samples traced for maps and direct frames in one invocation. Splitting a sequence
can repeat map builds. If geometry stays fixed, a constant spatial count
can be faster because it avoids rebuilding expensive maps.

**Combining orbits and moving cameras.** The [Kerr flyby](../scripts/scenes/kerr-flyby.json)
has 48 frames that share one view geometry and 24 rolling-shutter frames
that change geometry within each exposure. Use `--adaptive-orbit-mib` to
set a resident map budget in either the launcher or `sirius render`.
The renderer traces a frame directly if its geometry varies during exposure
or its map exceeds the budget. Direct frames leave private maps available
for the return shot within the same invocation. The scene and backend must
support orbit caching. Omit `--orbit-cache-mib` and native map file options
in adaptive mode. The launcher can still manage shared files as shown below.

When a full map exceeds the budget, the CPU and retained Vulkan renderers
can trace each spatial sample once and reuse the event across shutter
phases of the same pixel. A common reference geometry for the frame
centre and every phase lets Sirius process the whole exposure at once.
The worker discards events when it advances to the next pixel. Each worker
uses 40 bytes per spatial sample for events, or 56 with CPU volume transfer,
independent of resolution.

When the geometry changes during an adaptive exposure, Sirius groups
consecutive poses that share a reference camera within each row band.
For example, at a stepped zoom with four azimuth samples before the lens
change and four after, each pixel needs two sets of rays. All eight poses
still contribute in order with their original weights. A continuous zoom
that changes geometry at every phase still traces every phase. These
groups leave resident maps intact and require a band accumulator.

The [Kerr zoom](../scripts/scenes/kerr-zoom.json) holds two lens settings
while a flare orbits, then returns to the opening field of view. Three
row bands each use eight weighted shutter phases. At each end of the two
zoom moves, the lens stays still for part of the exposure. These four
frames use grouped replay. The 20 MiB budget keeps both maps resident.

```sh
mkdir -p renders/kerr-zoom
sirius render --cpu -m Kerr -a 0.9 -w 480 -h 240 -s 2 --tile-size 16 \
  --exposure 0.68 --bloom 0.1 --adaptive-orbit-mib 20 \
  --sequence scripts/scenes/kerr-zoom.json -o 'renders/kerr-zoom/frame-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-zoom/frame-{frame}.png' \
  --frames 0 72 --fps 24 -o renders/kerr-zoom/preview.png
```

For example, plan the [Kerr relighting sequence](../scripts/scenes/kerr-relight.json)
at 1080p with a 32 MiB map budget. Replace `--gpu` with `--cpu` to compare
plans. The 90 frames each trace four spatial samples per pixel and replay
the remaining shutter phases. A 317 MiB budget fits this particular map
and lets later frames use the first frame’s traces too.

```sh
mkdir -p renders/relight-hd
sirius --json render --gpu -m Kerr -a 0.9 -w 1920 -h 1080 -s 4 \
  --adaptive-orbit-mib 32 --sequence scripts/scenes/kerr-relight.json \
  --plan-sequence --pose-runs -o 'renders/relight-hd/frame-{frame}.png'
```

In an adaptive plan, `direct_frames` counts all frames that bypass resident
maps. Its subset `streamed_frames` uses per-pixel reuse. Within this subset,
`grouped_frames` counts exposures that stream individual runs of poses.
The plan gives the peak event storage in `streamed_event_bytes_per_worker`. Worker tiles,
disk shading scratch, shutter accumulators and display buffers are separate.
Compare `peak_map_bytes_if_enabled` with the budget. `minimum_mib` describes
the largest individual map, including skipped maps. Keep the same settings for
reproducibility since direct and cached calculations can round differently.

```bash
flyby() {
  python3 scripts/render-sequence.py --sequence scripts/scenes/kerr-flyby.json \
    -o renders/flyby --adaptive-orbit-mib 16 --shared-map-mib 24 --chunk-size 12 "$@" -- \
    -m Kerr -a 0.9 -w 384 -h 192 -s 4 --tile-size 16 --bloom 0.1 --exposure 0.65
}
flyby --plan-only --trace-weight 25 --worker 0 3 --worker-weights 1 3 1
flyby --trace-weight 25 --worker 0 3 --worker-weights 1 3 1 --balance &
flyby --trace-weight 25 --worker 1 3 --worker-weights 1 3 1 --balance &
flyby --trace-weight 25 --worker 2 3 --worker-weights 1 3 1 --balance
wait
flyby --verify-only
```

`--plan-only` reports the job identity and, with weighted allocation, every
worker's primary range and estimated work. It publishes no job files.
`--trace-weight N` estimates that tracing a fresh sample costs as much as
replaying N cached samples. Supply a positive integer based on timings
for your scene and hardware. Here 25 is illustrative. Without explicit
worker weights the launcher assumes equal capacity. The estimate remembers
the last private view across direct frames and charges each shared map once.
Process restarts, worker boundaries and encoding can change actual times.
Keep the adaptive budget fixed throughout a job. Weights can change between
runs without invalidating existing frames.

**Scheduling expensive chunks first.** For alternating still and moving
shots, add `--schedule-chunks` to each tracing worker. For example, preview
the flyby above with two workers of different speeds.

```bash
flyby --plan-only --schedule-chunks --trace-weight 25 --worker 0 2 --worker-weights 1 2
```

The launcher splits each selected source span into chunks, prices them by
sample count, then assigns the most expensive first to the worker predicted
to finish it earliest. Each worker receives a list of source frame ranges
in execution order. With `--trace-weight`, each chunk starts with an empty
private cache. A shared map build is charged once at its first occurrence
in source order. Actual build ownership depends on worker arrival. Startup,
map transfers, missing frames on resume and cache evictions can change timings.

Use the same scheduling options on all simultaneous workers. Combine with
`--balance` to pick up unfinished peer chunks. Choose enough chunks to occupy
all workers. Planning stores one entry per chunk. Scheduling choices do not
change frame identity, so you can switch schedules between runs. EXR
development continues to use frame counts.

**Balancing unequal workers.** Add `--balance` to every rendering worker
to let a faster machine take over unstarted chunks. Each worker starts
with its usual assignment. When it finishes, it searches backwards for
gaps in peer assignments. A busy range is deferred while independent
work remains. If a worker exits, its operating system releases the lock
and another worker can fill the gap. The following commands run together
on one host. For a shared job across hosts, run one command on each host
with the same inputs and access to the same output directory.

```bash
SIRIUS_THREADS=1 python3 scripts/render-sequence.py --sequence scripts/scenes/orbit.json \
  -o renders/shared-orbit --balance --worker 0 2 --chunk-size 8 -- -m Minkowski --no-disk -w 640 -h 360 -s 4 &
first_worker=$!
SIRIUS_THREADS=6 python3 scripts/render-sequence.py --sequence scripts/scenes/orbit.json \
  -o renders/shared-orbit --balance --worker 1 2 --chunk-size 8 -- -m Minkowski --no-disk -w 640 -h 360 -s 4
wait "$first_worker"
python3 scripts/render-sequence.py --sequence scripts/scenes/orbit.json \
  -o renders/shared-orbit --verify-only -- -m Minkowski --no-disk -w 640 -h 360 -s 4
```

Balancing requires shared byte-range locks that work between all workers.
Keep `checksums/schedule.lock` in place. Use fixed assignment on filesystems
without that support. In balanced mode `assisted` counts the subset of
`rendered` frames taken from peers. A frame rendered by one worker can
also be verified by the original assignee. Sum `rendered` to count new
frames. Each worker checks hashes for its own ranges and looks for gaps
elsewhere. Run the full `--verify-only` command after the workers finish,
especially if a worker stopped before checking its existing frames.

The launcher defaults to CPU and PNG. Put `--backend vulkan`,
`--format exr`, `--frames FIRST END`, `--settings FILE` and
`--orbit-map-in FILE` before the separator as needed. Put native scene
options including `--orbit-cache-mib` after it. A new Sirius process
starts for each missing range within a chunk. For expensive orbits,
build a compatible map once as described below and share it across
workers. Larger chunks amortize startup and map loading. A stop during
rendering can cost up to one chunk of work per worker.

**Sharing multiple maps automatically.** Use `--shared-map-mib` before
the separator to reserve a disk budget for the job. Use
`--orbit-cache-mib` after it for each renderer's host memory. The
following example shares three maps across twelve chunks. Run both
worker commands on a filesystem with shared byte-range locks and hard
links. Then verify the completed job.

```bash
render_roll() {
  python3 scripts/render-sequence.py --sequence scripts/scenes/ellis-sampling.json \
    -o renders/shared-roll --shared-map-mib 31 --chunk-size 8 "$@" -- \
    -m Morris-Thorne --no-disk --wormhole-topology TwoSheet --throat-radius 6 \
    -w 256 -h 144 --tile-size 16 --orbit-cache-mib 23
}
render_roll --worker 0 2
render_roll --worker 1 2
render_roll --verify-only
```

The launcher favours maps covering the most frames, then smaller maps.
It skips one-off views and frames where shutter poses require different
maps. By default those frames use ordinary in-process caching. Adaptive
mode bypasses caching for the multi-geometry frames. The first worker to
need a selected map publishes it under `maps/`. If a map is busy,
workers can start independent chunks before waiting. The native reader
checks every import. Keep the same
disk budget and device identity across workers and retries. The budget
covers selected map files including headers and checksums. Allow separate
space for frames and temporary files. The worker reports selected bytes,
maps built and map loads in `shared_maps`.

Use either automatic sharing or `--orbit-map-in`. Automatic sharing
requires a trusted job directory. Keep map locks in place while workers
are active. After workers stop, removing derived maps preserves the frame
receipts. A later render regenerates missing maps as needed.
`--verify-only` checks frame hashes. Map contents are verified on import.

The launcher uses explicit settings or built-in defaults and ignores
ambient Sirius overrides except `SIRIUS_THREADS`, `SIRIUS_MEMORY_BUDGET_MB`
and `SIRIUS_VULKAN_DEVICE`. Budget each worker separately. Keep hardware,
driver and precision profiles consistent across machines. SHA-256 checks
bind the job to the executable, sky texture, sequence, explicit settings,
optional map, Vulkan kernels when selected, and render arguments. They
cannot establish hardware equivalence. Keep `job.json` and `checksums/`
with the frames. A conflicting job or damaged frame stops the worker
without replacing existing output. Preserve the damaged copy elsewhere
before rerunning to regenerate a missing frame against its checksum.

## Reusing Kerr-Schild and wormhole orbits

The [two-second Kerr orbit](../scripts/scenes/kerr-orbit.json) rotates the
observer through 60 degrees at fixed radius and inclination. Use the optional
orbit cache when azimuth changes but the camera geometry stays fixed.

```bash
mkdir -p renders/kerr-orbit
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-orbit.json --orbit-cache-mib 1 \
  -o 'renders/kerr-orbit/kerr-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-orbit/kerr-{frame}.png' \
  --frames 0 48 --fps 24 -o renders/kerr-orbit/preview.png
```

Add `--plan-sequence` to preflight the same output paths, shots and
shutter samples without allocating a map or writing frames. Omit the
budget to see the minimum first. For example, to size an HD render run

```bash
sirius --json render --cpu -m Kerr -a 0.9 -w 1920 -h 1080 -s 4 \
  --sequence scripts/scenes/kerr-orbit.json --plan-sequence \
  -o 'renders/kerr-orbit/hd-{frame}.exr'
```

The plan counts adjacent identical shutter poses once per frame and
predicts one map build and 183 hits for this orbit. Each `--frames` range
or `--shot` selection starts cold unless you supply a compatible map.
Without a budget the plan estimates a single resident map. With a budget,
`peak_map_bytes_if_enabled` reports the peak combined size of resident
sample arrays. The plan also reports how many shutter frames can
run in a single pass (`batched_shutter_frames`) and the peak extra storage
for a shutter accumulator (`shutter_accumulator_bytes`).
Estimates assume one process and a stable backend and device. Frame
buffers, texture memory, device resources and output space are additional.

The first pose traces the full scene at azimuth zero. Each subsequent pose
reuses the stationary disk radiance and transforms each escaped ray into
the new local observer frame before filtering the sky texture. This
preserves the individual spatial and shutter samples. Changing distance,
optics, velocity, sampling, transfer or metric settings selects a different
map. A Kerr or Schwarzschild thin disk with a `diskTemperature` track,
`diskEmission` profile or orbiting spots reuses the crossing and evaluates
its spectrum at each new temperature.
Returning to a previous configuration reuses its map if still resident.
Display exposure can vary freely. Each process owns its own cache.

Inclination can also vary on disk-free, zero-spin shots in the supported
Kerr-Schild metrics. The [four-second arc](../scripts/scenes/schwarzschild-arc.json) sweeps
from 35° to 145° inclination while turning 105° in azimuth. One map traced
from the equator covers all 96 frames and their shutter samples. A disk
or nonzero spin fixes an axis and makes each new inclination a fresh
trace. The JSON plan reports `spherical` or `axial` in `orbit_cache.symmetry`.
Rebuild older disk-free zero-spin maps that predate this projection.
Disk-free Schwarzschild CPU texture shots without beams now use a
finite-boundary elliptic integral for eligible rays outside the photon
sphere. Rebuild saved CPU Schwarzschild sky maps with the new `spherical-v2`
tag. Zero-spin CPU Kerr uses `kerr-image-v2`. Other spherical Kerr-Schild metrics retain `spherical-v1`.
Rebuild every saved map that lacks the `sky-footprint-v1` tag, wormhole maps
included.
Stationary disk and volume maps hold finished colour, so TrueColor shots also
need the `visible-band-v1` tag. Maps of moving sources and reusable temperature
events are coloured on replay and stay valid.

A spherical map can also replay different camera rolls for a pinhole,
fisheye or equirectangular lens when both transverse camera velocities are zero.
Forward motion is allowed. In other cases the roll becomes part of
the map key. Use `--plan-sequence` to check the number of required
traces before starting a shot.

```bash
mkdir -p renders/schwarzschild-arc
sirius render --cpu -m Schwarzschild --no-disk -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/schwarzschild-arc.json --orbit-cache-mib 1 \
  -o 'renders/schwarzschild-arc/arc-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/schwarzschild-arc/arc-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/schwarzschild-arc/preview.png
```

On CPU, the same arc works with Reissner-Nordstrom, zero-spin Kerr-Newman,
de-Sitter and Schwarzschild-de-Sitter. Rotating Kerr-Newman reuses azimuth
changes at fixed inclination. These four metrics require `--no-disk`.
Use `--charge` for the ratio Q/M or `--lambda` for the positive cosmological
constant in inverse squared coordinate lengths. Changing either value
invalidates a saved map. The cosmological scenes sample the sky at the
tracer's finite boundary, which can lie at the cosmological horizon.

```bash
mkdir -p renders/de-sitter
sirius render --cpu -m de-Sitter --lambda .0015 --no-disk -w 128 -h 128 -s 1 \
  --tile-size 16 --sequence scripts/scenes/schwarzschild-arc.json --orbit-cache-mib 1 \
  --orbit-map-out renders/de-sitter/sky.map -o 'renders/de-sitter/arc-{frame}.png'
```

The [four-second Schwarzschild dive](../scripts/scenes/schwarzschild-dive.json)
moves from 52 to 14 geometric units, changing field of view, roll,
inclination, azimuth and lateral velocity through a 180° shutter.
The changing distance requires a new solution for each pose. Run this
shot without an orbit cache.

```bash
mkdir -p renders/schwarzschild-dive
sirius render --cpu -m Schwarzschild --no-disk -w 640 -h 360 --tile-size 16 \
  --sequence scripts/scenes/schwarzschild-dive.json \
  -o 'renders/schwarzschild-dive/dive-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/schwarzschild-dive/dive-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/schwarzschild-dive/preview.png
```

The [five-second wormhole orbit](../scripts/scenes/ellis-orbit.json) sweeps
across the Ellis throat. In `TwoSheet` mode the central rays emerge into
the opposite sky. Use `OneSheetCapture` for a dark throat. Both modes
reuse inclination and azimuth changes on CPU. Changing the throat radius
or topology requires a new map. Disk-free true-colour CPU renders without
beams solve the sky direction directly at the finite escape boundary,
with Cartesian tracing near critical impact. Rebuild older `ellis-v1`
and `ellis-v2` maps that lack `sky-footprint-v1` before replay. Vulkan renders the
wormhole directly without this cache.

```bash
mkdir -p renders/ellis-orbit
sirius render --cpu -m Morris-Thorne --no-disk --wormhole-topology TwoSheet \
  --throat-radius 6 -w 640 -h 360 -s 4 --tile-size 16 \
  --sequence scripts/scenes/ellis-orbit.json --orbit-cache-mib 36 \
  --orbit-map-out renders/ellis-orbit/sky.map -o 'renders/ellis-orbit/arc-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/ellis-orbit/arc-{frame}.png' \
  --frames 0 120 --fps 24 -o renders/ellis-orbit/preview.png
```

The [six-second sky sequence](../scripts/scenes/ellis-skies.json) reuses
the map above. Only the opposite sky moves for the first two seconds.
Then the camera orbits and the near sky rolls. Each exposure samples
four weighted shutter phases. Sky motion follows playback time and
does not model source travel time. Vulkan can trace Morris-Thorne and
Alcubierre with camera roll, sky rotation and gain. Use CPU for Ellis
orbit maps. The direct Vulkan shader renders each shutter pose separately.

```sh
mkdir -p renders/ellis-skies
sirius render --cpu -m Morris-Thorne --no-disk --wormhole-topology TwoSheet \
  --throat-radius 6 -w 640 -h 360 -s 4 --tile-size 16 \
  --sequence scripts/scenes/ellis-skies.json --orbit-cache-mib 36 \
  --orbit-map-in renders/ellis-orbit/sky.map -o 'renders/ellis-skies/arc-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/ellis-skies/arc-{frame}.png' \
  --frames 0 144 --fps 24 -o renders/ellis-skies/preview.png
```

The [six-second camera roll](../scripts/scenes/ellis-roll.json) uses this
same map. The camera turns 90° in place, holds briefly, then finishes
a full turn while orbiting the throat. The 144° shutter samples 24
times per exposure to keep star trails continuous near the corners.

```sh
mkdir -p renders/ellis-roll
sirius render --cpu -m Morris-Thorne --no-disk --wormhole-topology TwoSheet \
  --throat-radius 6 -w 640 -h 360 -s 4 --tile-size 16 \
  --sequence scripts/scenes/ellis-roll.json --orbit-cache-mib 36 \
  --orbit-map-in renders/ellis-orbit/sky.map -o 'renders/ellis-roll/arc-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/ellis-roll/arc-{frame}.png' \
  --frames 0 144 --fps 24 -o renders/ellis-roll/preview.png
```

For a [banking orbit](../scripts/scenes/ellis-bank.json), substitute
`scripts/scenes/ellis-bank.json` and a fresh output directory in the
camera roll example. At frame 86 the camera reaches its lowest inclination
and levels the film while the orbit continues. The far sky turns
independently throughout the shot.

For a [fade through the throat](../scripts/scenes/ellis-fade.json), use
`scripts/scenes/ellis-fade.json` in the same commands with a separate
output directory. The far side starts black and brightens while the camera
holds. The near sky then dims as the camera moves. Each ray takes the
gain of its endpoint before spatial sampling and shutter averaging, so
the transition also works at pixels straddling the throat.

`--orbit-cache-mib` limits the combined host storage for ray records.
Sirius retains up to 32 maps and evicts the least recently used maps
before allocating space for a new one. Sky and thin-disk maps use 40 bytes per
pixel per spatial sample. 1920 × 1080 at 4 spp needs 317 MiB, in addition
to the render buffers and any shutter accumulator. The render declines
before starting if the budget is insufficient. CLI JSON reports builds and
hits. EXR records the reference meridian and the requested observer pose.
Use TrueColor with a sky texture. CPU Kerr and Schwarzschild shots can
also cache stationary volumetric disks at 56 bytes per spatial sample
(443 MiB at 1920 × 1080 or 1,772 MiB at 3840 × 2160 with 4 spp).
Saved volume maps retain the original 80-byte format. Point catalogues,
bundles, turbulence and Vulkan volume transfer require independent rays.
The cache is off by default.
Independent integrations at other angles can differ numerically,
particularly near critical rays.

## Animate the disk and atmosphere

The first shot heats a thin disk from 2,200 K to 9,700 K and lets it cool.
The second changes thickness, flaring, opacity and temperature together.
The second shot reuses complete volume maps during holds and on the return
path whenever all transfer parameters match. Both examples use the CPU.

```bash
mkdir -p renders/dynamics
sirius render --cpu -m Kerr -a 0.84 --bloom 0.12 --exposure 0.8 --tile-size 16 \
  -w 640 -h 360 -s 2 --orbit-cache-mib 18 --sequence scripts/scenes/kerr-temperature.json \
  -o 'renders/dynamics/temperature-{frame}.png'
sirius render --cpu -m Kerr -a 0.84 --bloom 0.12 --exposure 0.8 --tile-size 16 \
  -w 256 -h 144 -s 1 --volumetric --vol-samples 16 --orbit-cache-mib 48 \
  --sequence scripts/scenes/kerr-breathing.json -o 'renders/dynamics/breathing-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/dynamics/temperature-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/dynamics/temperature.png
python3 scripts/assemble-sequence.py 'renders/dynamics/breathing-{frame}.png' \
  --frames 0 48 --fps 24 -o renders/dynamics/breathing.png
```

To render the temperature shot at 1080p with four spatial samples per
shutter phase, use `-w 1920 -h 1080 -s 4 --orbit-cache-mib 317` and a fresh
output directory. The four shutter phases share each pixel's crossing
data. The 317 MiB budget covers the map alone.

## Four seconds through a stationary atmosphere

This 24 fps orbit combines four spatial samples with a four-sample
180-degree shutter. The map stores the foreground separately so a changing
sky gain affects only the transmitted background.

```bash
mkdir -p renders/atmosphere
sirius render --cpu -m Kerr -a 0.84 --disk-temperature 4900 \
  --bloom 0.15 --exposure 0.7 --volumetric --h-over-r 0.12 --tau 3 \
  --vol-samples 32 -w 640 -h 360 -s 4 --tile-size 16 \
  --sequence scripts/scenes/kerr-atmosphere.json --orbit-cache-mib 50 \
  -o 'renders/atmosphere/cloud-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/atmosphere/cloud-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/atmosphere/preview.png
```

For a 1080p motion preview, use `-w 1920 -h 1080 -s 1 --orbit-cache-mib 111`
and a fresh output directory. This keeps all four shutter samples. For
a more finely sampled image, raise the spatial count to `-s 4` and the map
budget to `--orbit-cache-mib 443`. A different spatial count requires a new
map. Use `--plan-sequence` to check the budget before rendering.

## Sharing an orbit map across runs

Render the first frame once, then reuse its map for later ranges, retries
or edits to the spot profile. This example splits the same four-second
clip across two processes. Both commands use absolute frame numbers.

```bash
mkdir -p renders/parts
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-hotspot.json --orbit-cache-mib 1 \
  --frames 0 1 --orbit-map-out renders/parts/hot.map -o 'renders/parts/hot-{frame}.png'
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-hotspot.json --orbit-cache-mib 1 \
  --frames 1 96 --orbit-map-in renders/parts/hot.map -o 'renders/parts/hot-{frame}.png'
```

Choose one file option per invocation. The selected range must use one
map across every shutter sample. For changes of geometry, select separate
ranges or omit the file options. Export publishes after the first completed
frame and requires an existing directory with hard link support. Existing
maps and staging files are never replaced. If publication fails, the first
frame remains on disk.

Add `--plan-sequence` to the input command to check the entire map before
rendering, without allocating the sample buffer. A matching map gives zero
planned builds. Each worker still needs its own memory budget. Use trusted
maps from the same build for reproducibility. The checksum detects
corruption and does not establish the producer's identity.

For Vulkan, use `--gpu` and omit `--cpu` and `--tile-size 16` on both runs. Give the Vulkan map its own filename.
Use the same device, inventory index, driver, precision and spherical
escape settings for every run. File reuse requires unique device and
driver identification. Workers on different GPUs need their own maps.
Sirius rejects mismatches before replay. Matching Vulkan frames reuse
the host samples without launching transport kernels.

The [double flare](../scripts/scenes/kerr-double-flare.json) reuses that
same map for a different six-second shot. It moves the camera through
110 degrees, changes the shutter and drives two heating pulses through
a shearing disk. Once `hot.map` exists, try

```bash
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-double-flare.json --orbit-cache-mib 1 \
  --orbit-map-in renders/parts/hot.map -o 'renders/parts/flare-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/parts/flare-{frame}.png' \
  --frames 0 144 --fps 24 -o renders/parts/flare.png
```

## Evolving disk emission

The [Schwarzschild flare](../scripts/scenes/schwarzschild-flare.json) follows
a temperature enhancement as it shears across the disk, brightens and
fades. Each shutter sample uses the emission time at the first visible
disk crossing. The camera turns 69° over four seconds. One 36 MiB CPU
cache covers all 384 poses at the settings below.

```bash
mkdir -p renders/schwarzschild-flare
sirius render --cpu -m Schwarzschild --disk-temperature 4700 --bloom 0.14 \
  --exposure 0.55 -w 640 -h 360 -s 4 --tile-size 16 --orbit-cache-mib 36 \
  --sequence scripts/scenes/schwarzschild-flare.json \
  -o 'renders/schwarzschild-flare/flare-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/schwarzschild-flare/flare-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/schwarzschild-flare/preview.png
```

Rebuild previously saved CPU Schwarzschild thin-disk maps. The new
`schwarzschild-disk-v1` solver combines finite sky transport with
ordered disk intersections for TrueColor texture shots without beams.
It retains Cartesian tracing for degenerate launches and ambiguous edges.

The [Kerr transit](../scripts/scenes/kerr-transit.json) cuts from an inclined
orbit to a tilted close-up and back. A shearing hot spot brightens and
fades across the cuts. The middle shot changes observer distance,
inclination, field of view, roll and lateral velocity. With 72 MiB for
orbit maps, the final shot reuses the opening geometry. All 96 frames
use four spatial samples and four shutter samples.

```bash
mkdir -p renders/kerr-transit
sirius render --cpu -m Kerr -a 0.94 --disk-temperature 4600 --exposure 0.55 \
  --bloom 0.12 -w 640 -h 360 -s 4 --tile-size 16 --orbit-cache-mib 72 \
  --sequence scripts/scenes/kerr-transit.json \
  -o 'renders/kerr-transit/transit-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-transit/transit-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/kerr-transit/preview.png
```

For TrueColor texture shots the CPU solves the separated Kerr equations
and preserves the finite sky boundary. Sky-only maps use `kerr-image-v2`.
Rebuild older CPU Kerr sky and thin-disk maps. Stationary shading uses `kerr-stationary-v2`,
while moving sources and reusable temperature events use `kerr-retarded-v3`
to preserve ingoing emission times. Beams, point catalogues, polarisation
and volumes keep their own transport paths.

The [continuous Kerr bank](../scripts/scenes/kerr-bank.json) approaches from
46 M to 22 M, crossing the disk plane before pulling back. It stays outside
the emitting annulus. The camera rolls while a shearing hot spot fades.
This is a prescribed camera path. The field of view, radius and inclination change
through the shutter, so the preview traces 192 distinct poses without
reusing an orbit map. Use `--plan-sequence` to check that workload.

```bash
mkdir -p renders/kerr-bank
sirius render --cpu -m Kerr -a 0.9 --bloom 0.12 --exposure 0.8 \
  -w 320 -h 180 -s 2 --tile-size 16 --sequence scripts/scenes/kerr-bank.json \
  -o 'renders/kerr-bank/pass-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-bank/pass-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/kerr-bank/preview.png
```

The [Kerr focus pull](../scripts/scenes/kerr-focus.json) starts close to
edge-on and rises above the disk over three seconds. The focus plane
moves from 18 M to 31 M and back to 24 M while the aperture closes
from f/1.4 to f/4. The field of view widens independently of the focal
length that sets the physical pupil size. A shearing flare evolves at
the emission time of each ray. The camera velocity keys prescribe
aberration independently of the camera path.

```bash
mkdir -p renders/kerr-focus
sirius render --cpu -m Kerr -a 0.9 --lens ThinLens --bloom 0.09 --exposure 0.5 \
  -w 480 -h 200 -s 4 --tile-size 16 --sequence scripts/scenes/kerr-focus.json \
  -o 'renders/kerr-focus/shot-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-focus/shot-{frame}.png' \
  --frames 0 72 --fps 24 -o renders/kerr-focus/preview.png
```

## A travelling temperature pulse

The [Kerr ring sequence](../scripts/scenes/kerr-rings.json) prescribes a
pulse at seven radii. The near and far sides reach the camera at different
times. This four-second shot reuses one 11.25 MiB map for 384 shutter poses.

```bash
mkdir -p renders/kerr-rings
sirius render --cpu -m Kerr -a 0.9 --bloom 0.11 --exposure 0.68 \
  -w 384 -h 192 -s 4 --tile-size 16 --orbit-cache-mib 16 \
  --sequence scripts/scenes/kerr-rings.json -o 'renders/kerr-rings/ring-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-rings/ring-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/kerr-rings/preview.png
```

For 1920 × 960 use `-w 1920 -h 960 --orbit-cache-mib 282`. The budget
covers the map alone. With more than eight spatial samples per pixel,
multi-phase disk replay also uses a temporary array per active tile.
Its length equals the spatial sample count, regardless of image size
and shutter duration. Use a fresh output directory for each resolution.

Add a top-level `diskEmission` object to either a track program or a shot
timeline. This example heats the entire disk and then returns it to steady
emission.

```json
{
  "timePerFrameM": 1.25,
  "rings": [
    {"radiusM": 8, "temperatureRatioM": [[-20, 1, "smooth"], [0, 1.4, "smooth"], [20, 1]]}
  ]
}
```

Use strictly increasing positive `radiusM` values up to the disk outer edge
(20 M by default).
Each `temperatureRatioM` key is `[emissionTimeM, ratio, optionalCurve]`.
Use increasing times and finite nonnegative ratios. A ratio of 1 preserves
the local temperature. A ratio of 0 makes the opaque disk dark.
Choose `linear` (default), `smooth` or `hold`. Each ray evaluates the
neighbouring rings at its emission time and interpolates their ratios
linearly in radius. Beyond the keyed times or radii the nearest value
holds. A single ring applies everywhere.

The ratio multiplies the disk temperature including any hot spots.
It changes both spectral colour and visible brightness.
The existing `diskTemperature` camera track still sets the colour scale
at each shutter phase. All rings and spots active in a shot must use the same positive
`timePerFrameM`. The profiles prescribe emission in ingoing Kerr-Schild
time. They do not simulate fluid dynamics. Both CPU and Vulkan use this
model on Kerr and Schwarzschild TrueColor thin disks with texture skies.

## Disk extent

Set `--disk-outer-m` or `metric.diskOuterM` in a settings file to move the
physical outer edge for a still or the default for a sequence. The default
is 20 M.
Use a value greater than 11 and below 200. This leaves more than one
maximum device step between the largest retrograde ISCO and the outer
edge and keeps the disk inside the minimum escape sphere. Changing the
edge requires a new orbit map. EXR files with an enabled disk record
the radius in `siriusDiskOuterM`.

The [outer flare](../scripts/scenes/kerr-outer-flare.json) follows a heated
region centred at 26 M. Its temperature falls toward the rim at 48 M.
The thin disk stays opaque out to the chosen radius. Lowering emission
near the rim darkens it without letting background stars shine through.

```bash
mkdir -p renders/kerr-outer-flare
sirius render --cpu -m Kerr -a 0.9 --disk-outer-m 48 --bloom 0.11 --exposure 0.68 \
  -w 640 -h 320 -s 8 --tile-size 16 --orbit-cache-mib 80 \
  --sequence scripts/scenes/kerr-outer-flare.json -o 'renders/kerr-outer-flare/frame-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-outer-flare/frame-{frame}.png' \
  --frames 0 72 --fps 24 -o renders/kerr-outer-flare/preview.png
```

## Orbiting hot spots

The [Kerr hot spot](../scripts/scenes/kerr-hotspot.json) follows one orbit in
four seconds at 24 fps. The camera is fixed. The image changes because
each ray samples a moving temperature enhancement at its emission time.
The sequence uses one 640 KiB transfer map for 384 shutter samples.

```bash
mkdir -p renders/kerr-hotspot
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-hotspot.json --orbit-cache-mib 1 \
  -o 'renders/kerr-hotspot/hot-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-hotspot/hot-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/kerr-hotspot/preview.png
```

Add a top-level `diskSpot` object for one spot or a nonempty `diskSpots`
array of these objects for several. Use one form at the top level and at most
one form in each shot. Spots active together must share `timePerFrameM`.
By default observer time follows the global playback frame across cuts,
holds and independently rendered ranges. Source frame zero sets the
origin of observer time. The centred shutter can sample
negative times. Playback fps and the physical time step are independent.

| Field | Meaning |
| --- | --- |
| `radiusM` | Centre radius in units of M, strictly outside the ISCO and below the outer edge |
| `radialSigmaM` | Positive radial standard deviation in units of M |
| `angularSigmaDegrees` | Angular standard deviation in (0, 180] degrees |
| `initialAzimuthDegrees` | Centre at the reference epoch in the ingoing Cartesian XY plane, from −360 to 360 degrees |
| `temperatureRatio` | Peak emitted temperature divided by local steady temperature, at least 1 |
| `timePerFrameM` | Positive interval between source frames in geometric time units of M |

The six fields above are required. The following controls are optional.

| Field | Meaning |
| --- | --- |
| `rotation` | `rigid` (default) uses the centre frequency throughout. `keplerian` carries the pattern with the local circular flow at each radius. |
| `epochM` | Emission time when all radii align at the initial azimuth. Defaults to zero. |
| `envelopeM` | Increasing keys of the form `[timeM, strength, optional curve]` in absolute emission time. Defaults to full strength. |

The [five-second shear example](../scripts/scenes/kerr-shear.json) starts with
a rising flare. The faster inner disk stretches the spot into an arc as
the camera orbits. The flare then fades. To render the example, run

```bash
mkdir -p renders/kerr-shear
sirius render --cpu -m Kerr -a 0.9 -w 192 -h 128 -s 2 --tile-size 16 \
  --sequence scripts/scenes/kerr-shear.json --orbit-cache-mib 2 \
  -o 'renders/kerr-shear/arc-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-shear/arc-{frame}.png' \
  --frames 0 120 --fps 24 -o renders/kerr-shear/preview.png
```

Strength runs from 0 (steady disk) to 1 (full temperature excess).
The curve controls the interval after its key. Choose `linear` (default),
`smooth` for a cubic ease or `hold` for a step at the next key. The first
and last values extend beyond the keys. Negative times are valid because
the light reaching the camera at frame zero was emitted earlier.
Changing the reference epoch moves the pattern without moving the keys.

The [six-second crossing](../scripts/scenes/kerr-crossing.json) combines
three spots at 5, 7.25 and 10 M. The middle spot shears as the inner
and outer spots orbit at their own rates. Each spot has an independent
strength envelope. Where spots overlap, the renderer adds their excess
bolometric flux above the steady disk and computes one local blackbody
spectrum. The six shutter samples per frame use the emission time at
each ray's disk crossing.

```bash
mkdir -p renders/kerr-crossing
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-crossing.json --orbit-cache-mib 1 \
  -o 'renders/kerr-crossing/cross-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-crossing/cross-{frame}.png' \
  --frames 0 144 --fps 24 -o renders/kerr-crossing/preview.png
```

Add `--orbit-map-in renders/parts/hot.map` to the render command to
reuse the events from the single-spot example. The map also works
after edits to the number, orbits and envelopes of the spots.

This prescribed temperature model includes light travel delays and
optional orbital shear. It omits fluid dynamics and metric feedback. Use
a Kerr or Schwarzschild TrueColor thin disk with a sky texture and an
optional camera shutter. The legacy disk motion
blur switch remains unsupported. Use EXR for linear radiance and per-frame
model and shutter metadata.

## Speed ramps, freezes and rewind

The [six-second Kerr rewind](../scripts/scenes/kerr-rewind.json) moves through
84 source frames in two seconds, holds the disk clock while the camera
sweeps through 80 degrees, then runs the disk backwards. It reuses the
same transfer map as the Kerr hot spot.

```bash
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-rewind.json --orbit-cache-mib 1 \
  --orbit-map-in renders/parts/hot.map -o 'renders/parts/back-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/parts/back-{frame}.png' \
  --frames 0 144 --fps 24 -o renders/parts/back.png
```

Add `diskFrame` to the `tracks` of a shot with `diskEmission`, `diskSpot` or `diskSpots`.
Each key pairs a local playback frame with an absolute source frame.
Source frames can be fractional or negative. All camera curves work here,
including Bézier controls in source frames. Equal values joined linearly
freeze the clock. A `hold` followed by a different value jumps at the key.
Omitting the track restores the global playback frame as the source frame.

Each shutter sample evaluates the track separately. Sirius multiplies the
source frame by `timePerFrameM` to get the observer time in M, then applies
each ray's travel delay to evaluate emission. The camera and shutter still
follow playback time. This is an editing control. Rewind leaves the orbital
physics and light propagation unchanged.

## Retiming a complete take

The [four-second return shot](../scripts/scenes/kerr-return.json) uses one
`sceneFrame` track to move through 120 source-frame intervals, pause and
play backwards. Edit this curve to change the timing of the camera, sky,
temperature, atmosphere and orbiting spot together.

```json
"sceneFrame": [[0, 0, "smooth"], [42, 120], [53, 120, "smooth"], [95, 0]]
```

The first number in each pair is the shot-local playback frame. The second
is the shot-local source frame. Values and Bézier controls can be fractional
and must lie in [0, 99999999]. With this track, scene keys may extend past
the edited duration, up to source frame 99999999. Cuts, output numbering,
`samplesPerPixel`, `shutterAngle`, `shutterSamples`, `shutterBands` and
`readoutFrames` stay on playback time.

Each shutter phase independently looks up its source frame before sampling
scene curves. A `diskFrame` curve then maps that source frame to the absolute
disk clock. Without it the disk clock equals the shot's first global frame
plus the source frame. A cut resets the mapping. CLI JSON and EXR record
`scene_frame` at the centre of a retimed exposure. EXR also records the
source position of each shutter pose.

```bash
mkdir -p renders/kerr-return
sirius render --cpu -m Kerr -a 0.9 -w 640 -h 360 -s 4 \
  --sequence scripts/scenes/kerr-return.json --orbit-cache-mib 80 \
  -o 'renders/kerr-return/loop-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-return/loop-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/kerr-return/preview.png
```

## Independent camera moves and grades

In the [frozen orbit](../scripts/scenes/kerr-time-offsets.json), scene time
pauses at source frame 48 from playback frames 24 through 47. The camera
continues moving two degrees per frame while saturation drops and recovers.
The pause holds the disk observer time at 72 M. Each ray still samples
emission at its own retarded time, so the moving view can reveal different
parts of the orbiting spot.

```json
{
  "sceneFrame": [[0, 0, "smooth"], [24, 48], [47, 48, "smooth"], [71, 96]],
  "cameraFrame": [[0, 0], [71, 142]],
  "gradeFrame": [[0, 0, "smooth"], [36, 72, "smooth"], [71, 0]]
}
```

Put these curves in `tracks`. Each maps shot-local playback directly to
its own source frames. Omit either override to follow `sceneFrame` for
that group. With no mapping, the source follows playback.

- `cameraFrame` drives distance, inclination, azimuth, roll, camera velocity
  components, field of view, aperture, focus distance and focal length.
  Every shutter phase and readout band samples this curve independently.
- `gradeFrame` drives exposure, contrast, saturation, bloom, bloom threshold,
  grain intensity, halation and vignette at the frame centre. The same
  mapping works in `--develop`. Grain seeds retain the absolute output index.
- Sky orientation and gain on either side, disk temperature, atmosphere
  and the input to `diskFrame` stay on scene time. Shutter settings and
  spatial counts stay on playback time.

The mapping keys must fit the shot. Values and Bézier controls use the
same range as `sceneFrame`. Only remapped groups may extend their source
keys beyond the shot. CLI JSON and EXR include `camera_frame` and
`grade_frame` when specified. EXR also includes `camera_frame` for every
shutter pose. The grade is applied after integrating linear radiance.

```bash
mkdir -p renders/kerr-time-offsets
sirius render --cpu -m Kerr -a 0.9 -w 1920 -h 1080 -s 4 --tile-size 16 \
  --sequence scripts/scenes/kerr-time-offsets.json --orbit-cache-mib 336 --bloom 0.1 \
  -o 'renders/kerr-time-offsets/frame-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-time-offsets/frame-{frame}.png' \
  --frames 0 72 --fps 24 --crf 13 -o renders/kerr-time-offsets/frozen-orbit.mp4
```

For a smaller preview use `-w 384 -h 216 --orbit-cache-mib 40` and a
separate output directory. Check the orbit budget with `--plan-sequence`
when changing optics or sampling.

## Multi-shot timelines

The [four-second timeline](../scripts/scenes/timeline.json) cuts from a wide
approach to a thin-lens close-up and back to a wide reveal. Render the full
timeline or select a named shot with its original frame numbers.

```bash
mkdir -p renders/timeline
sirius render --cpu -m Minkowski --no-disk -w 320 -h 180 -s 4 \
  --sequence scripts/scenes/timeline.json -o 'renders/timeline/sky-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/timeline/sky-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/timeline/preview.png
sirius render --cpu -m Minkowski --no-disk -w 320 -h 180 -s 4 \
  --sequence scripts/scenes/timeline.json --shot close -o 'renders/timeline/detail-{frame}.exr'
```

The Python assembler copies the compressed Sirius PNG frames into a looping
APNG. Supply the absolute range and playback rate, including a fraction
such as `24000/1001` if needed. Assembly uses memory proportional to one
frame. It checks dimensions and chunk checksums, then publishes the result
with a hard link on the destination filesystem. The output must be new.

Reuse complete Sirius APNG shots at the same dimensions and constant rate.
Repeat `--append` in playback order. Each input plays once. Timing comes
from the animation headers. No intermediate frame files are needed.

```bash
python3 scripts/assemble-sequence.py renders/timeline/preview.png \
  --append renders/timeline/preview.png -o renders/timeline/replay.mp4
```

Both numbered frames and animations support these destinations.

- `.png` or `.apng` preserves compressed RGBA frames outside transitions using Python alone.
- `.mov` copies the PNG frames into a QuickTime container with alpha intact.
- `.mp4` encodes RGB without alpha as limited-range BT.709 YUV 4:2:0 with
  sRGB transfer and H.264 (libx264). Both dimensions must be even.
  `--crf 16` controls compression (lower improves quality) and `--threads 4`
  sets the filter and encoder pool sizes. These are the defaults.

MOV and MP4 require FFmpeg on PATH or the optional Python package
`imageio-ffmpeg`. Before publishing a MOV, the assembler reads its PNG
packets back through FFmpeg and verifies their SHA-256 against the input
stream. Video encoding needs additional codec buffers.
Use the source frames for scientific comparisons.

Use a top-level `fps`, optional `shutter`, and ordered `shots` array.
Each shot requires a unique nonempty `name`, positive `frames` and
`tracks`. Keys count from zero within each shot. The sum of the durations
determines the timeline length. Each shot starts from the original still
settings, so a track in one shot cannot alter the next. An optional
`lensModel` selects `Pinhole`, `ThinLens`, `Fisheye` or `Equirectangular`. Switching
away from ThinLens resets its optical settings before applying tracks.

**Changing physical parameters at cuts.** A shot can override `mass`
(geometric M), `spin` (a/M), and `diskOuterM` (outer radius in M).
Place these numbers alongside `name` and `frames`. Every shutter phase
uses the same stationary metric. A cut compares separate physical scenes.
The metric family stays fixed and the next shot inherits the original
command settings unless it supplies its own overrides.

The [Kerr comparison](../scripts/scenes/kerr-match-cuts.json) follows an
orbiting hot spot through four one-second shots. The second shot sets
spin to zero, the third increases the mass and narrows the disk, and
the last returns to the first geometry. Observer distance stays in
coordinate units. Disk radii and emission times scale with each shot's
mass. Rings and spots must fit the disk in each shot that uses them. Sirius checks
spot centres against the ISCO of each selected shot before publishing
frames.

```bash
mkdir -p renders/kerr-match-cuts
sirius render --cpu -m Kerr --disk-temperature 5800 --sky-gain 0.24 \
  --exposure 0.68 --bloom 0.1 -w 640 -h 320 -s 4 --tile-size 16 \
  --orbit-cache-mib 96 --sequence scripts/scenes/kerr-match-cuts.json \
  -o 'renders/kerr-match-cuts/frame-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-match-cuts/frame-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/kerr-match-cuts/preview.png
```

At this resolution each map needs 31.25 MiB. A 96 MiB budget keeps
three maps resident for the return shot. With 32 MiB the return shot
rebuilds its map. If a disk-free sequence switches between spherical
and axial symmetry, the JSON plan reports `orbit_cache.symmetry` as
`mixed` and prices each shot using its own symmetry.

## Relighting at cuts

Each shot inherits the top-level hot spots and emission rings independently.
A shot's `diskSpot` or `diskSpots` replaces the entire spot group. Its
`diskEmission` replaces the rings. Set either source to `null` in a shot
to clear it for that shot alone. To change `timePerFrameM`, replace or
clear any inherited source that uses a different step. Use a `diskFrame`
track to restart a flare at a cut. A steady shot cannot use that track.

The [Kerr relighting sequence](../scripts/scenes/kerr-relight.json) opens
on a steady disk, adds a hot spot, switches to two spots, pulses a ring
and returns to the original hot spot. All five shots share one orbit map.
When a sequence mixes steady and timed lighting, even the steady shot
retains disk crossing events so its map can relight later shots. This
also works when rendering shots separately with `--shot`.

```bash
mkdir -p renders/kerr-relight
sirius render --cpu -m Kerr -a 0.9 --disk-temperature 5400 --sky-gain 0.22 \
  --exposure 0.68 --bloom 0.1 -w 640 -h 320 -s 4 --tile-size 16 \
  --distance 36 --inclination 72 --fov 46 --camera-roll -6 \
  --orbit-cache-mib 32 --sequence scripts/scenes/kerr-relight.json \
  -o 'renders/kerr-relight/frame-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/kerr-relight/frame-{frame}.png' \
  --frames 0 90 --fps 24 -o renders/kerr-relight/preview.png
```

**Full-sphere panoramas.** Use `--lens Equirectangular --fov 180`
with a 2:1 frame for a complete sphere. The centre looks forward and the
left and right edges meet directly behind the camera. At either pole
all longitudes give the same direction. The ray remains defined but the
two-dimensional angular differential is singular there. Smaller vertical
fields of view crop latitude symmetrically. Longitude always covers
360° regardless of resolution. Set the vertical field explicitly if
the default 60° band is too narrow.

[The panorama example](../scripts/scenes/kerr-panorama.json) follows an
orbiting hot spot as the camera turns around a Kerr black hole. Each
shutter phase samples the physical model at its own time. Render a
preview and assemble it into an equirectangular video with

```bash
mkdir -p renders/panorama
sirius render --cpu -m Kerr -a 0.9 --sequence scripts/scenes/kerr-panorama.json \
  -w 640 -h 320 -s 4 --tile-size 16 --orbit-cache-mib 40 --bloom 0.09 \
  -o 'renders/panorama/frame-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/panorama/frame-{frame}.png' \
  --frames 0 72 --fps 24 --spherical -o renders/panorama/movie.mp4
```

For 2048×1024 use `-w 2048 -h 1024 --orbit-cache-mib 336` at four
spatial samples. Use `--spherical` only for equirectangular footage covering
360° of longitude. It adds monoscopic [Spherical Video V2](https://github.com/google/spatial-media/blob/master/docs/spherical-video-v2-rfc.md)
metadata to MP4, including exports from edit lists. Allow space for two copies
during encoding. Players that ignore the tags may need manual projection selection.
Omit the flag for ordinary rectangular playback.

For an existing single-track, nonfragmented Sirius H.264 MP4, tag a new
copy without re-encoding or editing the original.

```sh
python3 scripts/assemble-sequence.py renders/kerr-panorama/panorama.mp4 \
  --spherical -o renders/kerr-panorama/panorama-360.mp4
```

Set `--latitude-fov` to the rendered vertical coverage for a symmetric crop
(default 180°). Optional `--sphere-pose YAW PITCH ROLL` specifies fixed
orientation in degrees for the entire movie. These tags describe existing
pixels. They do not crop or reproject them.

Bloom and halation wrap horizontally on the film and reflect at its vertical
bounds. These are image-space effects. EXR stores the lens name in
`siriusCamera` so `--develop` preserves the horizontal boundary even
when grading with a different sequence. Earlier files without a lens
name retain the original reflected boundary.

An equidistant fisheye maps the vertical field of view linearly to
angle. Use `--lens Fisheye --fov 360` for a full sphere on a square
film. The forward direction is at the centre, the horizon of the
camera hemisphere lies halfway to the rim and the antipode is on
the rim. Wider films leave unused columns and narrower films crop
the circle. Samples beyond the antipode contribute zero linear RGB
and retain their averaging weight. Display lift, bloom or film effects
can still affect these pixels. Pinhole and ThinLens retain the 170°
limit. The interactive viewer accepts the same lens and FOV flags.

The [Kerr sphere](../scripts/scenes/kerr-sphere.json) turns around a
spinning black hole under a changing disk temperature. The camera
uses a fixed roll, four spatial samples and three shutter phases.
The CPU and retained Vulkan paths use continuous camera projection.
For direct Vulkan traces the host supplies each projected direction
and mask to the device before integration.

```bash
mkdir -p renders/sphere
sirius render --cpu -m Kerr -a 0.9 --sequence scripts/scenes/kerr-sphere.json \
  -w 384 -h 384 -s 4 --tile-size 16 --orbit-cache-mib 48 --bloom 0.09 \
  -o 'renders/sphere/frame-{frame}.png'
```

Each shot inherits the timeline shutter unless it supplies its own or sets
`"shutter": null` for instantaneous samples. Cuts sit halfway between frame
centres. No exposure mixes poses from different shots. Use either `--shot`
or `--frames`. In this example, `--shot close` selects global frames 36
through 59, equivalent to `--frames 36 60`. In EXR and the final CLI JSON
record, `shot.frame` is local and the enclosing `frame` remains global.

## Editing completed exposures

Use an [edit list](../scripts/edits/kerr-return.json) to cut, hold, repeat or
reverse completed images. For the return shot, render frames 0 through 42
once, hold frame 43 for ten output frames and play 42 through 0 backwards.
This produces 96 frames from 44 exposures. Use `sceneFrame` instead when
changing the physical time sampled *inside* the shutter. Replaying an image
keeps the original motion blur, even with an asymmetric shutter.

```bash
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-return.json --plan
python3 scripts/render-sequence.py --sequence scripts/scenes/kerr-return.json \
  --edit scripts/edits/kerr-return.json -o renders/kerr-edit --chunk-size 48 \
  -- -m Kerr -a 0.9 -w 640 -h 360 -s 4 --orbit-cache-mib 36
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-return.json \
  -o renders/kerr-edit/result.png
```

An edit has an integer or rational-string `fps` and a nonempty `clips` array.
Clips play in listed order. Each `source` is relative to the edit file.
Use `frames: [first, end]` with an exclusive end, absolute numbers for a
PNG pattern or zero-based positions in a Sirius APNG. Set `reverse` to
`true` to visit the selected frames backwards. Set `repeat` to a positive
integer to play the entire clip that many times. A one-frame range with
`repeat` holds a single exposure. The output limit is 100 million frames.

`--plan` merges overlapping and adjacent ranges per source without reading
the images. For each job directory referenced by `frame-{frame}.png`, run
the launcher with that directory as `-o` and supply its scene and settings.
The launcher checks the scene rate, preflights all selected ranges and
partitions only their combined work. It keeps absolute frame numbers for
sampling, locks and checksums. Use the same edit across workers. Omit
`--frames`. Repeat the launcher command with `--verify-only` before the
`--` separator to check the selection. Recutting can reuse verified frames
in an edit job if the render inputs, options and shared map selection stay
the same. Use a fresh directory when those change.

The [three-shot example](../scripts/edits/kerr-passages.json) mixes two
existing 1080p APNGs with newly rendered frames. All dimensions and rates
must match. The assembler validates each selected APNG in full once, including
unused frame checksums. It keeps eight bytes of seek offsets per distinct
selected APNG frame, plus interval tables and working image buffers.
Output can be APNG, MOV or MP4. The original numbered frames and linear EXRs
stay intact.

## Previewing part of a cut

Use `--timeline FIRST END` with `--edit` to work on a range of the finished
film. Frame zero is the start of the edit and END is exclusive. The range
must fit the film. For example, these 16 frames straddle the hold and the
reversal. They use only four source exposures, numbered 40 through 43.

```bash
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-return.json \
  --timeline 40 56 --plan
python3 scripts/render-sequence.py --sequence scripts/scenes/kerr-return.json \
  --edit scripts/edits/kerr-return.json --timeline 40 56 -o renders/kerr-edit \
  -- -m Kerr -a 0.9 -w 640 -h 360 -s 4 --orbit-cache-mib 36
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-return.json \
  --timeline 40 56 -o renders/kerr-edit/turn.png
```

The plan reports selected output length, absolute transition intervals
clipped to the selection and the union of required source ranges. Run only
the jobs listed for that selection. Give all workers on a job the same
range, including when using `--develop`, `--plan-only` or `--verify-only`.
Omit `--timeline` later to complete the edit using existing receipts under
the same job settings. A change to shared map selection can change job identity.

To split assembly across machines, export adjacent ranges to separate APNGs
and join them in order with `--append`. Both inputs to each selected
transition retain their original timing, even if a range starts halfway
through a wipe or dissolve. Encode the joined animation once for MP4 delivery.

## Dissolves and wipes

Add a `transition` to the incoming clip to overlap its first frames with
the end of the previous clip. The [Kerr light edit](../scripts/edits/kerr-light.json)
uses a 12-frame dissolve and a 24-frame soft wipe. Its three source shots
total 240 frames and play for 204 frames (8.5 seconds at 24 fps).
The [1080p edit](../scripts/edits/kerr-light-hd.json) combines two animations
and a numbered sequence. Both examples need the source renders listed in
their edit files.

```json
{"source": "take.png", "frames": [0, 96],
 "transition": {"frames": 24, "type": "wipe-left", "curve": "smooth", "feather": 0.3}}
```

- `type` defaults to `dissolve`. The wipes are `wipe-left`, `wipe-right`,
  `wipe-up` and `wipe-down`, named for the direction of travel.
- `curve` is `linear` by default. Use `smooth` for a gradual start and stop.
- On wipes, `feather` ranges from 0 (a hard edge) to 1 (the whole width
  or height). It defaults to 0.
- `frames` is a positive integer. A transition applies once after clip
  reversal and repetition. The first clip cannot have one. The two ends
  of a clip must have enough frames for their combined overlaps.

```bash
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-light.json --plan
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-light.json -o renders/light.png
```

The plan lists overlap ranges on the output timeline and retains all
source frames needed by both sides. Only overlapping images are decoded
and recompressed. The blend uses linear display light and premultiplied
alpha after the original exposures have been tone mapped. Keep the
scene-linear EXRs for scientific comparisons. NumPy is optional and
accelerates large blends. The standard-library path uses the same transfer
thresholds and weights.

## Accelerating transition assembly

For large transitions, build and check the optional CPU library with a
native preset. This target needs neither GPU kernels nor Python development
headers. Use the library from your own trusted build, with the same CPU
architecture as the Python interpreter.

```bash
cmake --preset linux-gcc
cmake --build --preset linux-gcc --target sirius_blend_check
python3 scripts/assemble-sequence.py --edit scripts/edits/kerr-light-hd.json \
  --timeline 91 113 --blend-workers 4 \
  --blend-library bin/linux-gcc/src/sirius/render/libsirius_blend.so \
  -o renders/light-window.png
```

The example needs the 1080p source shots listed in the edit. On other
platforms pass the corresponding built shared library (`.dylib` or `.dll`).
The check target uses a native, test-enabled preset without sanitizers.
The native path receives the same mask, linear-light table and rounding
thresholds as the Python path. An explicitly requested library must load
successfully. Omit `--blend-library` to use NumPy when available or plain Python.

`--blend-workers` bounds the number of transition frames in flight. Start
with one (the default) for low memory use and increase it for large overlaps.
Each worker can retain two compressed input frames, a compressed output
and temporary scanline buffers. Results are emitted in timeline order.
The setting also works without the library. Plain cuts use no worker pool.
MP4 encoding uses its own `--threads` budget.

## Camera motion blur

Frames are instantaneous by default. To integrate camera motion, add
`"shutter": {"angle": 180, "samples": 4}` alongside `tracks`, as in the
[two-second camera move](../scripts/scenes/shutter.json). The angle in degrees
must be positive and at most 360. At 24 fps, 180 degrees spans 1/48 second
of playback time. Sirius samples the midpoints of 2 to 4096 equal intervals
centered as a group on the absolute frame index. A shutter spanning a
`hold` jump sees both poses. Use separate shots for a clean cut.

Use a `samplesPerPixel` track to change spatial sampling during a shot.
For example, `"samplesPerPixel": [[0, 16], [24, 4], [72, 16]]` spends
16 samples per pixel on the opening and closing frames and four per
pose through the middle. Each key holds an integer from 1 to 4096.
The frame centre sets the count for every shutter phase, including those
before the key. Shots without the track use the configured `-s` value.

The [sampling example](../scripts/scenes/ellis-sampling.json) trades spatial
samples for temporal samples during a camera roll. Each spatial count
uses its own map. At 256 × 144, the 16, 4 and 2 spp maps together need
31 MiB rounded up. With 31 MiB, all three stay resident and require
22 traced samples per pixel across the clip. With 23 MiB, the final
16 spp map must be rebuilt and the total rises to 38. The plan checks
that the largest individual map fits before rendering. Select a range
with a constant count and compatible geometry to import or export one map.

To vary motion blur within one shot, add either of these tracks to a
sequence with a shutter. Both override the corresponding shutter settings
at the frame centre, using the same local frame numbers as camera tracks.

- `shutterAngle` changes the exposure duration in degrees. Keys and Bézier
  controls must stay in [0, 360]. At zero a global shutter renders a single
  sharp pose and a rolling shutter retains one pose per band. A changing
  angle preserves the brightness of a constant source.
- `shutterSamples` sets the number of uniformly spaced samples. Each key
  holds its integer count from 2 to 4096 until the next key. Use
  `[frame, count]` or `[frame, count, "hold"]`. A weighted profile fixes
  its own sample count while allowing angle and scan changes.

The [four-second shutter ramp](../scripts/scenes/ellis-shutter.json) keeps
the camera rolling as the shutter opens to 270° and closes again. It
spends 24 samples per frame near the widest angle and four at the
narrowest nonzero angles. Use the camera roll commands above with
`scripts/scenes/ellis-shutter.json`, a fresh output directory and
`--frames 0 96` for the assembler.

For a programmable shutter, replace `samples` with a `profile` of 2 to
4096 `[phase, weight]` pairs. Phase is the fraction of the shutter interval
from opening to closing. Phases must increase strictly between 0 and 1.
Each weight is positive and within the normal binary32 range. The renderer
divides by the sum of the weights, so scaling all weights equally preserves
the exposure. The EXR shutter metadata and final CLI JSON retain the profile.

For a rolling shutter add both `bands` and `readoutFrames` to the shutter.
The [Kerr scan](../scripts/scenes/kerr-scan.json) uses 192 horizontal bands
and a readout lasting 0.9 frames. At 192 rows every row has its own time.
Positive values scan down and negative values scan up. The magnitude
must be greater than zero and at most one. Use 2 to image-height bands
with at most 4096 total samples across bands per frame. Each band uses
the same sample count or weighted profile. For instantaneous sampling
set `"angle": 0, "samples": 1`.

```bash
sirius render --cpu -m Kerr -a 0.9 -w 384 -h 192 -s 4 --tile-size 16 \
  --bloom 0.11 --exposure 0.68 --orbit-cache-mib 16 \
  --sequence scripts/scenes/kerr-scan.json -o 'renders/scan/scan-{frame}.png'
```

The [Kerr scan reversal](../scripts/scenes/kerr-scan-reversal.json) slows a
downward scan to a global exposure on frame 24 and then scans upward.
Use the command above with this sequence and a fresh output directory.
Two optional tracks override rolling shutter settings at playback frame
centres, independently of camera or scene retiming.

- `readoutFrames` accepts signed keys and Bézier controls in [-1, 1].
  A zero track value combines the bands into one global exposure, keeping
  the temporal profile unless the shutter angle is also zero.
- `shutterBands` holds an integer count from 2 to 4096 until the next key.
  Use fewer bands for slower scans to reduce pose setup work. Active bands
  must fit the image height. The configured band count times the configured
  samples per band must stay within 4096 even when a track reaches zero.

Check `--plan-sequence --pose-runs` before increasing the number of bands.
The plan counts all poses in `pose_runs` and the maximum per row in
`row_pose_runs`. Worker allocation uses the latter with spatial sampling.
A shared orbit map keeps this example to one geometry pass. If a moving
camera would rebuild the map for every pose, omit `--orbit-cache-mib`.
Uncached CPU and Vulkan exposures schedule and store only the current
band. Physical point detectors still evaluate complete intersecting blocks.
Map construction always covers the whole image. Compare
`orbit_cache.traced_samples_per_pixel_if_enabled` with
`total_samples_per_pixel` in the plan when deciding whether to cache.

The [Kerr descent](../scripts/scenes/kerr-descent.json) changes distance,
inclination, azimuth, roll and field of view during the scan. Render its
three-second approach with a bottom-to-top readout and a weighted shutter.

```bash
sirius render --cpu -m Kerr -a 0.9 -w 384 -h 192 -s 4 --tile-size 16 \
  --bloom 0.13 --exposure 0.75 --sequence scripts/scenes/kerr-descent.json \
  -o 'renders/descent/dive-{frame}.png'
```

The [two-pulse example](../scripts/scenes/kerr-pulses.json) samples the start
and end of a full-frame exposure. The second pulse contributes twice as
much light as the first. Each pulse samples both camera motion and disk
evolution. To render it with the hot spot map, run

```bash
sirius render --cpu -m Kerr -a 0.9 -w 128 -h 128 -s 1 --tile-size 16 \
  --sequence scripts/scenes/kerr-pulses.json --orbit-cache-mib 1 \
  --orbit-map-in renders/parts/hot.map -o 'renders/parts/pulse-{frame}.png'
python3 scripts/assemble-sequence.py 'renders/parts/pulse-{frame}.png' \
  --frames 0 96 --fps 24 -o renders/parts/pulse.png
```

Sirius averages linear RGB in double precision before display exposure,
bloom and grading. Consecutive identical poses keep their combined weight.
With the orbit cache enabled, shutter poses that share the frame centre's
geometry resolve together in one pass. For example, four azimuths at
4 spp use four traced rays per pixel on a cold map and reuse those events
for every pose. Pixels containing only fixed radiance or a stationary sky
need just one evaluation.

Without a map, or when distance, inclination, lens or velocity changes
within the shutter, Sirius renders poses separately. The extra accumulator
uses 24 bytes per pixel in the largest band. At 3840 × 2160 this takes
about 190 MiB for a global shutter or 15.8 MiB with 12 bands. The final
linear image still covers the whole frame. EXR records
the shutter and sampled poses in `siriusSequenceFrame`. Use TrueColor for
this mode. The physical disk clock is independent of playback fps.

## Highlight glow

The viewer and display outputs use Gaussian bloom. The filter reflects
light at image edges and preserves alpha. Use `--bloom` to adjust strength,
`--bloom-threshold` to select highlights or `--no-bloom` to turn off HDR
bloom. The optional film finish controls its own halation and bloom.
These effects change display pixels. Linear EXRs retain the original
radiance, so pre-existing transfer maps remain reusable. Display images
rendered with the earlier box filter will differ.

On CPU, `render.threadCount` or `SIRIUS_THREADS` also limits the workers
used for display processing and PNG compression. Set it to 1 for serial execution or 0 for
automatic selection. Small previews run on the caller. Bloom, tone
mapping and the optional film finish keep the same sample order and
grain pattern across worker counts.

PNG output now uses parallel lossless compression. For a given build,
worker count does not change the file bytes. When comparing against a
frame from the earlier encoder, compare decoded pixels because the PNG
filter and compressed data have changed. Existing and new RGBA frames
can be assembled together when their dimensions match.
