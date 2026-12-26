# Scene files

A `*.sirius.json` file describes one shot or one short film: spacetime, disk,
sky, camera, animation, look and output. Sirius reads it into the same
configuration and camera sequence it already renders, so a scene has no
separate renderer or physics.

```bash
sirius render --scene scripts/scenes/kerr-still.sirius.json -o renders/still.png
sirius render --scene scripts/scenes/kerr-hotspot.sirius.json -o 'renders/spot-{frame}.png'
```

```jsonc
{
  "format": "sirius-scene",
  "version": 1,
  "spacetime": {"metric": "Kerr", "spin": 0.9},
  "camera": {"position": {"radius_M": 30, "inclination_deg": 80}},
  "animation": {
    "fps": 24, "frames": 96,
    "tracks": {"camera.position.azimuth_deg": [[0, 0, "smooth"], [95, 60]]}
  }
}
```

## Rules

- `format` and `version` are required. Everything else is optional and starts
  from the version 1 defaults.
- JSON with `//` and `/* */` comments. Trailing commas are not accepted.
- Unknown and repeated fields are errors. An error names the field, the
  problem and an example.
- Lengths are in units of M, the black hole's gravitational radius GM/c².
  In spacetimes without a mass (Minkowski, de Sitter, Morris-Thorne,
  Alcubierre), 1 M is one coordinate length.
- Angles are in degrees, temperatures in kelvin, speeds in units of c.
- The scene replaces the configuration file and `SIRIUS_*` settings for
  everything it can describe. Backend, tile size and thread count stay with
  the machine. Command-line flags still override the scene, except that an
  animated track overrides the matching flag. `--mass` cannot be used with a
  scene, because scene lengths are already in M.
- Relative paths start at the scene file's folder. The command line also
  allows the current folder. Paths elsewhere are refused.

## Fields

| Field | Meaning (default) |
|---|---|
| `spacetime.metric` | Metric name (`Schwarzschild`) |
| `spacetime.spin`, `charge` | a/M and Q/M (0). Negative spin is a retrograde disk, Kerr only |
| `spacetime.lambda_per_M2` | Cosmological constant |
| `spacetime.throat_radius_M`, `wormhole_topology` | Morris-Thorne |
| `spacetime.warp_velocity_c`, `bubble_radius_M`, `bubble_sigma_per_M` | Alcubierre |
| `spacetime.mass_solar` | Mass in solar masses, for physical time only |
| `disk` | `null` removes the disk |
| `disk.model` | `novikov-thorne-1` or `shakura-sunyaev-1` |
| `disk.outer_radius_M` | Above 11, below 200 (20) |
| `disk.peak_temperature_K` | Temperature at 1.5 times the inner edge (50000) |
| `disk.doppler_beaming` | `false` is an artistic choice (`true`) |
| `disk.atmosphere` | `h_over_r`, `h_power`, `tau_midplane`, `samples`, `turbulence` |
| `disk.spots[]` | `radius_M`, `radial_sigma_M`, `azimuth_sigma_deg`, `azimuth_deg`, `temperature_ratio`, `orbit` (`rigid` or `keplerian`), `epoch_M`, `envelope` |
| `disk.rings[]` | `radius_M`, `temperature_ratio` keys `[time_M, ratio, curve]` |
| `sky.gain`, `sky.rotation_deg` | Brightness and `yaw`, `pitch`, `roll` |
| `sky.opposite` | `gain`, `rotation_deg` for a two-sheet wormhole |
| `sky.stars` | Synthetic point catalogue: `count`, `seed`, `min_distance_pc`, `max_distance_pc`, `brightness_scale` |
| `sky.file` | Equirectangular image, twice as wide as high: PNG, JPEG, HDR or EXR. Excludes `sky.stars` |
| `camera.position` | `radius_M` (50), `inclination_deg` (80), `azimuth_deg` (0) |
| `camera.roll_deg`, `camera.velocity_c` | Film roll; `right`, `up`, `forward` speeds |
| `camera.lens` | `type`, `fov_deg`, and for `ThinLens` `focal_length_mm`, `f_number`, `focus_distance_M` |
| `camera.shutter` | `angle_deg` with `samples` or `profile`; `readout_frames` with `bands` |
| `look` | `color_mode`, `exposure`, `contrast`, `saturation`, `tonemapper`, `bloom` (`null` is off), `film` |
| `output` | `size` ([1280, 720]), `samples` (16), `path`, `ray_bundles` |

`objects` and `lights` are reserved and refused.

The disk models and lensing are physical models within the limits in
[SPECIFICATION.md](SPECIFICATION.md). The thin disk is an approximation. Hot
spots, rings, sky gain and everything under `look` are artistic controls.

## Time

`animation.time_M_per_second` is the one clock for hot spots, rings and
orbits: each frame advances it by that value divided by `fps`. Changing `fps`
therefore never changes how fast the disk moves per second. Frame numbers in
`frames` and `tracks` are still frames, so to keep the same duration and
camera pace, scale them with `fps`.

It is required when the disk has spots or rings. With `spacetime.mass_solar`,
`"real"` makes one second of film one second of physical time, using
GM☉/c³ = 4.925490947 µs. For 10⁸ solar masses one M lasts about 493 s, so a
film normally sets a faster number. The mass does not set the disk
temperature.

A shot may give its own `time_M_per_second`, as a time-lapse.

## Animation

Give `frames` and `tracks`, or `shots`. A key is `[frame, value]` or
`[frame, value, curve]`, with the curves described in
[SEQUENCES.md](SEQUENCES.md). Tracks are named by field:

- `camera.position.radius_M`, `inclination_deg`, `azimuth_deg`;
  `camera.roll_deg`; `camera.velocity_c.right`, `up`, `forward`
- `camera.lens.fov_deg`, `focal_length_mm`, `f_number`, `focus_distance_M`
- `camera.shutter.angle_deg`, `samples`, `readout_frames`, `bands`
- `disk.peak_temperature_K`; `disk.atmosphere.h_over_r`, `h_power`,
  `tau_midplane`
- `sky.gain`; `sky.rotation_deg.yaw`, `pitch`, `roll`; the same under
  `sky.opposite`
- `look.exposure`, `contrast`, `saturation`, `bloom.intensity`,
  `bloom.threshold`, `film.grain`, `film.halation`, `film.vignette`
- `output.samples`
- `clock.scene_frame`, `camera_frame`, `grade_frame`, `disk_frame`, for
  retiming

A shot has `name`, `frames`, `tracks`, and may `override`
`spacetime.spin` (not negative), `disk.outer_radius_M`, `disk.spots`,
`disk.rings`, `camera.lens.type` and `camera.shutter`. An empty list clears
spots or rings; a `null` shutter turns it off.

Animation, a shutter, spots or rings render numbered frames, so
`output.path` must then contain `{frame}`.

## Converting existing files

```bash
sirius render -m Kerr -a 0.9 --sequence scripts/scenes/timeline.json \
  --export-scene timeline.sirius.json
```

This writes the configuration, flags and sequence as a scene, and never
overwrites a file. Lengths are divided by the mass. A thin-lens f-number is
multiplied by it, which keeps the pupil the same size in M. The output path is
not copied. Sequence files keep their present meaning.
