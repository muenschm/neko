# Trip line around a body (`trip_hull`)

Wall-normal volume-force tripping along a line that runs around the cross-section
of a body at a fixed streamwise position, e.g. along the girth of a ship hull.
It generalises the trip line of Schlatter & Örlü (JFM 710, 2012,
doi:10.1017/jfm.2012.324), as ported from SIMSON/Nek5000 to Neko by A. Peplinski
for a flat plate, to curved walls.

## Files

| File | Content |
|---|---|
| `trip_hull.f90` | Module `trip_hull` with the type `trip_hull_t` (`init`, `apply`, `free`) |
| `jbc_trip.f90` | User file for the JBC: reads `case.trip_hull`, applies the trip as a fluid source term |
| `test_cyl.f90`, `test_cyl.case` | Test on the wall-mounted cylinder of `../cyl_boundary_layer` |
| `jbc_wmles_duprat.case`, `jbc_wmles_spalding.case` | JBC WMLES case templates with the trip (see below) |
| `nmsh_check.py` | Checks a `.nmsh`: zones with facet counts and positions, boundary faces without a zone (gaps, duplicated vertices), corner Jacobians (orientation, scaled Jacobian, ICEM's determinant 2x2x2) |

Build and run, e.g.

```
makeneko trip_hull.f90 jbc_trip.f90
mpirun -np <n> ./neko <case file>
```

The fluid must have a user source term: `"source_terms": [{"type": "user"}]`.

## Method

For every GLL point the module finds the nearest wall node of the given zones in a
band around the trip station and from it

- the wall distance `d` and the inward wall normal `n`,
- the streamwise distance `dx = x_a - x_trip` (`x_a` = streamwise coordinate),
- the normalised arc length `s` (0..1) of the foot point along the line.

The force is `F = f(s, t) * g(dx, d) * n` with

- the support `g = exp(-r) (1 - r)^2` for `r = (dx/length_x)^2 + (d/length_n)^2 < 1`
  (zero outside), as in the original;
- `f(s, t) = amplitude_steady * F_1(s) + amplitude_unsteady * [(1 - b) F_old(s) + b F_new(s)]`,
  where each `F_j(s) = sum_{l=1}^{N} sin(2 pi l s + phi_lj)` with random phases,
  `N = line length / length_s`, the time-dependent sets are redrawn every
  `time_interval` and blended with `b = 3p^2 - 2p^3`, `p` the phase within the
  interval (as in the original).

The random phases come from a fixed-seed generator advanced with the time
interval index, so all ranks and a restarted run produce the same force.

**Arc length.** `s` is parametrised by the polar angle around `centre` in the
cross-section plane, mapped to arc length with a table built from the wall
nodes. The wall nodes cover the whole band around the trip station, over which
the section can change (at a bow noticeably), so in each angle bin the radius is
fitted linearly in the streamwise distance and taken at the trip station, then
smoothed with two passes of a 1-2-1 filter. A plain mean over the band mixes
the sections and lengthens the line (JBC bow: 0.438 instead of 0.19). The log
reports the largest deviation from this fit; a large deviation means that a ray
hits the wall twice and gives a warning. Every ray from the centre must hit the wall only once (the section must be
star-shaped with respect to the centre). The cut of the angle is the ray from the
centre in the positive direction of the second cross-section axis (`+z` for a
streamwise `x` axis), i.e. through the open waterline of a double-body hull. For a
closed body (as in the test) the line is closed and the cut is crossed smoothly
because `F_j` is periodic in `s`.

**Amplitude.** As in the original, the modes are summed without normalisation, so
the r.m.s. of `F_j` is `sqrt(N/2)`. Changing `length_s` (hence `N`) changes the
effective amplitude; recalibrate the amplitude after changing it.

## Parameters (`case.trip_hull`)

All lengths and times in case units (the units of the mesh and of the time).

| Key | Meaning | Default |
|---|---|---|
| `zone_indices` | Labeled zones of the wall that carries the line (all zones of the hull) | required |
| `x_trip` | Streamwise position of the line | required |
| `length_x` | Streamwise half-length of the support | required |
| `length_n` | Wall-normal extent of the support | required |
| `length_s` | Length scale along the line; number of modes = line length / `length_s` | required |
| `time_interval` | Refresh interval of the time-dependent part | required |
| `amplitude_unsteady` | Amplitude of the time-dependent part | required |
| `amplitude_steady` | Amplitude of the steady part | 0 |
| `streamwise_axis` | `"x"`, `"y"` or `"z"`; the section plane is (y, z), (z, x) or (x, y) | `"x"` |
| `centre` | Centre of the girth parametrisation in the section plane, e.g. `[y, z]` | centre of the wall nodes' bounding box |
| `girth_bins` | Bins of the angle-to-arc-length table | 2048 |
| `seed` | Seed of the random generator (negative) | -32 |
| `check_output` | Check output at initialisation: `"csv"` (forced points), `"fld"` (full fields) or `"none"` | `"csv"` |
| `check_file_name` | Name of the check file | `trip_hull_check.csv` / `trip_hull_check.fld` |

The older key `"write_check_field": false` is still accepted and switches the
check output off.

## Starting values for the JBC

Trip station at x_FP ≈ 0.30 m (Liefvendahl & Johansson trip at 0.20–0.33 m; a
stimulator at 5 % L would be 0.35 m). With FP at x = 3.5 m in mesh coordinates
this is `x_trip = 3.20`. Laminar displacement thickness there (Blasius):
δ* ≈ 0.9 mm, so Schlatter & Örlü's values would be l_x = 4 δ* ≈ 3.6 mm,
l_n = δ* ≈ 0.9 mm, l_s = 1.7 δ* ≈ 1.5 mm, t_s = 4 δ*/U ≈ 3 ms. The meshes cannot
resolve that support (WRLES at the bow: streamwise elements ≈ 21 mm, girthwise
≈ 4–6.5 mm; final WMLES mesh at the trip: streamwise 5.9–6.7 mm, girthwise
3.1–5.8 mm, first element 6.7 mm; N = 7), so the trip is sized to the grid. In the
final WMLES mesh the support of the WMLES column spans ≈ 6.5 elements (≈ 45 GLL
planes) streamwise, keeps Schlatter & Örlü's ratio `length_x` = 4 `length_n`, and
the shortest girth mode (5 mm) covers at least 6 GLL spacings:

| Key | WRLES (m, s) | WMLES (m, s) | in L_pp, L_pp/V units (WRLES / WMLES) |
|---|---|---|---|
| `x_trip` | 3.20 | 3.20 | 0.457 |
| `length_x` | 0.010 | 0.020 | 1.43e-3 / 2.86e-3 |
| `length_n` | 0.001 | 0.005 | 1.43e-4 / 7.1e-4 |
| `length_s` | 0.003 | 0.005 | 4.3e-4 / 7.1e-4 |
| `time_interval` | 0.003 | 0.003 | 5.1e-4 |
| `centre` (y, z) | [0.0, 0.2] | [0.0, 0.2] | [0.0, 0.0286] |
| `amplitude_unsteady` | ≈ 10 (start, calibrate) | ≈ 10 (start, calibrate) | ≈ 50 |

Use the columns that match the units of the mesh and case. Only GLL points off the
wall are forced (see "What reaches the fluid" below), so `length_n` must cover
several of them:

| Off-wall GLL point (N = 7) | 1 | 2 | 3 | 4 |
|---|---|---|---|---|
| Fraction of the first element height | 6.4 % | 20.4 % | 39.5 % | 60.5 % |
| WMLES (first element 6.7 mm at the trip): wall distance | 0.43 mm | 1.37 mm | 2.66 mm | 4.07 mm |
| Weight `g` at `x_trip` for `length_n` = 5 mm | 0.98 | 0.79 | 0.39 | 0.06 |

In the WRLES mesh the first element is ≈ 0.36 mm high, so `length_n` = 1 mm covers
all its GLL points and more. In the WMLES mesh the trip then seeds resolved
fluctuations rather than modelling a physical stimulator (Liefvendahl & Johansson
also size their WMLES trip by grid cells).

The amplitude start value matches the effective r.m.s. of the ZPG set-up this is
derived from (`TDAMP = 0.01` in U²/δ* with 376 modes), but the support here is
larger and the Reynolds number different. Calibrate it: c_f should jump to its
turbulent level and the shape factor H should drop to ≈ 1.4–1.5 shortly behind the
trip, without a strong overshoot. Differences from the trip shape decay downstream;
by a flat-plate estimate the boundary layer reaches Re_θ ≈ 2000 at x_FP ≈ 1 m, well
ahead of the stern stations.

Set `zone_indices` to the zone(s) of the hull in your `.nmsh`, i.e. the same as the
hull's `no_slip` (or wall model) boundary condition.

## JBC case templates

`jbc_wmles_duprat.case` and `jbc_wmles_spalding.case` run the WMLES of the JBC
(double body, model scale, flow in −x) on `jbc_wmles_allhex.nmsh` (974 640
elements) in L_pp units: the mesh is scaled to L_pp = 1 (coordinates / 7 m,
about the origin, so FP at x = 0.5), the velocity is in V = 1.179 m/s, the time
in L_pp/V = 5.937 s and `Re` = 7.46e6. All trip values are those of the last
column above, converted from the WMLES column (lengths / 7, times / 5.937,
amplitude × L_pp/V² = 5.04).

They take over the set-up of the no-slip test run F5 on this mesh, in which `Re`
was ramped up to 7.46e6, and restart from its checkpoint: gradient-jump penalty
(0.8), `coupled_cg`/Jacobi for the velocity (tolerance 1e-5), GMRES with the
p-multigrid preconditioner `phmg` for the pressure (1e-4, projection 40),
`outflow+dong` at the outlet, target CFL 0.2, Vreman, λ₂ and vorticity at field
output, `end_time` 1000 with `job_timelimit` (runs are chained by restarts).
Changed against F5: the hull carries the wall model instead of `no_slip`, the
trip is added as a user source term, and checkpoints and fields are named
`ckpt_W1_<model>` and `field_W1_<model>`. The two files differ only in the wall
model of the hull:

- Duprat with the local pressure gradient, `filter_time` 0.034 (≈ 0.2 s ≈ 3–4 δ/V
  at the stern) and `start_time` 0: after the restart the filtered gradient
  starts from zero and enters over about one `filter_time`,
- Spalding (κ = 0.41, B = 5.2) as the equilibrium reference.

Both sample at GLL node 3. In this mesh the first element grows with the boundary
layer (7.5 mm at x_FP = 1 m, 17.5 mm midship, 23 mm at the stern, ≈ 0.33–0.38
δ₉₉), so node 3 (40 % of the first element) lies at 0.13–0.15 δ₉₉ along the whole
hull (y⁺ ≈ 130–350); node 5 would reach 0.3 δ₉₉.

Zones of `jbc_wmles_allhex.nmsh` (from `nmsh_check.py`, which also confirms that
the mesh is closed and conforming and all elements are right-handed): HULL 1,
OUTFLOW 2, INFLOW 3, sides 4 and 5, BOTTOM 6, TOP_NEW 7. The hull zone also
appears in `trip_hull.zone_indices` and `force_torque.zone_id`; the `comment`
entries name the zones, Neko ignores them. Before a run, set or check:

- `restart_file`: the templates use `output/last.chkp`, a link to the checkpoint
  to start from. Before the first run, link it to the F5 checkpoint
  (`ln -sfn <F5 checkpoint> output/last.chkp`, inside `output/`); a batch script
  that chains the runs moves the link to the newest checkpoint after each run.
- `job_timelimit` for the queue.
- The trip log should report a line length of about 0.19–0.20 (girth at the
  trip station from the hull geometry 1.342 m / 7 = 0.192; the table from the
  wall nodes gives ≈ 0.196 for wall nodes sampled on the hull geometry) and no
  warning about the girth table.
- `force_torque`: the pressure force is meaningful; the viscous part is computed
  from the resolved wall gradient, not from the wall-model stress.
- Pressure iterations and time step in the first steps: 3.6 % of the elements are
  strongly tapered (determinant 2x2x2 < 0.3, in the transition from the
  near-wall shell to the outer mesh).

Both files were run for 5 steps on the cylinder mesh with the zones mapped and
without the restart (CPU, 2 ranks). The Duprat case ran cleanly (with `phmg`,
gradient-jump penalty, Dong outflow, trip, λ₂ and vorticity). The Spalding case
stopped in the first step: at stagnation points of the uniform initial field the
wall-parallel velocity is zero, and the Spalding model of `feature/wmles` has no
guard for that (Duprat and Reichardt have one). The Newton solver then does not
converge, and on the CPU its log message is longer than `LOG_SIZE`, which ends
the run with "End of record"; on a GPU NaN results. After a restart from a
developed field an exactly zero wall-parallel velocity is unlikely, but the
Spalding template is only safe once that is fixed.

## Check output

At initialisation the module writes the forced points to `trip_hull_check.csv`
(gathered on rank 0, one line per point, independent of the number of ranks):

| Column | Content |
|---|---|
| `x`, `y`, `z` | Coordinates of the GLL point |
| `weight` | Support weight `g` (0..1) |
| `nx`, `ny`, `nz` | Inward unit wall normal (direction of the force) |
| `d` | Wall distance |
| `s` | Arc length along the line (0..1) |
| `f` | Forcing `F` of the newest time-dependent set (before the amplitude) |

Only the points with `r < 1` are written (in the cylinder test 1040 points,
166 kB). Points on element faces and edges appear several times, because Neko
stores the GLL points per element; the copies carry identical values. Check
before a production run that the forced band sits where intended and covers the
whole girth, that the normal points into the fluid, that `d` stays below
`length_n`, that `s` runs smoothly from 0 to 1 around the hull and that enough
points with `d > 0` are forced (next paragraph).

In ParaView: open the CSV file, apply "Table To Points" (X/Y/Z column = `x`,
`y`, `z`), then a Calculator with `nx*iHat + ny*jHat + nz*kHat`, then "Glyph"
(Glyph Type Arrow, Orientation Array = the Calculator result, Glyph Mode "All
Points", Scale Factor ≈ `length_n`) and colour by `s` or `f`. With Scale Array
"No scale array" all arrows have the same length; to see the actual strength,
use Scale Array = `weight`.

**What reaches the fluid.** Points on the wall (`d` = 0) are listed but have no
effect: the force acts along the wall normal, and the wall-normal velocity at the
wall nodes is set to zero by the boundary condition, by `no_slip` as well as by
the wall model (`wall_model_bc_t` removes the normal component there). Only the
points with `d > 0` force the flow. The support is an ellipse in
(dx, d): at a streamwise GLL plane at distance dx from `x_trip` it reaches up to
`d = length_n * sqrt(1 - (dx/length_x)^2)`, so the planes nearest `x_trip` reach
furthest from the wall. If `length_n` is only slightly larger than the distance
of the first off-wall GLL point, only some planes are forced off the wall and,
where that distance varies around the girth, only parts of the ring, with small
weights. `length_n` should therefore cover several off-wall GLL points (see the
JBC values above).

Example, cylinder test (coarse mesh, `length_n` = 0.01): the first off-wall GLL
points lie at d ≈ 0.008–0.0095. Of the four GLL planes in the support (y = 0.451,
0.467, 0.482, 0.514) only the two nearest `x_trip` = 0.5 reach that far (allowed
d < 0.0094 and 0.0096). They form a second, incomplete ring at r ≈ 0.058–0.0595
(≈ 100 of 168 positions per plane) with weights ≤ 0.036, against 0.68–0.78 at the
wall. That is enough for the geometry test, but such a trip would hardly act on
the flow.

With `"check_output": "fld"` the module instead writes the full fields to
`trip_hull_check0.f00000`:

| Field in the file | Content |
|---|---|
| pressure | support weight `g` |
| velocity | `g * n` (weighted inward wall normal) |
| temperature | arc length `s` (only where forced) |
| scalar 1 | forcing `F` of the newest time-dependent set (before the amplitude) |

Check files written before commit bf66c63 contain the same six fields as scalars
only (ParaView lists `s1` to `s6`): `s1` = weight `g`, `s2`, `s3`, `s4` = `g * n`
(x, y, z), `s5` = arc length `s`, `s6` = forcing `F`. In ParaView the vector
is obtained with a Calculator, `s2*iHat + s3*jHat + s4*kHat`.

This file holds the whole mesh and is about as large as a full field output with
two scalars (single precision, with coordinates: ≈ 85 GB for the 4.6 M-element
WMLES mesh, ≈ 140 GB for the 7.7 M-element WRLES mesh of the JBC). Use it only
for small test meshes.

The log section "Trip line around body" reports the number of wall nodes in the
band, the centre, the line length, the number of modes, the number of forced
points and the largest radius spread within an angle bin; a warning is given if
the spread suggests that a ray from the centre hits the wall twice (then move the
centre).

## Tests done

CPU build of `feature/wmles`, `test_cyl.case` (cylinder radius 0.05, zone 7,
streamwise axis `y`, line at mid height):

- line length 0.3110 vs. 2π · 0.05 = 0.3142 (linear elements),
- inward normal vs. radial direction: dot product ≥ 0.99993,
- `|s - angle/2π| ≤ 0.005`, wall distance of forced points ≤ `length_n`,
- 10 time steps with a refresh every 2 steps,
- identical results on 1, 3 and 4 ranks, also with the forced region spread over
  several ranks,
- CSV check output: 1040 points, identical (as a set) on 1 and 4 ranks, also for a
  wide band (`length_x` 0.45, 10080 points over all 4 ranks); unit normals,
  normal · radial ≥ 0.99993, `d` ≤ 0.0096 < `length_n`, `s` in 0.0002..0.9998.

CUDA build (double precision, NVIDIA RTX 4060, 4 ranks), same test:

- all `TEST` lines identical to the CPU build, including
  `TEST max |force| at t0: 1.0054E+01`, which checks the device path (on a GPU
  build `test_cyl` copies the force back from the device),
- 10 time steps with the trip as source term: same iteration counts as the CPU
  build in every step, final residuals agreeing to 6–8 digits.

HIP, OpenCL and Metal builds were not tested.

**Girth table at the JBC bow** (first LUMI-G test, 974 640 elements, 64 GCDs):
with the plain mean radius per bin the line length was 0.438 instead of 0.192
(617 instead of ≈ 270 modes). Reproduced with wall nodes sampled like GLL points
on the hull geometry in the band (0.333 with the old table); with the fitted
table 0.196 (2048 bins) and 0.195 (512 bins), largest deviation from the fit
3.5e-4 (no warning). The cylinder test is unchanged (line length 0.3110, all
`TEST` lines identical on 1 and 4 ranks).

## Differences to the flat-plate `trip.f90`

- Curved line around the body, force along the local wall normal, support in
  streamwise distance and wall distance instead of Cartesian coordinates.
- Uses the current Neko API (`dof%x%x`, coefficients via `neko_user_access`).
- Stores only the forced points (instead of full-size arrays per line), any number
  of modes, Fourier sums evaluated once per refresh on a table in `s`.
- One line per `trip_hull_t`; use several objects for several lines.
