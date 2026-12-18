# Null wind roses

Builds a reference rose on the same grid as `rose`, with wind direction,
wind strength, or both replaced by spatially uniform or directionless
versions. Running a model on a null rose shows what the model does
without the wind's structure: the effects of the domain's shape and
edges, source locations, and grid geometry. Dividing a model's output by
the same output under a null isolates the wind's contribution. Null
roses can also be added to a real rose, to model isotropic movement
alongside wind drift (see Details). To move the wind's directional
structure rather than remove it, as in a direction null test, see
[`rotate_rose()`](https://matthewkling.github.io/windscape/reference/rotate_rose.md).

## Usage

``` r
null_rose(
  rose,
  direction = c("isotropic", "observed"),
  magnitude = c("uniform", "observed"),
  speed = NULL,
  diffusivity = NULL
)
```

## Arguments

- rose:

  A `wind_rose`.

- direction:

  `"isotropic"` (the default) to spread conductance evenly over all
  directions in every cell, or `"observed"` to keep each cell's mix of
  directions from `rose`. The observed mix is conductance-weighted:
  directions with faster (more strongly transformed) winds count for
  more, as they do in `rose`. A mix weighted only by how often the wind
  blows from each direction comes instead from building a rose with
  `trans = 0` (see
  [`wind_rose()`](https://matthewkling.github.io/windscape/reference/wind_rose.md)).
  Cells where `rose` has no conductance in any direction (calm at every
  time step) have no observed direction, and are isotropic in the
  result.

- magnitude:

  `"uniform"` (the default) to give every cell the same wind strength,
  or `"observed"` to keep each cell's strength from `rose`. Strength is
  the cell's time-mean transformed wind speed, with calm time steps
  counting as zero, which
  [`wind_rose()`](https://matthewkling.github.io/windscape/reference/wind_rose.md)
  records exactly in a rose's conductances. The uniform strength is the
  area-weighted mean of this over all non-`NA` cells of `rose`, unless
  `speed` or `diffusivity` is given. `direction` and `magnitude` can't
  both be `"observed"`, which would return `rose` itself.

- speed:

  Optional uniform strength to use in place of the mean, as a time-mean
  transformed wind speed: in m/s for a rose built from wind speeds in
  m/s with `trans = 1`, and in the units of the transformed speeds
  otherwise. Requires `magnitude = "uniform"`.

- diffusivity:

  Optional alternative to `speed` for an isotropic rose: the diffusivity
  (m^2/s) of a
  [`random_walk()`](https://matthewkling.github.io/windscape/reference/random_walk.md)
  on the result, identical in every cell and in every direction. The
  rate a walk spreads material depends on hop length as well as
  conductance, so the conductance giving a target diffusivity varies
  with cell size and latitude; this is computed for each cell, allowing
  for the latitude correction that
  [`random_walk()`](https://matthewkling.github.io/windscape/reference/random_walk.md)
  applies by default (with `latitude_correction = FALSE` the walk's
  spread is not isotropic). Treats conductances as rates per hour, as
  they are for a rose built with `trans = 1` from wind speeds in m/s.
  Requires `direction = "isotropic"` and `magnitude = "uniform"`.

## Value

A `wind_rose` on the same grid as `rose`, with the same `trans` and with
`NA` in the same cells. Its `n_steps` is `NA`, since it summarizes no
time steps, so it can't be passed to
[`combine_roses()`](https://matthewkling.github.io/windscape/reference/combine_roses.md).

## Details

Direction and magnitude can each be kept or replaced, giving four roses:
the full null (both replaced, the default), `magnitude = "observed"`
(wind strength only), `direction = "observed"` (wind direction only),
and `rose` itself. Comparing model outputs across them separates the
effects of the two. For example, with residence times from
[`random_walk()`](https://matthewkling.github.io/windscape/reference/random_walk.md),
the ratio of the strength-only map to the full null shows accumulation
where winds slow down, the ratio of the direction-only map to the full
null shows accumulation where winds converge, and
`(real * null) / (strength only * direction only)` shows the interaction
of the two.

Normalization works best for residence and deposition, which are nearly
uniform under the full null away from domain edges and sources. It isn't
suited to net flux, which is near zero under an isotropic null with
widespread sources, so ratios to it are unstable. Edge effects only
partly cancel in ratios: on a real rose, material drifts out of the
domain downwind, while under the null it diffuses out symmetrically. So
a buffer around the study area, a few decay lengths wide (see
[`rw_exit_prob()`](https://matthewkling.github.io/windscape/reference/rw_exit_prob.md)),
is still advisable.

A null rose can also be added to a real rose,
`rose + null_rose(rose, diffusivity = D)`, to model material that drifts
with the wind and also moves isotropically at the same time, such as
insects flying actively while carried by wind. The same sum can
represent turbulent spread at scales finer than the grid (eddy
diffusivity), but the random walk already spreads material at roughly
half the wind speed times the cell size, which at the resolution of most
reanalyses is as large as typical horizontal turbulent diffusivities, so
adding turbulence there largely double counts. A weighted sum,
`rose * p + null_rose(rose, diffusivity = D) * (1 - p)`, approximates
material that alternates between being carried aloft (a fraction `p` of
the time) and moving on its own, when it switches often relative to the
time it takes to cross a cell. Summed roses apply to random walks only.
In least-cost models, a path that can switch freely between modes takes
the faster one on each edge, which corresponds to the larger of the two
conductances, not their sum.

With least-cost models, a null rose with `direction = "isotropic"` gives
wind-free travel times, e.g.
`pairwise_least_cost(null_rose(rose), sites)`. As a distance control in
[`mantel_test()`](https://matthewkling.github.io/windscape/reference/mantel_test.md),
these share the small distortions of the eight-neighbor grid (up to
about 8% longer than straight-line distance at angles between neighbors)
that wind-based travel times have, which geographic distance doesn't.

The isotropic directional split matches what
[`wind_rose()`](https://matthewkling.github.io/windscape/reference/wind_rose.md)
gives for wind blowing equally often from every direction: each
neighbor's share is half the angle between the bearings to the neighbors
on either side of it, divided by 360 degrees. The bearings, and so the
shares, vary slightly with latitude.

## See also

[`rotate_rose()`](https://matthewkling.github.io/windscape/reference/rotate_rose.md)
for rotated or reflected roses;
[`random_walk()`](https://matthewkling.github.io/windscape/reference/random_walk.md),
[`wind_rose()`](https://matthewkling.github.io/windscape/reference/wind_rose.md)

## Examples

``` r
rose <- windscape_example("wind_rose")

# full null: isotropic, with the rose's area-weighted mean wind strength
null <- null_rose(rose)

# residence of material released everywhere, normalized by the null
src <- terra::init(rose[[1]], 1)
real <- random_walk(rose, src, mode = "stream", half_life = 12)
#>  iteration timestep: ~0.935
#>  decay per step (lambda): ~0.0512
#> (timestep and half_life are in hours IF trans == 1 and wind_field units are m/s)
#>  fraction of released mass lost across domain edges: 0.0524
ref <- random_walk(null, src, mode = "stream", half_life = 12)
#>  iteration timestep: ~1.67
#>  decay per step (lambda): ~0.0878
#> (timestep and half_life are in hours IF trans == 1 and wind_field units are m/s)
#>  fraction of released mass lost across domain edges: 0.0587
normalized <- real$residence / ref$residence

# the four roses of the direction x magnitude decomposition
strength_only <- null_rose(rose, magnitude = "observed")
direction_only <- null_rose(rose, direction = "observed")

# wind drift plus isotropic movement with a diffusivity of 1000 m^2/s
combined <- rose + null_rose(rose, diffusivity = 1000)
```
