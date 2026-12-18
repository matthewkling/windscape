#' Null wind roses
#'
#' Builds a reference rose on the same grid as `rose`, with wind direction, wind strength, or both
#' replaced by spatially uniform or directionless versions. Running a model on a null rose shows
#' what the model does without the wind's structure: the effects of the domain's shape and
#' edges, source locations, and grid geometry. Dividing a model's output by the same output
#' under a null isolates the wind's contribution. Null roses can also be added to a real rose,
#' to model isotropic movement alongside wind drift (see Details). To move the wind's
#' directional structure rather than remove it, as in a direction null test, see [rotate_rose()].
#'
#' @param rose A `wind_rose`.
#' @param direction `"isotropic"` (the default) to spread conductance evenly over all directions
#'    in every cell, or `"observed"` to keep each cell's mix of directions from `rose`. The
#'    observed mix is conductance-weighted: directions with faster (more strongly transformed)
#'    winds count for more, as they do in `rose`. A mix weighted only by how often the wind
#'    blows from each direction comes instead from building a rose with `trans = 0` (see
#'    [wind_rose()]). Cells where `rose` has no conductance in any direction (calm at every time
#'    step) have no observed direction, and are isotropic in the result.
#' @param magnitude `"uniform"` (the default) to give every cell the same wind strength, or
#'    `"observed"` to keep each cell's strength from `rose`. Strength is the cell's time-mean
#'    transformed wind speed, with calm time steps counting as zero, which `wind_rose()` records
#'    exactly in a rose's conductances. The uniform strength is the area-weighted mean of this
#'    over all non-`NA` cells of `rose`, unless `speed` or `diffusivity` is given. `direction`
#'    and `magnitude` can't both be `"observed"`, which would return `rose` itself.
#' @param speed Optional uniform strength to use in place of the mean, as a time-mean
#'    transformed wind speed: in m/s for a rose built from wind speeds in m/s with `trans = 1`,
#'    and in the units of the transformed speeds otherwise. Requires `magnitude = "uniform"`.
#' @param diffusivity Optional alternative to `speed` for an isotropic rose: the diffusivity
#'    (m^2/s) of a [random_walk()] on the result, identical in every cell and in every direction.
#'    The rate a walk spreads material depends on hop length as well as conductance, so the
#'    conductance giving a target diffusivity varies with cell size and latitude; this is
#'    computed for each cell, allowing for the latitude correction that `random_walk()` applies
#'    by default (with `latitude_correction = FALSE` the walk's spread is not isotropic). Treats
#'    conductances as rates per hour, as they are for a rose built with `trans = 1` from wind
#'    speeds in m/s. Requires `direction = "isotropic"` and `magnitude = "uniform"`.
#' @return A `wind_rose` on the same grid as `rose`, with the same `trans` and with `NA` in the
#'    same cells. Its `n_steps` is `NA`, since it summarizes no time steps, so it can't be passed
#'    to [combine_roses()].
#'
#' @details
#' Direction and magnitude can each be kept or replaced, giving four roses: the full null
#' (both replaced, the default), `magnitude = "observed"` (wind strength only),
#' `direction = "observed"` (wind direction only), and `rose` itself. Comparing model outputs
#' across them separates the effects of the two. For example, with residence times from
#' `random_walk()`, the ratio of the strength-only map to the full null shows accumulation where
#' winds slow down, the ratio of the direction-only map to the full null shows accumulation where
#' winds converge, and `(real * null) / (strength only * direction only)` shows the interaction
#' of the two.
#'
#' Normalization works best for residence and deposition, which are nearly uniform under the
#' full null away from domain edges and sources. It isn't suited to net flux, which is near zero
#' under an isotropic null with widespread sources, so ratios to it are unstable. Edge effects
#' only partly cancel in ratios: on a real rose, material drifts out of the domain downwind,
#' while under the null it diffuses out symmetrically. So a buffer around the study area, a few
#' decay lengths wide (see [rw_exit_prob()]), is still advisable.
#'
#' A null rose can also be added to a real rose, `rose + null_rose(rose, diffusivity = D)`, to
#' model material that drifts with the wind and also moves isotropically at the same time, such
#' as insects flying actively while carried by wind. The same sum can represent turbulent spread
#' at scales finer than the grid (eddy diffusivity), but the random walk already spreads material
#' at roughly half the wind speed times the cell size, which at the resolution of most
#' reanalyses is as large as typical horizontal turbulent diffusivities, so adding turbulence
#' there largely double counts. A weighted sum, `rose * p + null_rose(rose, diffusivity = D) *
#' (1 - p)`, approximates material that alternates between being carried aloft (a fraction `p`
#' of the time) and moving on its own, when it switches often relative to the time it takes to
#' cross a cell. Summed roses apply to random walks only. In least-cost models, a path that can
#' switch freely between modes takes the faster one on each edge, which corresponds to the
#' larger of the two conductances, not their sum.
#'
#' With least-cost models, a null rose with `direction = "isotropic"` gives wind-free travel
#' times, e.g. `pairwise_least_cost(null_rose(rose), sites)`. As a distance control in
#' [mantel_test()], these share the small distortions of the eight-neighbor grid (up to about
#' 8% longer than straight-line distance at angles between neighbors) that wind-based travel
#' times have, which geographic distance doesn't.
#'
#' The isotropic directional split matches what [wind_rose()] gives for wind blowing equally
#' often from every direction: each neighbor's share is half the angle between the bearings to
#' the neighbors on either side of it, divided by 360 degrees. The bearings, and so the shares,
#' vary slightly with latitude.
#'
#' @seealso [rotate_rose()] for rotated or reflected roses; [random_walk()], [wind_rose()]
#' @examples
#' rose <- windscape_example("wind_rose")
#'
#' # full null: isotropic, with the rose's area-weighted mean wind strength
#' null <- null_rose(rose)
#'
#' # residence of material released everywhere, normalized by the null
#' src <- terra::init(rose[[1]], 1)
#' real <- random_walk(rose, src, mode = "stream", half_life = 12)
#' ref <- random_walk(null, src, mode = "stream", half_life = 12)
#' normalized <- real$residence / ref$residence
#'
#' # the four roses of the direction x magnitude decomposition
#' strength_only <- null_rose(rose, magnitude = "observed")
#' direction_only <- null_rose(rose, direction = "observed")
#'
#' # wind drift plus isotropic movement with a diffusivity of 1000 m^2/s
#' combined <- rose + null_rose(rose, diffusivity = 1000)
#' @export
null_rose <- function(rose, direction = c("isotropic", "observed"),
                      magnitude = c("uniform", "observed"), speed = NULL, diffusivity = NULL){
      if(!inherits(rose, "wind_rose")) stop("`rose` must be a wind_rose", call. = FALSE)
      check_grid(rose)
      direction <- match.arg(direction)
      magnitude <- match.arg(magnitude)
      if(direction == "observed" && magnitude == "observed")
            stop("`direction` and `magnitude` can't both be \"observed\"; that is `rose` itself",
                 call. = FALSE)
      if(!is.null(speed) && !is.null(diffusivity))
            stop("give at most one of `speed` and `diffusivity`", call. = FALSE)
      for(arg in c("speed", "diffusivity")){
            val <- get(arg)
            if(is.null(val)) next
            if(!(is.numeric(val) && length(val) == 1 && is.finite(val) && val >= 0))
                  stop("`", arg, "` must be a single non-negative number", call. = FALSE)
            if(magnitude == "observed")
                  stop("`", arg, "` sets a uniform magnitude, so it requires ",
                       "`magnitude = \"uniform\"`", call. = FALSE)
      }
      if(!is.null(diffusivity) && direction == "observed")
            stop("`diffusivity` requires `direction = \"isotropic\"`", call. = FALSE)

      v <- terra::values(as(rose, "SpatRaster"))
      valid <- stats::complete.cases(v)
      d <- rose_neighbor_distances(rose)
      mag <- rose_magnitude(v, d)

      # isotropic conductance per unit magnitude (m/s of transformed speed)
      iso <- 3600 * rose_isotropic_shares(rose) / d

      if(!is.null(diffusivity)){
            out <- null_diffusivity(rose, iso, diffusivity)
      }else if(magnitude == "observed"){
            out <- iso * mag
      }else{
            m <- if(is.null(speed)) mean_magnitude(rose, mag, valid) else speed
            if(direction == "isotropic"){
                  out <- iso * m
            }else{
                  out <- v * (m / mag)
                  calm <- valid & mag == 0
                  out[calm, ] <- iso[calm, , drop = FALSE] * m
            }
      }
      out[!valid, ] <- NA

      r <- terra::rast(as(rose, "SpatRaster"), nlyrs = 8)
      terra::values(r) <- out
      as_wind_rose(r, trans = rose@trans, n_steps = NA_real_)
}


# Internal helpers ---------------------

# Geodesic distances (m) from each cell to its 8 neighbors, as an ncell x 8 matrix in rose
# layer order, using the geometry of wind_rose().
rose_neighbor_distances <- function(rose){
      nr <- terra::nrow(rose)
      geo <- neighbor_geometry(terra::yFromRow(rose, seq_len(nr)), mean(terra::res(rose)))
      row <- rep(seq_len(nr), each = terra::ncol(rose))
      geo$nd[row, c(6:8, 1:5), drop = FALSE]
}

# Each cell's time-mean transformed wind speed (m/s for trans = 1), recovered exactly from its
# conductances `v` and neighbor distances `d` (m): at each non-calm time step, wind_rose() splits
# the transformed speed between neighbors in shares summing to 1, and divides each part by the
# distance to its neighbor (with speed converted to m/h).
rose_magnitude <- function(v, d){
      rowSums(v * d) / 3600
}

# Area-weighted mean of per-cell magnitudes `mag` over valid cells.
mean_magnitude <- function(rose, mag, valid){
      area <- terra::values(rw_cell_area(rose))[, 1]
      sum(mag[valid] * area[valid]) / sum(area[valid])
}

# Share of conductance toward each neighbor for wind blowing equally often from every direction,
# as an ncell x 8 matrix in rose layer order. wind_rose() splits each wind between the two
# neighbors whose bearings bracket it, linearly in angle, so a neighbor receives half of each
# of the two arcs adjoining its bearing: (gap_left + gap_right) / 720.
rose_isotropic_shares <- function(rose){
      nr <- terra::nrow(rose)
      geo <- neighbor_geometry(terra::yFromRow(rose, seq_len(nr)), mean(terra::res(rose)))
      b <- geo$nb[, 1:8, drop = FALSE] # N, NE, ..., NW
      ext <- cbind(b[, 8] - 360, b, b[, 1] + 360)
      shares <- (ext[, 3:10, drop = FALSE] - ext[, 1:8, drop = FALSE]) / 720
      row <- rep(seq_len(nr), each = terra::ncol(rose))
      shares[row, c(6:8, 1:5), drop = FALSE]
}

# Diffusion tensor of a continuous-time random walk on a rose, in m^2/s, treating conductances
# as rates per hour: D = 0.5 * sum_k c_k d_k d_k^T over neighbors k with displacements d_k.
# `v` is an ncell x 8 conductance matrix in rose layer order. With `latitude_correction`, the
# tensor is for the rose as random_walk() corrects it. Returns an ncell x 3 matrix with columns
# xx (east-west), xy, and yy (north-south).
rw_diffusion_tensor <- function(rose, v, latitude_correction = TRUE){
      r <- terra::rast(as(rose, "SpatRaster"), nlyrs = 8)
      terra::values(r) <- v
      r <- as_wind_rose(r, trans = 1)
      if(latitude_correction) r <- rw_latitude_correction(r)
      c <- terra::values(as(r, "SpatRaster"))
      D <- rw_cell_displacements(rose)
      k <- 0.5 * 1e6 / 3600 # km^2/h -> m^2/s
      cbind(xx = k * rowSums(c * D$dx^2),
            xy = k * rowSums(c * D$dx * D$dy),
            yy = k * rowSums(c * D$dy^2))
}

# Isotropic conductances giving diffusivity `target` (m^2/s) along both axes in every cell,
# after random_walk()'s latitude correction. The isotropic split (`iso`, per unit magnitude)
# spreads slightly unequally east-west and north-south, so it is scaled to give `target` along
# its faster axis, and the other axis is topped up with conductance toward its two opposite
# neighbors (W and E, or S and N), which leaves drift unchanged. Everything here is linear in
# conductance, including the latitude correction, so each piece is computed per unit and scaled.
null_diffusivity <- function(rose, iso, target){
      n <- nrow(iso)
      unit <- function(cols){
            u <- matrix(0, n, 8)
            u[, cols] <- 1
            rw_diffusion_tensor(rose, u)
      }
      Ti <- rw_diffusion_tensor(rose, iso)
      Tew <- unit(c(2, 6))
      Tns <- unit(c(4, 8))
      s <- target / pmax(Ti[, "xx"], Ti[, "yy"])
      ew <- (target - s * Ti[, "xx"]) / Tew[, "xx"]
      ns <- (target - s * Ti[, "yy"]) / Tns[, "yy"]
      out <- iso * s
      out[, c(2, 6)] <- out[, c(2, 6)] + pmax(ew, 0)
      out[, c(4, 8)] <- out[, c(4, 8)] + pmax(ns, 0)
      out
}
