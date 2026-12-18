#' Rotate or reflect a wind rose
#'
#' Turns every cell's wind directions by a fixed angle, optionally mirroring them east-west
#' first, while keeping each cell's wind strength. Comparing a model run on the real rose with
#' runs on rotated or reflected roses is a null test for wind direction: rotated wind has the
#' same strengths, spatial pattern of strength, and directional variability as the real wind,
#' but blows the wrong way. Where [null_rose()] removes wind structure, `rotate_rose()` moves it.
#'
#' @param rose A `wind_rose`.
#' @param degrees Angle, in degrees clockwise, to rotate the direction the wind blows toward. Any
#'    finite number; 90 turns a westerly (blowing east) into a northerly (blowing south).
#' @param reflect If `TRUE`, mirror wind directions across the north-south axis (swapping east
#'    and west) before rotating. A reflected rose with `degrees = 180` is mirrored across the
#'    east-west axis instead.
#' @return A `wind_rose` on the same grid as `rose`, with the same `trans` and `n_steps` (the
#'    result summarizes the same time steps, turned) and with `NA` in the same cells. Each
#'    cell's magnitude, its time-mean transformed wind speed (see [null_rose()]), is unchanged.
#'
#' @details
#' A rose stores conductance toward each of a cell's eight neighbors. On a longitude/latitude
#' grid the bearings to these neighbors are not 45 degrees apart: away from the equator the
#' diagonal neighbors lie closer to north and south. So permuting the rose's layers (moving
#' conductance from each neighbor to the one 45 degrees around) is not a true rotation, and
#' distorts directions increasingly with latitude. Instead, in each cell, `rotate_rose()`
#' converts each neighbor's conductance to the wind flow that produced it, treats that flow as
#' wind blowing toward the neighbor's true bearing, turns the bearing, and splits the flow
#' between the two neighbors whose bearings bracket the new direction, linearly in angle, as
#' [wind_rose()] does for each wind. The flows are then converted back to conductances.
#'
#' This is an approximation. Each neighbor's conductance summarizes winds from a range of
#' directions, which the rotation concentrates on the neighbor's bearing before splitting it
#' again, so the result is a slightly smoothed version of the rose that rotated winds would
#' give. Reflection alone (`degrees = 0`) is exact, since the bearings are symmetric east-west:
#' it swaps the conductances toward east and west neighbors. Exact rotation requires
#' rotating the wind vectors of each time step before building the rose (see Examples), which
#' needs the original wind data. Tested against such exact rotations of a month (January 1979)
#' of hourly CFSR winds over the United States and Europe, across the 15 rotations and
#' reflections in 45-degree steps other than the identity, the median error in each cell's net
#' wind direction (see [net_flow()]) was about 0.4 degrees (US) and 0.9 degrees (Europe),
#' against 2.6 and 5.1 degrees for permuting layers, and conductances correlated with the exact
#' ones at about 0.98, against 0.97 and 0.89 for permuting layers.
#'
#' The smoothing compounds, so always rotate the original rose rather than chaining rotations:
#' rotating by 90 and then by 270 degrees doesn't recover the original rose exactly (in the test
#' above, conductances correlated with the original at 0.88).
#'
#' @seealso [null_rose()] for roses with direction or strength removed rather than moved;
#'    [net_flow()] for each cell's net wind direction.
#' @examples
#' rose <- windscape_example("wind_rose")
#'
#' # wind turned 90 degrees clockwise: westerlies become northerlies
#' rot <- rotate_rose(rose, 90)
#'
#' # the full set of rotations and reflections in 45-degree steps, for a direction null test
#' nulls <- c(lapply(seq(45, 315, 45), function(a) rotate_rose(rose, a)),
#'            lapply(seq(0, 315, 45), function(a) rotate_rose(rose, a, reflect = TRUE)))
#'
#' # exact rotation from the wind data: turn each time step's (u, v) clockwise, then build the rose
#' series <- windscape_example("wind_series")
#' n <- series@n_steps
#' u <- series[[1:n]]
#' v <- series[[n + 1:n]]
#' a <- 90 * pi / 180
#' exact <- wind_rose(wind_series(c(u * cos(a) + v * sin(a), v * cos(a) - u * sin(a))))
#' @export
rotate_rose <- function(rose, degrees = 0, reflect = FALSE){
      if(!inherits(rose, "wind_rose")) stop("`rose` must be a wind_rose", call. = FALSE)
      check_grid(rose)
      if(!(is.numeric(degrees) && length(degrees) == 1 && is.finite(degrees)))
            stop("`degrees` must be a single finite number", call. = FALSE)
      if(!(is.logical(reflect) && length(reflect) == 1 && !is.na(reflect)))
            stop("`reflect` must be TRUE or FALSE", call. = FALSE)

      v <- terra::values(as(rose, "SpatRaster"))
      nr <- terra::nrow(rose)
      nc <- terra::ncol(rose)
      geo <- neighbor_geometry(terra::yFromRow(rose, seq_len(nr)), mean(terra::res(rose)))
      lay <- c(6:8, 1:5) # N..NW -> rose layer order

      out <- matrix(NA_real_, nrow(v), 8)
      for(i in seq_len(nr)){
            d <- geo$nd[i, lay]
            m <- rotation_matrix(geo$nb[i, 1:8], degrees, reflect)[lay, lay]
            # conductance -> flow, rotate, flow -> conductance
            m <- m * outer(d, 1 / d)
            idx <- (i - 1) * nc + seq_len(nc)
            out[idx, ] <- v[idx, , drop = FALSE] %*% m
      }

      r <- terra::rast(as(rose, "SpatRaster"), nlyrs = 8)
      terra::values(r) <- out
      as_wind_rose(r, trans = rose@trans, n_steps = rose@n_steps)
}


# Internal helpers ---------------------

# 8 x 8 matrix moving wind flow between neighbors for one cell: row k gives the shares of the
# flow toward neighbor k that go to each neighbor after mirroring (if `reflect`) and rotating
# its bearing clockwise by `degrees`. `b` holds the bearings to the neighbors in order N, NE,
# ..., NW (increasing), as in neighbor_geometry(). Each flow is split between the two
# neighbors whose bearings bracket its new direction, linearly in angle.
rotation_matrix <- function(b, degrees, reflect){
      a <- ((if(reflect) -b else b) + degrees) %% 360
      a[a < b[1]] <- a[a < b[1]] + 360
      bx <- c(b, b[1] + 360)
      j <- findInterval(a, bx, rightmost.closed = TRUE)
      j <- pmin(pmax(j, 1L), 8L)
      wt <- (a - bx[j]) / (bx[j + 1] - bx[j])
      hi <- j %% 8 + 1
      m <- matrix(0, 8, 8)
      m[cbind(1:8, j)] <- 1 - wt
      m[cbind(1:8, hi)] <- m[cbind(1:8, hi)] + wt
      m
}
