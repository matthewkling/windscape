# Synthetic wind roses for tests. All are built with rose(), so they share the package's
# conductance geometry; no downloaded wind data are needed.

# Rose from a function giving u and v time series for a cell at (x, y).
build_rose <- function(nr, nc, uv_fun, xmin = -100, ymin = 30, res = 1,
                       crs = "EPSG:4326", lat_fixed = NULL, n_steps = 50){
      g <- terra::rast(nrows = nr, ncols = nc, xmin = xmin, xmax = xmin + nc * res,
                       ymin = ymin, ymax = ymin + nr * res, crs = crs)
      xy <- terra::crds(g)
      vals <- t(apply(xy, 1, function(p){
            uv <- uv_fun(p[1], p[2])
            lat <- if(is.null(lat_fixed)) p[2] else lat_fixed
            rose(c(lat, res, uv$u, uv$v))
      }))
      r <- terra::rast(g, nlyrs = 8)
      terra::values(r) <- vals
      as_wind_rose(r, trans = 1, n_steps = n_steps)
}

# Spatially varying, noisy lon/lat rose: westerlies strengthening northward.
noisy_rose <- function(nr = 12, nc = 15, seed = 1){
      set.seed(seed)
      build_rose(nr, nc, function(x, y){
            list(u = 3 + 0.1 * (y - 30) + stats::rnorm(50, 0, 4),
                 v = sin(x / 5) + stats::rnorm(50, 0, 4))
      })
}

# Global lon/lat rose on 10-degree cells, spanning all 360 degrees of longitude (60 S to 60 N),
# for wrapping across the east-west seam: noisy westerlies.
global_rose <- function(seed = 1){
      set.seed(seed)
      th <- stats::runif(50, 0, 2 * pi)
      build_rose(12, 36, function(x, y) list(u = 5 + 3 * sin(th), v = 3 * cos(th)),
                 xmin = -180, ymin = -60, res = 10)
}

# Spatially uniform rose on a planar (square-cell) grid. Directions are spread evenly
# around a mean wind (u, v), so the rose is smooth.
uniform_rose <- function(nr = 21, nc = 21, u = 0, v = 0, spread = 2){
      th <- (1:72 - 0.5) / 72 * 2 * pi
      build_rose(nr, nc, function(x, y) list(u = u + spread * sin(th), v = v + spread * cos(th)),
                 xmin = 0, ymin = 0, crs = "local", lat_fixed = 0)
}

# Run an expression silently (random_walk prints messages and a progress bar).
quietly <- function(expr){
      out <- NULL
      utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
      out
}

# Single-layer raster with given values at given cells, zero elsewhere.
point_raster <- function(rose, cells, values = 1){
      r <- terra::rast(rose, nlyrs = 1, vals = 0)
      r[cells] <- values
      r
}

# Mass-weighted mean row and column of a single-layer raster.
centroid <- function(r){
      v <- terra::values(r)[, 1]
      rc <- terra::rowColFromCell(r, seq_along(v))
      c(row = sum(rc[, 1] * v) / sum(v), col = sum(rc[, 2] * v) / sum(v))
}

vals <- function(x) terra::values(x)[, 1]
vals_all <- function(x) terra::values(x)

# Rose with wind of constant speed blowing evenly from many directions, in every cell.
many_direction_rose <- function(speed = 5, n = 3600, ...){
      th <- (seq_len(n) - 0.5) / n * 2 * pi
      build_rose(..., uv_fun = function(x, y) list(u = speed * sin(th), v = speed * cos(th)))
}

# u and v layers (uuvv order) on a small grid
uv_raster <- function(nr = 4, nc = 5, u = 5, v = 0, n_steps = 3, xmin = -100, ymin = 30,
                      xres = 1, yres = xres, crs = "EPSG:4326"){
      r <- terra::rast(nrows = nr, ncols = nc, xmin = xmin, xmax = xmin + nc * xres,
                       ymin = ymin, ymax = ymin + nr * yres, crs = crs, nlyrs = 2 * n_steps)
      terra::values(r) <- matrix(rep(c(rep(u, n_steps), rep(v, n_steps)), each = nr * nc), nr * nc)
      r
}

# Wind rose from a uv_raster(), via the full wind_series -> wind_rose pipeline.
uv_rose <- function(...) wind_rose(wind_series(uv_raster(...)), trans = 1)

# Conductance-free check of rose() geometry: geodesic distance (m) from a cell center at
# latitude `lat` to each of its 8 neighbors, in rose() layer order (SW, W, NW, N, NE, E, SE, S).
neighbor_distances <- function(lat, res = 1){
      dx <- c(-1, -1, -1, 0, 1, 1, 1, 0) * res
      dy <- c(-1, 0, 1, 1, 1, 0, -1, -1) * res
      geosphere::distGeo(c(0, lat), cbind(dx, lat + dy))
}

# rose() input vector for wind blowing toward compass bearing(s) `toward` at speed(s) `speed`.
rose_input <- function(lat, toward, speed = 5, res = 1){
      th <- toward * pi / 180
      c(lat, res, speed * sin(th), speed * cos(th))
}

# Independent reference for rose(): a plain-R, one-time-step-at-a-time version of the original
# per-cell algorithm (before the computation moved to rose_accumulate()). Same input and output
# as rose().
rose_reference <- function(x, trans = identity){
      lat <- x[1]
      res <- x[2]
      uv <- matrix(x[-(1:2)], ncol = 2)
      w <- trans(sqrt(uv[, 1]^2 + uv[, 2]^2))
      w[uv[, 1] == 0 & uv[, 2] == 0] <- 0   # calm steps have no direction
      dir <- atan2(uv[, 2], -uv[, 1]) * 180 / pi - 90
      dir[dir < -180] <- dir[dir < -180] + 360
      dir[dir < 0] <- dir[dir < 0] + 360
      dir[dir == 0] <- 360
      nc <- cbind(c(0, res, res, res, 0, -res, -res, -res),
                  pmax(pmin(c(res, res, 0, -res, -res, -res, 0, res) + lat, 90), -90))
      nb <- c(geosphere::bearingRhumb(c(0, lat), nc), 360)
      l <- numeric(9)
      for(i in seq_along(dir)){
            j <- max(which(dir[i] > nb))
            prop <- (dir[i] - nb[j]) / (nb[j + 1] - nb[j])
            l[j] <- l[j] + (1 - prop) * w[i]
            l[j + 1] <- l[j + 1] + prop * w[i]
      }
      l <- c(l[1] + l[9], l[2:8])
      l <- l * 3600 / geosphere::distGeo(c(0, lat), nc) / nrow(uv)
      l[c(6:8, 1:5)]
}
