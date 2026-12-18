vals_all <- function(x) terra::values(x)

# Rose with wind of constant speed blowing evenly from many directions, in every cell.
many_direction_rose <- function(speed = 5, n = 3600, ...){
      th <- (seq_len(n) - 0.5) / n * 2 * pi
      build_rose(..., uv_fun = function(x, y) list(u = speed * sin(th), v = speed * cos(th)))
}

test_that("isotropic construction matches wind_rose() for wind from every direction", {
      r <- many_direction_rose(nr = 6, nc = 4, ymin = 20, res = 5)
      expect_equal(vals_all(null_rose(r, magnitude = "observed")), vals_all(r), tolerance = 1e-5)
      expect_equal(vals_all(null_rose(r, speed = 5)), vals_all(r), tolerance = 1e-5)
      # constant speed, so keeping the observed directions changes nothing either
      expect_equal(vals_all(null_rose(r, direction = "observed")), vals_all(r), tolerance = 1e-5)
})

test_that("magnitude recovers the time-mean transformed speed, with calms counting as zero", {
      set.seed(2)
      u <- c(stats::rnorm(40, 3, 4), 0, 0, 0)
      v <- c(stats::rnorm(40, -1, 4), 0, 0, 0)
      s <- sqrt(u^2 + v^2)
      for(lat in c(0, 35, 62)){
            for(p in c(0, 1, 2)){
                  cond <- rose(c(lat, 0.5, u, v), trans = function(x) x^p)
                  d <- matrix(neighbor_distances(lat, 0.5), 1)
                  expect_equal(rose_magnitude(matrix(cond, 1), d), mean(ifelse(s > 0, s^p, 0)))
            }
      }
})

test_that("uniform magnitude is the area-weighted mean of the observed magnitudes", {
      r <- noisy_rose()
      d <- rose_neighbor_distances(r)
      mag <- rose_magnitude(terra::values(r), d)
      area <- vals(terra::cellSize(r[[1]], unit = "km"))
      m <- sum(mag * area) / sum(area)
      for(dir in c("isotropic", "observed")){
            n <- null_rose(r, direction = dir)
            expect_equal(rose_magnitude(terra::values(n), d), rep(m, terra::ncell(r)))
      }
      n <- null_rose(r, magnitude = "observed")
      expect_equal(rose_magnitude(terra::values(n), d), mag)
})

test_that("observed direction keeps each cell's directional proportions", {
      r <- noisy_rose()
      v <- terra::values(r)
      n <- terra::values(null_rose(r, direction = "observed"))
      expect_equal(n / rowSums(n), v / rowSums(v))
})

test_that("the four corners of the decomposition multiply out to the real rose", {
      r <- windscape_example("wind_rose")
      null <- null_rose(r)
      strength <- null_rose(r, magnitude = "observed")
      dir <- null_rose(r, direction = "observed")
      expect_equal(vals_all(dir * strength / null), vals_all(r), tolerance = 1e-10)
})

test_that("null roses keep the grid, trans, and NA cells, and have no n_steps", {
      r <- noisy_rose()
      r[c(5, 60)] <- NA
      r <- as_wind_rose(r, trans = 2, n_steps = 50)
      n <- null_rose(r)
      expect_s4_class(n, "wind_rose")
      expect_true(terra::compareGeom(n, r))
      expect_equal(n@trans(3), 9)
      expect_true(is.na(n@n_steps))
      expect_true(all(is.na(terra::values(n)[c(5, 60), ])))
      expect_false(anyNA(terra::values(n)[-c(5, 60), ]))
      expect_error(combine_roses(n, n), "n_steps")
})

test_that("cells with no conductance are isotropic under observed direction", {
      r <- noisy_rose()
      r[7] <- matrix(0, 1, 8)
      n <- null_rose(r, direction = "observed")
      iso <- null_rose(r)
      expect_equal(terra::values(n)[7, ], terra::values(iso)[7, ])
})

test_that("diffusivity gives the target isotropic tensor after latitude correction", {
      r <- windscape_example("wind_rose")
      for(D in c(500, 5e4)){
            n <- null_rose(r, diffusivity = D)
            tens <- rw_diffusion_tensor(r, terra::values(n))
            expect_equal(unname(tens[, "xx"]), rep(D, terra::ncell(r)))
            expect_equal(unname(tens[, "yy"]), rep(D, terra::ncell(r)))
            expect_true(all(abs(tens[, "xy"]) < 1e-8 * D))
      }
})

test_that("diffusivity matches the variance growth of a pulse walk", {
      r <- build_rose(41, 41, function(x, y) list(u = 1, v = 0), xmin = -110, ymin = 35,
                      res = 0.25)
      D <- 2e4 # m^2/s
      n <- null_rose(r, diffusivity = D)
      lon0 <- -110 + 20.5 * 0.25
      lat0 <- 35 + 20.5 * 0.25
      # run about 70 hours, so the cloud (sd ~100 km) stays well inside the domain
      iter <- ceiling(70 / rw_max_step(rw_latitude_correction(n)))
      w <- quietly(random_walk(n, cbind(lon0, lat0), iter = iter, density = FALSE))
      m <- vals(w$airborne)
      xy <- terra::crds(r)
      # east and north positions (km) relative to the source, using each cell's own latitude
      ex <- sign(xy[, 1] - lon0) * geosphere::distGeo(cbind(lon0, xy[, 2]), xy) / 1000
      ny <- sign(xy[, 2] - lat0) * geosphere::distGeo(cbind(lon0, lat0), cbind(lon0, xy[, 2])) / 1000
      m <- m / sum(m)
      hours <- iter * iter_length(w)
      expected <- 2 * D * hours * 3600 / 1e6 # km^2
      expect_equal(sum(m * ex^2) - sum(m * ex)^2, expected, tolerance = 0.02)
      expect_equal(sum(m * ny^2) - sum(m * ny)^2, expected, tolerance = 0.02)
})

test_that("an isotropic null gives nearly symmetric least-cost travel times", {
      r <- windscape_example("wind_rose")
      sites <- cbind(c(-115, -100, -95), c(35, 45, 38))
      tt <- pairwise_least_cost(null_rose(r), sites)
      expect_equal(tt[upper.tri(tt)], t(tt)[upper.tri(tt)], tolerance = 0.01)
})

test_that("invalid argument combinations are errors", {
      r <- noisy_rose()
      expect_error(null_rose(r, direction = "observed", magnitude = "observed"), "itself")
      expect_error(null_rose(r, speed = 1, diffusivity = 1), "at most one")
      expect_error(null_rose(r, magnitude = "observed", speed = 2), "uniform")
      expect_error(null_rose(r, magnitude = "observed", diffusivity = 2), "uniform")
      expect_error(null_rose(r, direction = "observed", diffusivity = 2), "isotropic")
      expect_error(null_rose(r, speed = -1), "non-negative")
      expect_error(null_rose(r, speed = c(1, 2)), "single")
      expect_error(null_rose(as(r, "SpatRaster")), "wind_rose")
})
