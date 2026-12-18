test_that("rotating by 0 or 360 degrees returns the rose unchanged", {
      r <- noisy_rose()
      expect_equal(vals_all(rotate_rose(r)), vals_all(r), tolerance = 1e-12)
      expect_equal(vals_all(rotate_rose(r, 360)), vals_all(r), tolerance = 1e-12)
      expect_equal(vals_all(rotate_rose(r, -720)), vals_all(r), tolerance = 1e-12)
})

test_that("reflection alone swaps east and west neighbors", {
      r <- noisy_rose()
      v <- vals_all(r)
      expect_equal(unname(vals_all(rotate_rose(r, reflect = TRUE))),
                   unname(v[, c(7, 6, 5, 4, 3, 2, 1, 8)]), tolerance = 1e-12)
})

test_that("at the equator, 45-degree rotations nearly permute the layers", {
      # neighbor bearings are almost exactly 45 degrees apart for a 1-degree cell on the equator
      set.seed(1)
      r <- build_rose(1, 3, function(x, y) list(u = stats::rnorm(50, 2, 4),
                                                v = stats::rnorm(50, 0, 4)), ymin = -0.5)
      v <- vals_all(r)
      d <- rose_neighbor_distances(r)
      for(k in 1:7){
            idx <- ((1:8 - 1 - k) %% 8) + 1
            expect_equal(unname(vals_all(rotate_rose(r, 45 * k))),
                         unname(v[, idx] * d[, idx] / d), tolerance = 1e-4)
      }
})

test_that("each cell's magnitude is conserved", {
      r <- noisy_rose()
      d <- rose_neighbor_distances(r)
      mag <- rose_magnitude(vals_all(r), d)
      for(a in c(17, 45, 90, 133.3, -60, 500)){
            for(refl in c(FALSE, TRUE)){
                  rot <- vals_all(rotate_rose(r, a, reflect = refl))
                  expect_equal(rose_magnitude(rot, d), mag, tolerance = 1e-12)
                  expect_true(all(rot >= 0))
            }
      }
})

test_that("wind from every direction is nearly unchanged by any rotation", {
      r <- many_direction_rose(nr = 6, nc = 4, ymin = 0, res = 10)
      v <- vals_all(r)
      for(a in c(10, 45, 90, 200)){
            for(refl in c(FALSE, TRUE)){
                  rot <- vals_all(rotate_rose(r, a, reflect = refl))
                  expect_equal(rot, v, tolerance = 0.02)
            }
      }
})

test_that("rotation agrees closely with roses built from rotated wind vectors", {
      series <- windscape_example("wind_series")
      rose <- wind_rose(series)
      n <- series@n_steps
      u <- series[[1:n]]
      v <- series[[n + 1:n]]
      net_dir <- function(r){
            nf <- terra::values(as(net_flow(r), "SpatRaster"))
            atan2(nf[, 1], nf[, 2]) * 180 / pi
      }
      ang_diff <- function(a, b) abs((a - b + 180) %% 360 - 180)
      d <- rose_neighbor_distances(rose)
      for(deg in c(45, 90, 135)){
            th <- deg * pi / 180
            exact <- wind_rose(wind_series(c(u * cos(th) + v * sin(th),
                                             v * cos(th) - u * sin(th))))
            rot <- rotate_rose(rose, deg)
            ve <- vals_all(exact)
            vr <- vals_all(rot)
            # layer permutation, for comparison
            k <- deg / 45
            idx <- ((1:8 - 1 - k) %% 8) + 1
            vp <- vr
            vp[] <- vals_all(rose)[, idx] * d[, idx] / d
            pr <- terra::rast(as(rose, "SpatRaster"))
            terra::values(pr) <- vp
            pr <- as_wind_rose(pr, trans = 1)
            ok <- stats::complete.cases(ve, vr)
            cor_rot <- stats::cor(c(ve[ok, ]), c(vr[ok, ]))
            dir_rot <- stats::median(ang_diff(net_dir(exact), net_dir(rot)), na.rm = TRUE)
            expect_gt(cor_rot, 0.93)
            expect_lt(dir_rot, 2)
            expect_gt(cor_rot, stats::cor(c(ve[ok, ]), c(vp[ok, ])))
            expect_lt(dir_rot, stats::median(ang_diff(net_dir(exact), net_dir(pr)), na.rm = TRUE))
      }
      # reflection: u -> -u
      exact <- wind_rose(wind_series(c(-u, v)))
      rot <- rotate_rose(rose, reflect = TRUE)
      expect_equal(vals_all(rot), vals_all(exact), tolerance = 1e-6)
})

test_that("rotated roses keep the grid, trans, n_steps, and NA cells", {
      r <- noisy_rose()
      r[c(5, 60)] <- NA
      r <- as_wind_rose(r, trans = 2, n_steps = 50)
      rot <- rotate_rose(r, 30, reflect = TRUE)
      expect_s4_class(rot, "wind_rose")
      expect_true(terra::compareGeom(rot, r))
      expect_equal(names(rot), names(r))
      expect_equal(rot@trans(3), 9)
      expect_equal(rot@n_steps, 50)
      expect_true(all(is.na(terra::values(rot)[c(5, 60), ])))
      expect_false(anyNA(terra::values(rot)[-c(5, 60), ]))
})

test_that("invalid arguments are errors", {
      r <- noisy_rose()
      expect_error(rotate_rose(as(r, "SpatRaster")), "wind_rose")
      expect_error(rotate_rose(r, NA), "finite")
      expect_error(rotate_rose(r, Inf), "finite")
      expect_error(rotate_rose(r, c(0, 90)), "single")
      expect_error(rotate_rose(r, "90"), "single")
      expect_error(rotate_rose(r, reflect = NA), "TRUE or FALSE")
      expect_error(rotate_rose(r, reflect = "yes"), "TRUE or FALSE")
})
