read_mixed_conifer <- function() {
  LASfile <- system.file("extdata", "MixedConifer.laz", package = "lidR")
  skip_if(!nzchar(LASfile), "lidR extdata MixedConifer.laz is unavailable")

  poi <- "-drop_z_below 0 -inside 481280 3812940 481320 3812980"
  las <- lidR::readLAS(LASfile, select = "xyz", filter = poi)
  skip_if(lidR::is.empty(las), "MixedConifer subset is empty")
  las
}

test_that("automatic seeding reproduces the two-site assessment settings", {
  xy <- expand.grid(X = seq(0, 8, by = .25), Y = seq(0, 4, by = .25))
  xy$Z <- with(xy, pmax(0, 14 - (X - 2)^2 - (Y - 2)^2,
                        11 - (X - 6)^2 - (Y - 2)^2))
  las <- lidR::LAS(xy)
  seeds <- lidR::locate_trees(las, lidR::lmf(function(z) pmax(2, 1.85 + .074 * z), hmin = 2))
  expect_equal(nrow(seeds), 2L)
  expect_identical(allometric_geometry_weighted()(las),
                   allometric_geometry_weighted(seeds = seeds, k = 8)(las))
  expect_identical(allometric_supervoxel_segment()(las),
                   allometric_supervoxel_segment(seeds = seeds, edge_cleanup = TRUE)(las))
  for (algorithm in list(allometric_geometry_weighted, allometric_supervoxel_segment)) {
    expect_true(all(is.na(algorithm(hmin = 20)(las))))
    expect_true(all(is.na(algorithm(seeds = seeds[0, ])(las))))
  }
})

test_that("Li geodesic preserves baseline labels and can resolve a second peak", {
  xy <- expand.grid(X = seq(-1, 2.5, by = .05), Y = seq(-1, 1, by = .05))
  xy$Z <- with(xy, pmax(0, 12 - 65 * sqrt(X^2 + Y^2),
                        10 - 7 * sqrt((X - 1.35)^2 + Y^2)))
  las <- lidR::LAS(xy)
  paper <- lidR::locate_trees(las, lidR::lmf(function(z) pmin(8, pmax(2, 2 + .08*z)), hmin = 2))
  trial <- lidR::locate_trees(las, lidR::lmf(function(z) pmax(2, 1.85 + .074*z), hmin = 2))
  expect_equal(nrow(paper), 1L)
  expect_equal(nrow(trial), 2L)
  baseline <- allometric_li_geodesic()(las)
  higher <- allometric_li_geodesic(seed_mode = "higher_recall")(las)
  expect_identical(baseline, allometric_li_geodesic(seeds = paper)(las))
  expect_identical(higher, allometric_li_geodesic(seeds = trial)(las))
  expect_false(identical(higher, baseline))
  expect_identical(allometric_li_geodesic(seeds = paper, seed_mode = "higher_recall")(las), baseline)
  expect_identical(allometric_li_geodesic(hmin = 11, seed_mode = "higher_recall")(las),
                   allometric_li_geodesic(hmin = 11, seeds = paper)(las))
  expect_error(allometric_li_geodesic(seed_mode = "unknown"), "arg")
})

test_that("mixed conifer fixture is readable", {
  skip_if_not_installed("lidR")

  las <- read_mixed_conifer()
  expect_s4_class(las, "LAS")
  expect_gt(lidR::npoints(las), 0)
})

test_that("algorithms return valid integer IDs", {
  skip_if_not_installed("lidR")

  las <- read_mixed_conifer()
  n <- lidR::npoints(las)

  algos <- list(
    spanner::allometric_li_geodesic(hmin = 2, k = 8, geodesic_threshold = 8),
    spanner::allometric_geometry_weighted(hmin = 2, k = 8),
    spanner::allometric_supervoxel_segment(hmin = 2, voxel_size = 0.75, merge_threshold = 6)
  )

  for (algo in algos) {
    ids <- algo(las)
    expect_type(ids, "integer")
    expect_length(ids, n)
    expect_true(all(is.na(ids) | ids > 0L))
  }
})

test_that("algorithms are accepted by segment_trees", {
  skip_if_not_installed("lidR")

  las <- read_mixed_conifer()

  algos <- list(
    spanner::allometric_li_geodesic(hmin = 2, k = 8, geodesic_threshold = 8),
    spanner::allometric_geometry_weighted(hmin = 2, k = 8),
    spanner::allometric_supervoxel_segment(hmin = 2, voxel_size = 0.8, merge_threshold = 6)
  )

  for (algo in algos) {
    expect_true(methods::is(algo, "PointCloudBased"))
    expect_true(methods::is(algo, "IndividualTreeSegmentation"))

    seg <- lidR::segment_trees(las, algo)
    expect_true("treeID" %in% names(seg@data))
    expect_length(seg@data$treeID, lidR::npoints(seg))
  }
})

test_that("Geometry-weighted preserves IDs, missing values and lidR integration", {
  xy <- data.frame(X = c(0, .55, 1.15, 3.9, 4.5, 5, 0, 4),
                   Y = c(0, .1, 0, 0, .1, 0, 0, 0),
                   Z = c(14, 12, 10, 9, 10, 11, 1, .5))
  tops <- xy[c(6, 1), ]
  two <- c(1L, 1L, 1L, 2L, 2L, 2L, NA_integer_, NA_integer_)
  one <- c(rep(1L, 6), NA_integer_, NA_integer_)
  cases <- list(auto = list(), supplied = list(seeds = tops),
                wide = list(seed_window = function(z) rep(14, length(z))),
                legacy = list(seed_window = NULL), zero_weight = list(gamma = 0),
                cone = list(crown_profile = "cone"),
                parabolic = list(crown_profile = "parabolic"),
                override = list(seeds = tops, seed_window = 14))
  expect_identical(formals(allometric_random_walker),
                   formals(allometric_geometry_weighted))
  for (case in names(cases)) {
    expected <- if (case == "wide") one else two
    primary <- do.call(allometric_geometry_weighted, cases[[case]])
    expect_warning(
      compat <- do.call(allometric_random_walker, cases[[case]]),
      "allometric_geometry_weighted", class = "deprecatedWarning"
    )
    for (algorithm in list(primary, compat)) {
      ids <- algorithm(lidR::LAS(xy))
      expect_identical(ids, expected, info = case)
      seg <- lidR::segment_trees(lidR::LAS(xy), algorithm)
      expect_identical(seg@data$treeID, expected, info = case)
    }
  }
})

test_that("the compatibility wrapper forwards promises without forcing seeds", {
  tops <- data.frame(X = 0, Y = 0, Z = 14)
  forced <- FALSE
  expect_warning(
    algorithm <- allometric_random_walker(
      seeds = { forced <- TRUE; tops },
      seed_window = stop("supplied seeds should bypass detection")
    ),
    "allometric_geometry_weighted"
  )
  expect_false(forced)
  expect_identical(algorithm(lidR::LAS(tops)), 1L)
  expect_true(forced)
})
