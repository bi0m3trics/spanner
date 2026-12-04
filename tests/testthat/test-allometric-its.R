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
  expect_identical(allometric_random_walker()(las),
                   allometric_random_walker(seeds = seeds, k = 8)(las))
  expect_identical(allometric_supervoxel_segment()(las),
                   allometric_supervoxel_segment(seeds = seeds, edge_cleanup = TRUE)(las))
  for (algorithm in list(allometric_random_walker, allometric_supervoxel_segment)) {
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
    spanner::allometric_random_walker(hmin = 2, k = 8),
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
    spanner::allometric_random_walker(hmin = 2, k = 8),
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
