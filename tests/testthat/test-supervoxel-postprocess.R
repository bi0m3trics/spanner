sv_cloud <- function(x, y, z, ids) {
  las <- if (length(ids)) lidR::LAS(data.frame(X = as.numeric(x), Y = as.numeric(y), Z = as.numeric(z)), check = FALSE) else methods::new('LAS')
  if (!length(ids)) las@data <- data.table::data.table(X = numeric(), Y = numeric(), Z = numeric())
  las@data$treeID <- ids
  las@data$fixture_value <- seq_along(ids)
  las
}

sv_two_peaks <- function(id = 42L) {
  x <- c(0, -.2, .2, 0, -.1, .1, 4, 3.8, 4.2, 4, 3.9, 4.1,
         1.6, 2, 2, 2.4, .6, .7, .8, .9, 3.1, 3.2, 3.3, 3.4)
  y <- c(0, 0, 0, .2, -.1, .1, 0, 0, 0, .2, -.1, .1, 0, 0, .1, 0, rep(0, 8))
  z <- c(10, 9.8, 9.7, 9.9, 9.6, 9.5, 8, 7.8, 7.7, 7.9, 7.6, 7.5, rep(5, 4), rep(2, 8))
  sv_cloud(x, y, z, rep(id, length(x)))
}

test_that('cleanup preserves apex cells, unclassified points and source data', {
  las <- sv_cloud(c(.2, 1.2, 1.2, 2.2, .2, 4, 5),
                  c(.2, .2, 1.2, .2, .2, 4, 5),
                  c(10, 5, 4, 12, 9, 0, 0), c(10L, 10L, 10L, 20L, 20L, 0L, NA_integer_))
  before <- data.table::copy(las@data)
  cleaned <- supervoxel_edge_cleanup(las)
  expect_identical(cleaned@data$treeID, c(10L, NA_integer_, NA_integer_, 20L, NA_integer_, 0L, NA_integer_))
  expect_identical(las@data, before)
  expect_identical(cleaned@data$X, before$X)
  expect_identical(cleaned@data$Z, before$Z)
  expect_identical(cleaned@data$fixture_value, before$fixture_value)
  expect_identical(sf::st_crs(cleaned), sf::st_crs(las))
})

test_that('sparse labels and spatial extents do not require dense allocations', {
  las <- sv_cloud(c(0, 1e6), c(0, 1e6), c(10, 8), c(.Machine$integer.max, 2L))
  expect_identical(supervoxel_edge_cleanup(las)@data$treeID, las@data$treeID)
  expect_identical(supervoxel_split_crowns(las)@data$treeID, las@data$treeID)
})

test_that('supported peaks split deterministically and XY ties keep the original ID', {
  las <- sv_two_peaks()
  before <- data.table::copy(las@data)
  split <- supervoxel_split_crowns(las)
  expect_identical(sort(unique(split@data$treeID)), c(42L, 43L))
  expect_identical(split@data$treeID[1:6], rep(42L, 6))
  expect_identical(split@data$treeID[7:12], rep(43L, 6))
  expect_identical(split@data$treeID[14], 42L) # x=2 is equidistant from both peaks.
  expect_identical(supervoxel_split_crowns(las)@data$treeID, split@data$treeID)
  expect_identical(las@data, before)
  expect_identical(split@data$fixture_value, before$fixture_value)
})

test_that('height, saddle and peak support each prevent unsupported splits', {
  low <- sv_two_peaks(); low@data$Z[7:12] <- 5
  expect_identical(supervoxel_split_crowns(low)@data$treeID, low@data$treeID)
  saddle <- sv_two_peaks(); saddle@data$Z[13:16] <- 7.5
  expect_identical(supervoxel_split_crowns(saddle)@data$treeID, saddle@data$treeID)
  unsupported <- sv_two_peaks(); unsupported@data$Z[8:12] <- 5
  expect_identical(supervoxel_split_crowns(unsupported)@data$treeID, unsupported@data$treeID)
  expect_identical(supervoxel_split_crowns(sv_two_peaks(), min_separation = 10)@data$treeID, sv_two_peaks()@data$treeID)
})

test_that('separation, height ratio and saddle-drop boundaries are inclusive', {
  las <- sv_two_peaks()
  las@data$X <- las@data$X / 2 # Secondary apex is exactly 2 m from the primary.
  las@data$Z[7:12] <- las@data$Z[7:12] * .75 # Secondary is 6/10 of primary.
  # The measured saddle remains 5 m, exactly 1 m below the secondary.
  expect_identical(sort(unique(supervoxel_split_crowns(las)@data$treeID)), c(42L, 43L))
})

test_that('new labels avoid existing labels and detect integer exhaustion', {
  las <- sv_two_peaks()
  las@data$treeID[17] <- 900L # A separate one-point crown raises the existing maximum.
  split <- supervoxel_split_crowns(las, min_crown_points = 23L)
  expect_true(901L %in% split@data$treeID)
  expect_identical(split@data$treeID[17], 900L)
  expect_error(supervoxel_split_crowns(sv_two_peaks(.Machine$integer.max)), 'integer tree ID')
})

test_that('empty and unclassified inputs remain successful empty detections', {
  empty <- sv_cloud(numeric(), numeric(), numeric(), integer())
  expect_length(supervoxel_edge_cleanup(empty)@data$treeID, 0)
  expect_length(supervoxel_split_crowns(empty)@data$treeID, 0)
  unclassified <- sv_cloud(1:3, 1:3, 1:3, c(NA_integer_, 0L, -1L))
  expect_identical(supervoxel_edge_cleanup(unclassified)@data$treeID, unclassified@data$treeID)
  expect_identical(supervoxel_split_crowns(unclassified)@data$treeID, unclassified@data$treeID)
})

test_that('invalid options fail early rather than silently changing labels', {
  las <- sv_two_peaks()
  expect_error(supervoxel_edge_cleanup(las, cell_size = Inf), 'cell_size')
  expect_error(supervoxel_edge_cleanup(las, max_same_neighbors = 9), 'max_same_neighbors')
  expect_error(supervoxel_split_crowns(las, secondary_height_ratio = 1.1), 'secondary_height_ratio')
  expect_error(supervoxel_split_crowns(las, saddle_fraction = c(.7, .3)), 'saddle_fraction')
  expect_error(supervoxel_edge_cleanup(las, attribute = 'missing'), 'attribute')
  las@data$treeID[1] <- 1.5
  expect_error(supervoxel_edge_cleanup(las), 'integer-valued')
  expect_error(allometric_supervoxel_segment(edge_cleanup = NA), 'TRUE/FALSE')
  expect_error(allometric_supervoxel_segment(edge_cleanup = FALSE, edge_cleanup_args = list(cell_size = 2)), 'edge_cleanup = TRUE')
  expect_error(allometric_supervoxel_segment(edge_cleanup = TRUE, edge_cleanup_args = list(typo = 1)), 'supported arguments')
})

test_that('optional constructor stages equal explicit post-processing', {
  las <- sv_two_peaks(); las@data$treeID <- NULL
  seeds <- data.frame(X = 0, Y = 0, Z = 10)
  base <- allometric_supervoxel_segment(seeds = seeds, min_voxel_points = 1L, edge_cleanup = FALSE)
  explicit_defaults <- allometric_supervoxel_segment(seeds = seeds, min_voxel_points = 1L, edge_cleanup = FALSE, crown_splitting = FALSE)
  expect_identical(base(las), explicit_defaults(las))
  segmented <- las; segmented@data$treeID <- base(las)
  expect_identical(allometric_supervoxel_segment(seeds = seeds, min_voxel_points = 1L)(las),
                   supervoxel_edge_cleanup(segmented)@data$treeID)
  expected <- supervoxel_split_crowns(supervoxel_edge_cleanup(segmented))@data$treeID
  combined <- allometric_supervoxel_segment(seeds = seeds, min_voxel_points = 1L, edge_cleanup = TRUE, crown_splitting = TRUE)
  expect_identical(combined(las), expected)
})
