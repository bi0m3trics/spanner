# Optional post-processing ported from the preserved two-site assessment code.
.sv_scalar <- function(x, name, lower = 0, upper = Inf, open = FALSE, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      (if (open) x <= lower else x < lower) || x > upper ||
      (integer && x != floor(x)))
    stop(sprintf("Invalid '%s'.", name), call. = FALSE)
  invisible(x)
}

.sv_labels <- function(ids, n) {
  if (!is.numeric(ids) || length(ids) != n ||
      any(!is.na(ids) & (!is.finite(ids) | ids != trunc(ids) |
                          abs(ids) > .Machine$integer.max)))
    stop("Tree labels must be integer-valued and fit in an R integer.", call. = FALSE)
  as.integer(ids)
}

.sv_cloud <- function(las, attribute) {
  if (!methods::is(las, 'LAS')) stop("'las' must be a lidR LAS object.", call. = FALSE)
  if (!is.character(attribute) || length(attribute) != 1L || is.na(attribute) ||
      !nzchar(attribute) || !attribute %in% names(las@data))
    stop("The requested label attribute does not exist.", call. = FALSE)
  list(xyz = .extract_xyz(las), ids = .sv_labels(las@data[[attribute]], lidR::npoints(las)))
}

.sv_edge_ids <- function(xyz, ids, cell_size = 1, max_same_neighbors = 2L) {
  .sv_scalar(cell_size, 'cell_size', open = TRUE)
  .sv_scalar(max_same_neighbors, 'max_same_neighbors', upper = 8, integer = TRUE)
  .Call('cpp_supervoxel_edge_cleanup', xyz$X, xyz$Y, xyz$Z, ids,
        as.numeric(cell_size), as.integer(max_same_neighbors), PACKAGE = 'spanner')
}

.sv_split_ids <- function(xyz, ids, min_separation = 2, secondary_height_ratio = 0.6,
                          min_saddle_drop = 1, min_crown_points = 24L,
                          peak_support_radius = 1, min_peak_points = 3L,
                          peak_support_depth = 1.5, saddle_half_width = 1,
                          saddle_fraction = c(0.35, 0.65), min_saddle_points = 2L) {
  .sv_scalar(min_separation, 'min_separation', open = TRUE)
  .sv_scalar(secondary_height_ratio, 'secondary_height_ratio', upper = 1, open = TRUE)
  .sv_scalar(min_saddle_drop, 'min_saddle_drop')
  .sv_scalar(min_crown_points, 'min_crown_points', lower = 1, integer = TRUE)
  .sv_scalar(peak_support_radius, 'peak_support_radius', open = TRUE)
  .sv_scalar(min_peak_points, 'min_peak_points', lower = 1, integer = TRUE)
  .sv_scalar(peak_support_depth, 'peak_support_depth')
  .sv_scalar(saddle_half_width, 'saddle_half_width', open = TRUE)
  .sv_scalar(min_saddle_points, 'min_saddle_points', lower = 1, integer = TRUE)
  if (!is.numeric(saddle_fraction) || length(saddle_fraction) != 2L ||
      any(!is.finite(saddle_fraction)) || saddle_fraction[1] <= 0 ||
      saddle_fraction[1] >= saddle_fraction[2] || saddle_fraction[2] >= 1)
    stop("'saddle_fraction' must contain two increasing values strictly between 0 and 1.", call. = FALSE)
  .Call('cpp_supervoxel_split_crowns', xyz$X, xyz$Y, xyz$Z, ids,
        as.numeric(min_separation), as.numeric(secondary_height_ratio),
        as.numeric(min_saddle_drop), as.integer(min_crown_points),
        as.numeric(peak_support_radius), as.integer(min_peak_points),
        as.numeric(peak_support_depth), as.numeric(saddle_half_width),
        as.numeric(saddle_fraction), as.integer(min_saddle_points), PACKAGE = 'spanner')
}

.sv_options <- function(enabled, args, helper, name) {
  if (!is.logical(enabled) || length(enabled) != 1L || is.na(enabled))
    stop(sprintf("'%s' must be TRUE/FALSE.", name), call. = FALSE)
  allowed <- setdiff(names(formals(helper)), c('xyz', 'ids'))
  if (!is.list(args) || (length(args) && (is.null(names(args)) ||
      anyNA(names(args)) || any(!nzchar(names(args))) || anyDuplicated(names(args)) ||
      any(!names(args) %in% allowed))))
    stop(sprintf("'%s_args' must be a uniquely named list of supported arguments.", name), call. = FALSE)
  if (!enabled && length(args))
    stop(sprintf("Set '%s = TRUE' to supply '%s_args'.", name, name), call. = FALSE)
  if (enabled) do.call(helper, c(list(xyz = list(X = numeric(), Y = numeric(), Z = numeric()), ids = integer()), args))
  invisible(NULL)
}

#' Clean contested, weakly supported supervoxel crown edges
#'
#' Applies one simultaneous cleanup pass on axis-aligned XY cells. A crown label
#' is removed from a contested cell with at most `max_same_neighbors` occupied
#' neighboring cells belonging to that crown. The cell containing the crown's
#' highest point is always preserved. Defaults reproduce the assessment's verified
#' 1 m-cell C++ cleanup. The input LAS is not modified by reference.
#' @param las A segmented lidR LAS with normalized heights in Z and meter coordinates.
#' @param attribute Name of the integer tree-label attribute.
#' @param cell_size XY cell size in meters. Cells are anchored at coordinate zero.
#' @param max_same_neighbors Maximum same-crown neighbors among the eight adjacent
#'   cells for removal (0 through 8).
#' @return A copied LAS with removed positive labels set to NA. Other attributes,
#'   existing IDs and unclassified labels are preserved.
#' @export
supervoxel_edge_cleanup <- function(las, attribute = 'treeID', cell_size = 1,
                                    max_same_neighbors = 2L) {
  input <- .sv_cloud(las, attribute)
  ids <- .sv_edge_ids(input$xyz, input$ids, cell_size, max_same_neighbors)
  out <- las
  out@data <- data.table::copy(las@data)
  out@data[[attribute]] <- ids
  out
}

#' Experimentally split crowns with two supported peaks across a saddle
#'
#' This optional experimental rule can improve recall while adding extra crowns;
#' it is not enabled by default. At most one secondary peak is created per input
#' crown. The original label stays with the primary peak. New labels increase
#' from the largest existing positive ID, in ascending original-label order.
#' Points equidistant in XY stay with the primary peak. Defaults reproduce the
#' assessment's separate C++ split experiment. The LAS is not modified by reference.
#' @inheritParams supervoxel_edge_cleanup
#' @param min_separation Minimum XY distance between peaks in meters (inclusive).
#' @param secondary_height_ratio Minimum secondary-to-primary peak height ratio.
#' @param min_saddle_drop Required drop from secondary peak to the measured saddle.
#' @param min_crown_points Minimum number of labeled crown points.
#' @param peak_support_radius Open XY support radius around each peak in meters.
#' @param min_peak_points Required high points in each peak support neighborhood.
#' @param peak_support_depth Maximum vertical distance below each peak for support.
#' @param saddle_half_width Open perpendicular distance from the peak-to-peak line.
#' @param saddle_fraction Two increasing fractions defining the open saddle-search
#'   interval along the peak-to-peak segment.
#' @param min_saddle_points Required observations inside the saddle-search region.
#' @return A copied LAS with supported secondary-peak points relabeled. Existing
#'   nonpositive and NA labels, point order, XYZ and other attributes are preserved.
#' @export
supervoxel_split_crowns <- function(las, attribute = 'treeID', min_separation = 2,
                                   secondary_height_ratio = 0.6, min_saddle_drop = 1,
                                   min_crown_points = 24L, peak_support_radius = 1,
                                   min_peak_points = 3L, peak_support_depth = 1.5,
                                   saddle_half_width = 1, saddle_fraction = c(0.35, 0.65),
                                   min_saddle_points = 2L) {
  input <- .sv_cloud(las, attribute)
  ids <- .sv_split_ids(input$xyz, input$ids, min_separation, secondary_height_ratio,
                       min_saddle_drop, min_crown_points, peak_support_radius,
                       min_peak_points, peak_support_depth, saddle_half_width,
                       saddle_fraction, min_saddle_points)
  out <- las
  out@data <- data.table::copy(las@data)
  out@data[[attribute]] <- ids
  out
}
