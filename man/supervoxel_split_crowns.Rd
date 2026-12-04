\name{supervoxel_split_crowns}
\alias{supervoxel_split_crowns}
\title{Experimentally split crowns across a supported two-peak saddle}
\usage{
supervoxel_split_crowns(las, attribute = "treeID", min_separation = 2,
  secondary_height_ratio = 0.6, min_saddle_drop = 1,
  min_crown_points = 24L, peak_support_radius = 1, min_peak_points = 3L,
  peak_support_depth = 1.5, saddle_half_width = 1,
  saddle_fraction = c(0.35, 0.65), min_saddle_points = 2L)
}
\arguments{
\item{las}{A segmented lidR LAS with normalized heights in Z and meter coordinates.}
\item{attribute}{Name of the integer tree-label attribute.}
\item{min_separation}{Minimum inclusive peak separation in XY, in meters.}
\item{secondary_height_ratio}{Minimum secondary-to-primary height ratio; in (0,1].}
\item{min_saddle_drop}{Required drop from secondary peak to the measured saddle, in meters.}
\item{min_crown_points}{Minimum number of labeled crown points.}
\item{peak_support_radius}{Open XY support radius around each peak, in meters.}
\item{min_peak_points}{Required high points supporting each peak.}
\item{peak_support_depth}{Maximum depth below each peak for supporting points, in meters.}
\item{saddle_half_width}{Open perpendicular distance from the peak-to-peak line, in meters.}
\item{saddle_fraction}{Two increasing fractions in (0,1) defining the open search interval along the peak-to-peak segment.}
\item{min_saddle_points}{Required observations inside the saddle-search region.}
}
\description{Optional, experimental post-processing reproducing the assessment's
separate C++ split experiment. At most one secondary peak is created per input crown.
The highest point at least \code{min_separation} from the primary is considered;
both peaks and the intervening saddle must have the requested support. Qualifying
points are assigned to the nearer peak in XY.}
\value{A copied LAS with secondary-peak points relabeled. The primary peak keeps
its original label. New IDs increase from the largest existing positive ID, in
ascending original-label order. Equidistant points retain the original label.
Point order, XYZ, other attributes, and nonpositive/NA labels are preserved.
The input LAS is not modified by reference.}
\details{Splitting may improve recall while adding extra crowns and reducing F1;
it is not enabled by default. The verified experimental sequence is edge cleanup
followed by splitting. An error is raised if a qualifying split would exhaust the
R integer label range. Equal-height candidate ties use the first point in input order.}
\seealso{\code{\link{supervoxel_edge_cleanup}}, \code{\link{allometric_supervoxel_segment}}}
