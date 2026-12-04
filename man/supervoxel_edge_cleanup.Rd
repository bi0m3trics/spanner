\name{supervoxel_edge_cleanup}
\alias{supervoxel_edge_cleanup}
\title{Clean contested, weakly supported supervoxel crown edges}
\usage{
supervoxel_edge_cleanup(las, attribute = "treeID", cell_size = 1,
  max_same_neighbors = 2L)
}
\arguments{
\item{las}{A segmented lidR LAS with normalized heights in Z and meter coordinates.}
\item{attribute}{Name of the integer tree-label attribute.}
\item{cell_size}{XY cell size in meters, anchored at coordinate zero.}
\item{max_same_neighbors}{Maximum same-crown neighbors among the eight adjacent cells for removal; an integer from 0 through 8.}
}
\description{
Applies one simultaneous cleanup pass. A crown label is removed from a contested
cell when it has at most \code{max_same_neighbors} occupied adjacent cells belonging
to that crown. Contested means another crown shares the cell or occupies an
adjacent cell without this crown. The cell containing the highest crown point is
always preserved. The default settings reproduce the assessment's verified C++ cleanup.
}
\value{A copied LAS with removed positive labels set to NA. XYZ, point order,
other attributes, retained IDs and nonpositive or NA unclassified labels are preserved.
The input LAS is not modified by reference.}
\details{This is an optional post-processor, not a change to the default segmentation.
Sparse cell and ID indexing avoid allocating memory in proportion to coordinate
extent or the largest label. Equal-height apex ties retain the first point's cell.}
\seealso{\code{\link{allometric_supervoxel_segment}}, \code{\link{supervoxel_split_crowns}}}
