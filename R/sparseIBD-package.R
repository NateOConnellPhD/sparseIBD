#' sparseIBD: Efficiency and Optimality of Sparse Incomplete Block Designs
#'
#' A block design allocates treatments to blocks, each block holding a few of the
#' treatments, and compares the treatments through the observations within
#' blocks. Treatments can have different numbers of replicates and blocks
#' different sizes. The package measures a design by the average variance of the
#' estimated difference between two treatments, builds designs that make it
#' small, and bounds it from below for every design with the same replicates and
#' block sizes, so that any design can be compared with the best possible one.
#'
#' \describe{
#'   \item{\code{\link{ibd_plan}}}{Plan a design from the numbers of treatments
#'     and blocks, the block sizes and, if wanted, the replicates, optional
#'     observations, excluded pairs and pairs to keep.}
#'   \item{\code{\link{ibd_design}}}{Read an existing design from a data frame, a
#'     0/1 matrix or a list of blocks.}
#'   \item{\code{\link{ibd_random}}}{Draw a design at random with given
#'     replicates and block sizes, as a baseline for a planned one.}
#'   \item{\code{\link{ibd_improve}}}{Improve a design while keeping its
#'     replicates and block sizes.}
#'   \item{\code{\link{ibd_extend}}}{Find the best observations to add.}
#'   \item{\code{\link{ibd_bound}}}{The lower bound for a class of designs.}
#'   \item{\code{\link{ibd_enumerate}}}{The exact optimum of a small class.}
#'   \item{\code{\link{ibd_criterion}}, \code{\link{assignments}}}{The criterion
#'     at other settings, and the design as a data frame.}
#' }
#'
#' Block effects are fixed by default (\code{rho = 0}); \code{rho > 0} treats them
#' as random with error-to-block variance ratio \code{rho}, and \code{zeta > 0} adds
#' a prior on the treatment effects.
#'
#' @useDynLib sparseIBD, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @keywords internal
"_PACKAGE"
