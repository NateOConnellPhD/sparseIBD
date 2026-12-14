#' Find the best design by exhaustive search
#'
#' Lists every connected design with the given replicates and block sizes, one
#' from each class of designs that differ only by relabelling treatments and
#' blocks, and returns the best one. This gives the exact optimum, against which
#' a planned design or the lower bound can be compared. It is practical only for
#' small designs, since the number of designs grows very fast: with two replicates
#' per treatment and 20 blocks of size three there are already 4,269,971 classes.
#'
#' At most 64 blocks are supported, and at most 64 treatments unless every
#' treatment has two replicates.
#'
#' @param replicates The replicates of each treatment (one entry per treatment).
#' @param block_size The size of each block (one entry per block).
#' @param rho,zeta Settings (see \code{\link{ibd_design}}); vectors give the best
#'   design for each setting.
#' @param repeated_pairs If \code{FALSE}, only designs in which no two treatments
#'   share more than one block.
#' @param keep \code{"best"} (the best design for each setting), \code{"values"}
#'   (also the criterion of every design) or \code{"all"} (also every design).
#' @param max_designs Stop after this many designs.
#' @return A list: \code{count} (number of designs), \code{best} (a data frame
#'   with the best \code{Q} and \code{V} for each setting), \code{designs} (the
#'   best design for each setting, as \code{ibd_design} objects), \code{complete}
#'   (\code{FALSE} if stopped by \code{max_designs}), and \code{values} or
#'   \code{all} when kept.
#' @examples
#' e <- ibd_enumerate(replicates = rep(2, 9), block_size = rep(3, 6))
#' e$count
#' e$best
#' e$designs[[1]]
#' @export
ibd_enumerate <- function(replicates, block_size, rho = 0, zeta = 0, repeated_pairs = TRUE,
                          keep = c("best", "values", "all"), max_designs = Inf) {
  keep <- match.arg(keep)
  e <- paper_enumerate(replicates, block_size, rho, zeta, repeated_pairs = repeated_pairs, keep = keep,
                       max_designs = max_designs)
  label <- function(A) { dimnames(A) <- list(as.character(seq_len(nrow(A))), as.character(seq_len(ncol(A)))); A }
  e$designs <- lapply(seq_along(e$designs), function(k)
    new_design(label(e$designs[[k]]), rho = e$best$rho[k], zeta = e$best$zeta[k]))
  if (!is.null(e$all)) e$all <- lapply(e$all, function(A) new_design(label(A), rho = rho[1], zeta = zeta[1]))
  e$level_count <- NULL; e$stats <- NULL
  e
}
