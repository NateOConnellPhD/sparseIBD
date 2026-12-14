# The lower bound on the criterion for every design with given replicates and block sizes.
#
# Equal replicates and equal block sizes: the closed form from the walk on the infinite tree. Otherwise the
# general bound (general_bound.R), set up once per class and session and maximized over the truncation by a
# short search; every truncation gives a valid bound, so the search affects only how tight it is. Classes
# too large for the cone program fall back to the trace bound.

.bound_cache <- new.env(parent = emptyenv())

# The setup depends on the class only through the proportions of replicates and block sizes per treatment,
# so classes with the same proportions share it.
class_key <- function(reps, sizes, rho, zeta) {
  N <- length(reps); tr <- table(reps); ts <- table(sizes)
  paste(paste(names(tr), format(as.numeric(tr) / N, digits = 15), collapse = ","),
        paste(names(ts), format(as.numeric(ts) / N, digits = 15), collapse = ","),
        format(rho, digits = 15), format(zeta, digits = 15), sep = "|")
}

# Size of the cone program in relaxation_G: treatment types and block compositions.
relaxation_size <- function(reps, sizes) {
  sv <- sort(unique(sizes)); ns <- length(sv)
  rv <- sort(unique(reps))
  types <- sum(choose(ns + rv - 1, rv))
  # types containing each size: those whose multiset of sizes includes it
  per_size <- vapply(sv, function(s) sum(vapply(rv, function(r) choose(ns + r - 1, r) - choose(ns - 1 + r - 1, r), 0)), 0)
  comps <- sum(choose(per_size + sv - 1, sv))
  c(types = types, components = comps)
}

# Trace bound: Q >= (N - 1)^2 / tr(P M P) with M = diag(r + zeta) - A diag{1/(m + rho)} A', for every design
# with these margins (Cauchy-Schwarz on the eigenvalues of the compressed information matrix).
trace_bound <- function(reps, sizes, rho, zeta) {
  N <- length(reps)
  trM <- sum(reps + zeta) - sum(sizes / (sizes + rho))
  oMo <- sum(reps + zeta) - sum(sizes^2 / (sizes + rho))
  (N - 1)^2 / (trM - oMo / N)
}

general_setup <- function(reps, sizes, rho, zeta) {
  key <- class_key(reps, sizes, rho, zeta)
  S <- .bound_cache[[key]]
  if (is.null(S)) {
    message("Computing the lower bound for this class of designs (kept for the rest of the session).")
    S <- moment_setup(reps, sizes, rho, zeta, ngrid = 1000L, tmax = 100L, parallel = TRUE)
    S$state <- new.env(parent = emptyenv()); S$state$values <- list()
    assign(key, S, envir = .bound_cache)
  }
  S
}

# Maximize N * min sum_{t<=L} a_t - eta * sum_{t<=L} cbar^t over L: a coarse grid until the values fall twice,
# then an integer ternary search around the best grid point. Values are cached per L.
general_bound_fast <- function(reps, sizes, rho, zeta) {
  S <- general_setup(reps, sizes, rho, zeta); N <- length(reps)
  mins <- S$state$values
  val <- function(L) {
    k <- as.character(L)
    if (is.null(mins[[k]])) { mins[[k]] <<- certified_min(S, rep(1, L + 1)); S$state$values[[k]] <- mins[[k]] }
    N * mins[[k]] - S$eta * sum(S$cbar^(0:L))
  }
  grid <- c(0, 1, 2, 3, 5, 8, 12, 18, 27, 40, 60, 90, 135, 200)
  v <- numeric(0); down <- 0
  for (L in grid) {
    v <- c(v, val(L))
    if (length(v) > 1 && v[length(v)] < max(v)) down <- down + 1 else down <- 0
    if (down >= 2) break
  }
  b <- which.max(v); lo <- grid[max(1, b - 1)]; hi <- grid[min(length(v), b + 1)]
  while (hi - lo > 2) {
    m1 <- lo + (hi - lo) %/% 3; m2 <- hi - (hi - lo) %/% 3
    if (val(m1) < val(m2)) lo <- m1 else hi <- m2
  }
  Ls <- lo:hi; vv <- vapply(Ls, val, 0)
  best <- max(c(vv, v)); L <- if (max(vv) >= max(v)) Ls[which.max(vv)] else grid[b]
  list(Q = best, L = L)
}

design_bound <- function(A, rho, zeta) {
  reps <- rowSums(A); sizes <- colSums(A)
  tryCatch(class_bound(reps, sizes, rho, zeta),
           error = function(e) { warning("lower bound not computed: ", conditionMessage(e), call. = FALSE); NULL })
}

class_bound <- function(reps, sizes, rho, zeta) {
  N <- length(reps)
  equal <- length(unique(reps)) == 1 && length(unique(sizes)) == 1
  L <- NA_integer_
  if (equal && reps[1] >= 2 && sizes[1] >= 2) {
    r <- reps[1]; m <- sizes[1]
    h <- r + zeta; theta <- r * m / (h * (m + rho))
    tf <- tree_floor(N, r, m, theta)
    q <- N / h * tf$F; L <- tf$k; method <- "closed form"
    if (rho == 0 && zeta == 0 && abs(N * r / m - round(N * r / m)) < 1e-8) q <- max(q, trace_rank_floor(N, r, m))
  } else {
    q <- -Inf; method <- "general"
    sz <- relaxation_size(reps, sizes)
    if (min(sizes) >= 2 && sz["components"] <= 20000 && sz["types"] <= 300) {
      g <- tryCatch(general_bound_fast(reps, sizes, rho, zeta), error = function(e) NULL)
      if (!is.null(g)) { q <- g$Q; L <- g$L }
    }
  }
  tb <- trace_bound(reps, sizes, rho, zeta)
  if (!is.finite(q) || tb > q) { q <- tb; L <- NA_integer_; method <- "trace" }
  data.frame(N = N, rho = rho, zeta = zeta, bound_Q = q, bound_V = 2 * q / (N - 1), truncation = L, method = method,
             stringsAsFactors = FALSE)
}

#' Lower bound for every design with given replicates and block sizes
#'
#' The average variance of a treatment difference cannot fall below this bound
#' for any connected design with the same replicates and block sizes. Comparing a
#' design with it shows how far the design can be from the best possible one:
#' the best design lies between the bound and the design itself. The bound needs
#' no design, so it can be computed when planning.
#'
#' With equal replicates and equal block sizes the bound has a closed form and is
#' immediate. Otherwise a cone program and a series of linear programs are solved;
#' this takes seconds, and the result is kept for the rest of the session so that
#' later calls for the same class are immediate. Solver inaccuracy can loosen the
#' bound but cannot make it invalid, since it is certified from the solvers' dual
#' solutions. For very large classes of unequal block sizes the simpler trace bound
#' is used instead (\code{method = "trace"}).
#'
#' @param x An \code{ibd_design}, or the replicates of each treatment (a vector
#'   with one entry per treatment).
#' @param block_size When \code{x} gives replicates, the size of each block.
#' @param rho,zeta Settings (see \code{\link{ibd_design}}); for a design, those of
#'   the design by default.
#' @return A data frame with \code{N} (number of treatments), \code{rho},
#'   \code{zeta}, \code{bound_Q} and \code{bound_V} (the bounds on \eqn{Q} and on
#'   the average variance \eqn{V}; see \code{\link{ibd_criterion}}),
#'   \code{truncation} and \code{method} (\code{"closed form"}, \code{"general"}
#'   or \code{"trace"}).
#' @examples
#' ibd_bound(rep(2, 40), block_size = rep(4, 20))
#' ibd_bound(rep(2, 40), block_size = rep(4, 20), rho = 1)
#' @export
ibd_bound <- function(x, block_size = NULL, rho = NULL, zeta = NULL) {
  if (inherits(x, "ibd_design")) {
    if (is.null(rho)) rho <- x$rho
    if (is.null(zeta)) zeta <- x$zeta
    reps <- rowSums(x$incidence); sizes <- colSums(x$incidence)
  } else {
    if (is.null(block_size)) stop("give the block sizes, or pass a design")
    reps <- x; sizes <- block_size
    if (is.null(rho)) rho <- 0
    if (is.null(zeta)) zeta <- 0
    check_margins(reps, sizes)
  }
  check_settings(rho, zeta)
  class_bound(reps, sizes, rho, zeta)
}
