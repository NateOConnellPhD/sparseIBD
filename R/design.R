# The design object and the conversion of user input into it.
#
# An ibd_design holds the incidence matrix of the guaranteed observations (treatments in rows, blocks in
# columns, labelled with the user's own treatment and block labels), an optional matrix of observations
# that may or may not take place, the criterion settings, and the lower bound when it has been computed.

new_design <- function(A, optional = NULL, rho = 0, zeta = 0, bound = NULL, info = list()) {
  if (!is.null(optional) && !any(optional)) optional <- NULL
  structure(list(incidence = A, optional = optional, rho = rho, zeta = zeta, bound = bound, info = info),
            class = "ibd_design")
}

check_settings <- function(rho, zeta) {
  if (!is.numeric(rho) || length(rho) != 1 || is.na(rho) || rho < 0) stop("'rho' must be a single number of at least 0")
  if (!is.numeric(zeta) || length(zeta) != 1 || is.na(zeta) || zeta < 0) stop("'zeta' must be a single number of at least 0")
  invisible(TRUE)
}

# Labels in order of first appearance (factor levels in their own order).
first_seen <- function(x) if (is.factor(x)) levels(droplevels(x)) else unique(as.character(x))

pairs_to_incidence <- function(tr, bl, what = "x") {
  if (anyNA(tr) || anyNA(bl)) stop("'", what, "' has missing treatment or block labels")
  tl <- first_seen(tr); bll <- first_seen(bl)
  A <- matrix(0, length(tl), length(bll), dimnames = list(tl, bll))
  idx <- cbind(match(as.character(tr), tl), match(as.character(bl), bll))
  dup <- duplicated(idx)
  if (any(dup)) {
    k <- which(dup)[1]
    stop("treatment ", tl[idx[k, 1]], " appears more than once in block ", bll[idx[k, 2]],
         "; each treatment can appear at most once in a block")
  }
  A[idx] <- 1
  A
}

# Columns of a data frame of pairs: the named ones, or the only two there are.
pair_columns <- function(x, treatment, block, what = "x") {
  nm <- names(x)
  if (is.null(treatment) && is.null(block)) {
    if (all(c("treatment", "block") %in% nm)) return(c("treatment", "block"))
    if (length(nm) == 2) return(nm)
    stop("'", what, "' has columns ", paste(nm, collapse = ", "),
         ". Say which hold the treatments and the blocks, e.g. treatment = \"", nm[1], "\", block = \"", nm[2], "\"")
  }
  if (is.null(treatment) || is.null(block)) {
    if (length(nm) != 2) stop("give both 'treatment' and 'block' column names")
    given <- if (is.null(treatment)) block else treatment
    if (!given %in% nm) stop("'", what, "' has no column \"", given, "\"")
    other <- setdiff(nm, given)
    return(if (is.null(treatment)) c(other, block) else c(treatment, other))
  }
  miss <- setdiff(c(treatment, block), nm)
  if (length(miss)) stop("'", what, "' has no column ", paste0("\"", miss, "\"", collapse = ", "),
                         "; its columns are ", paste(nm, collapse = ", "))
  c(treatment, block)
}

# Incidence matrix from any accepted input.
input_incidence <- function(x, treatment = NULL, block = NULL, what = "x") {
  if (inherits(x, "ibd_design")) return(x$incidence)
  if (is.data.frame(x)) {
    cols <- pair_columns(x, treatment, block, what)
    return(pairs_to_incidence(x[[cols[1]]], x[[cols[2]]], what))
  }
  if (is.list(x)) {
    if (!length(x)) stop("'", what, "' is an empty list")
    bl <- names(x); if (is.null(bl)) bl <- as.character(seq_along(x))
    if (anyDuplicated(bl)) stop("block names in '", what, "' must be unique")
    tr <- unlist(lapply(x, as.character), use.names = FALSE)
    return(pairs_to_incidence(tr, factor(rep(bl, lengths(x)), levels = bl), what))
  }
  if (is.matrix(x) && (is.numeric(x) || is.logical(x)) && all(x %in% c(0, 1))) {
    A <- x + 0
    dimnames(A) <- list(if (is.null(rownames(x))) as.character(seq_len(nrow(x))) else rownames(x),
                        if (is.null(colnames(x))) as.character(seq_len(ncol(x))) else colnames(x))
    empty_t <- which(rowSums(A) == 0); empty_b <- which(colSums(A) == 0)
    if (length(empty_t)) stop("treatment ", rownames(A)[empty_t[1]], " is in no block")
    if (length(empty_b)) stop("block ", colnames(A)[empty_b[1]], " holds no treatment")
    return(A)
  }
  if (is.matrix(x) && ncol(x) == 2) return(input_incidence(as.data.frame(x), treatment, block, what))
  stop("'", what, "' must be a data frame with one row per observation (treatment and block), ",
       "a 0/1 matrix with treatments in rows and blocks in columns, or a list giving the treatments in each block")
}

#' Read a design
#'
#' Turns an existing design into an \code{ibd_design}, the object every other
#' function in the package works with. A design allocates treatments to blocks;
#' each treatment appears at most once in a block. Treatments and blocks keep the
#' labels you give them.
#'
#' @param x The design, in any of these forms:
#'   \itemize{
#'     \item a data frame with one row per observation, giving its treatment and
#'       its block;
#'     \item a 0/1 matrix with treatments in rows and blocks in columns (labels
#'       from the row and column names);
#'     \item a list with one element per block, holding that block's treatments
#'       (labels from the list names).
#'   }
#' @param treatment,block For a data frame, the names of the columns holding the
#'   treatments and the blocks. Not needed when the data frame has only those two
#'   columns, or columns called \code{treatment} and \code{block}.
#' @param rho Ratio of the error variance to the variance of the block effects;
#'   \code{0} (the default) treats block effects as fixed.
#' @param zeta Ratio of the error variance to a prior variance of the treatment
#'   effects; \code{0} (the default) means no prior.
#' @param bound If \code{TRUE} (the default), compute the lower bound for every
#'   design with the same replicates and block sizes, so that the design can be
#'   compared with the best possible one (see \code{\link{ibd_bound}}).
#' @return An object of class \code{ibd_design}. Printing it reports the
#'   replicates and block sizes, the average variance of a treatment difference
#'   and, when computed, how far the design can be from the best possible one;
#'   \code{\link[=summary.ibd_design]{summary}} adds diagnostics.
#' @seealso \code{\link{ibd_plan}} to build a design, \code{\link{ibd_improve}} to
#'   improve one, \code{\link{assignments}} to get it back as a data frame.
#' @examples
#' d <- ibd_design(data.frame(treatment = c("a", "a", "b", "b", "c", "c"),
#'                            block = c(1, 2, 2, 3, 3, 1)))
#' d
#' ibd_design(list(B1 = c("a", "b"), B2 = c("b", "c"), B3 = c("c", "a")))
#' @export
ibd_design <- function(x, treatment = NULL, block = NULL, rho = 0, zeta = 0, bound = TRUE) {
  check_settings(rho, zeta)
  if (inherits(x, "ibd_design")) {
    if (!missing(rho) || !missing(zeta)) { x$rho <- rho; x$zeta <- zeta; x$bound <- NULL }
  } else x <- new_design(input_incidence(x, treatment, block), rho = rho, zeta = zeta)
  if (bound && is.null(x$bound)) x$bound <- design_bound(x$incidence, x$rho, x$zeta)
  x
}

#' The observations of a design as a data frame
#'
#' @param x An \code{ibd_design}.
#' @param ... Not used.
#' @return A data frame with one row per observation: \code{treatment},
#'   \code{block} and, when the design has optional observations, \code{status}
#'   (\code{"planned"} or \code{"optional"}). Rows are ordered by block.
#' @examples
#' d <- ibd_plan(treatments = 9, blocks = 6, block_size = 3, seed = 1, bound = FALSE)
#' head(assignments(d))
#' @export
assignments <- function(x) {
  if (!inherits(x, "ibd_design")) stop("'x' must be an ibd_design")
  A <- x$incidence; tl <- rownames(A); bl <- colnames(A)
  pr <- which(A == 1, arr.ind = TRUE); pr <- pr[order(pr[, 2], pr[, 1]), , drop = FALSE]
  out <- data.frame(treatment = tl[pr[, 1]], block = bl[pr[, 2]], stringsAsFactors = FALSE)
  if (!is.null(x$optional)) {
    po <- which(x$optional, arr.ind = TRUE); po <- po[order(po[, 2], po[, 1]), , drop = FALSE]
    out$status <- "planned"
    out <- rbind(out, data.frame(treatment = tl[po[, 1]], block = bl[po[, 2]], status = "optional", stringsAsFactors = FALSE))
    out <- out[order(match(out$block, bl), out$status == "optional", match(out$treatment, tl)), ]
  }
  rownames(out) <- NULL
  out
}

#' @rdname assignments
#' @param row.names,optional Not used (for the \code{as.data.frame} generic).
#' @export
as.data.frame.ibd_design <- function(x, row.names = NULL, optional = FALSE, ...) assignments(x)

#' @export
as.matrix.ibd_design <- function(x, ...) x$incidence

# Criterion of an incidence matrix (Inf when disconnected under fixed effects).
crit <- function(A, rho, zeta) design_Q(unname(A), rho, zeta)

#' Average variance of a design
#'
#' The criterion behind the package. For a design with incidence matrix \eqn{A}
#' (treatments by blocks), \eqn{Q} is the sum of the variances of the estimated
#' treatment effects measured from their mean, and \eqn{V = 2Q/(N - 1)} is the
#' average variance of the difference between two treatments, both in units of
#' the error variance. Smaller is better.
#'
#' @param x An \code{ibd_design} (or anything \code{\link{ibd_design}} accepts).
#' @param rho,zeta Settings, by default those of the design; vectors give one row
#'   per setting.
#' @param optional If \code{TRUE}, include the design's optional observations.
#' @return A data frame with \code{rho}, \code{zeta}, \code{Q} and \code{V}.
#'   \code{Q} is \code{Inf} for a disconnected design with fixed block effects and
#'   no prior.
#' @examples
#' d <- ibd_design(list(c(1, 2), c(2, 3), c(3, 1)))
#' ibd_criterion(d, rho = c(0, 1, 10))
#' @export
ibd_criterion <- function(x, rho = NULL, zeta = NULL, optional = FALSE) {
  if (!inherits(x, "ibd_design")) x <- ibd_design(x)
  if (is.null(rho)) rho <- x$rho
  if (is.null(zeta)) zeta <- x$zeta
  n <- max(length(rho), length(zeta)); rho <- rep_len(rho, n); zeta <- rep_len(zeta, n)
  if (any(rho < 0) || any(zeta < 0)) stop("'rho' and 'zeta' must be at least 0")
  A <- x$incidence; if (optional && !is.null(x$optional)) A <- A + x$optional
  N <- nrow(A)
  q <- vapply(seq_len(n), function(k) crit(A, rho[k], zeta[k]), 0)
  data.frame(rho = rho, zeta = zeta, Q = q, V = 2 * q / (N - 1))
}

# Variance of each estimated treatment effect from the mean, and the average variance of each treatment's
# differences with all others, (N G_ii + tr G)/(N - 1) with G the centred inverse.
treatment_variances <- function(A, rho, zeta) {
  N <- nrow(A); m <- colSums(A)
  C <- diag(rowSums(A) + zeta, N) - tcrossprod(sweep(A, 2, sqrt(m + rho), "/"))
  if (rho == 0 && zeta == 0) {
    if (!is.finite(crit(A, 0, 0))) return(NULL)
    W <- solve(C + 1 / N)
  } else W <- solve(C)
  P <- diag(N) - 1 / N; G <- P %*% W %*% P
  (N * diag(G) + sum(diag(G))) / (N - 1)
}

components_of <- function(A) {
  g <- igraph::graph_from_biadjacency_matrix(A)
  igraph::components(g)$membership[seq_len(nrow(A))]
}

# "2 (40 treatments), 3 (6)" from a vector of counts.
tally <- function(x, unit) {
  t <- table(x); v <- names(t)
  paste0(v, " (", as.integer(t), c(paste0(" ", unit), rep("", length(t) - 1)), ")", collapse = ", ")
}

effects_text <- function(rho, zeta) {
  b <- if (rho == 0) "Block effects fixed" else paste0("Block effects random, rho = ", format(rho, digits = 4))
  if (zeta > 0) b <- paste0(b, "; treatment prior, zeta = ", format(zeta, digits = 4))
  b
}

#' @export
print.ibd_design <- function(x, ...) {
  A <- x$incidence; N <- nrow(A); J <- ncol(A)
  cat("Incomplete block design:", N, "treatments,", J, "blocks,", sum(A), "observations\n")
  cat("Replicates:  ", tally(rowSums(A), "treatments"), "\n", sep = "")
  cat("Block sizes: ", tally(colSums(A), "blocks"), "\n", sep = "")
  if (!is.null(x$optional)) {
    ob <- colnames(A)[colSums(x$optional) > 0]
    cat("Optional:    ", sum(x$optional), " more observation", if (sum(x$optional) > 1) "s", " that may or may not happen, in block",
        if (length(ob) > 1) "s", " ", paste(utils::head(ob, 8), collapse = ", "), if (length(ob) > 8) ", ...", "\n", sep = "")
  }
  cat("\n", effects_text(x$rho, x$zeta), "\n", sep = "")
  v <- ibd_criterion(x)$V
  if (!is.finite(v)) {
    cat("The design is disconnected: some treatments cannot be compared with fixed block effects.\n")
    return(invisible(x))
  }
  cat("Average variance of a treatment difference: ", format(v, digits = 4), " (in units of the error variance)\n", sep = "")
  if (!is.null(x$optional)) cat("  with all optional observations: ", format(ibd_criterion(x, optional = TRUE)$V, digits = 4), "\n", sep = "")
  if (!is.null(x$bound)) {
    b <- x$bound
    cat("Lower bound for any design with these replicates and block sizes: ", format(b$bound_V, digits = 4), "\n", sep = "")
    cat("The design is at most ", format(round(100 * (v / b$bound_V - 1), 1), nsmall = 1),
        "% above the best possible design.\n", sep = "")
  } else cat("(Lower bound not computed.)\n")
  if (!is.null(x$info$changes)) {
    ch <- x$info$changes
    cat("\nMoved ", nrow(ch$removed), " observation", if (nrow(ch$removed) != 1) "s", " (see $info$changes); average variance was ",
        format(x$info$start_V, digits = 4), "\n", sep = "")
  }
  if (!is.null(x$info$added)) {
    cat("\nAdded observations:\n"); print(x$info$added, row.names = FALSE, digits = 4)
  }
  invisible(x)
}

#' Summary of a design
#'
#' @param object An \code{ibd_design}.
#' @param worst Number of least precisely compared treatments to list.
#' @param ... Not used.
#' @return An object of class \code{summary.ibd_design}: a list with
#'   \code{treatments}, \code{blocks}, \code{observations}, \code{connected},
#'   \code{components}, \code{Q}, \code{V}, \code{bound} (or \code{NULL}),
#'   \code{repeated_pairs} (treatment pairs sharing two or more blocks),
#'   \code{max_shared} (most blocks shared by one pair), \code{chains} (chains of
#'   size-two blocks, with the numbers of blocks and treatments in each; see
#'   Details), \code{chain_bound} and \code{least_precise} (the treatments whose
#'   differences with the others have the largest average variance).
#'
#' @details A chain is a run of blocks of size two joined through treatments with
#'   two replicates. Long chains make the average variance large: when every
#'   treatment has two replicates and block effects are fixed, the average
#'   variance is at least \eqn{2/(N-1)} times \eqn{(N - J)/2 + (2/15)\sum_c (l_c^2 -
#'   4)}, with \eqn{l_c} the number of treatments in chain \eqn{c}; this lower
#'   limit on \eqn{Q} is reported as \code{chain_bound}.
#' @examples
#' d <- ibd_plan(treatments = 20, blocks = 10, block_size = 4, seed = 1)
#' summary(d)
#' @export
summary.ibd_design <- function(object, worst = 5, ...) {
  A <- object$incidence; N <- nrow(A); J <- ncol(A)
  comp <- components_of(A)
  q <- crit(A, object$rho, object$zeta)
  dg <- diagnose_incidence(unname(A))
  tv <- treatment_variances(A, object$rho, object$zeta)
  lp <- NULL
  if (!is.null(tv)) {
    o <- order(-tv)[seq_len(min(worst, N))]
    lp <- data.frame(treatment = rownames(A)[o], replicates = rowSums(A)[o], average_variance = tv[o],
                     stringsAsFactors = FALSE)
    rownames(lp) <- NULL
  }
  structure(list(design = object, treatments = N, blocks = J, observations = sum(A),
                 connected = max(comp) == 1, components = max(comp), Q = q, V = 2 * q / (N - 1),
                 bound = object$bound, repeated_pairs = dg$repeated_pairs, max_shared = dg$max_concurrence,
                 chains = dg$chains, chain_bound = dg$chain_bound, least_precise = lp),
            class = "summary.ibd_design")
}

#' @export
print.summary.ibd_design <- function(x, ...) {
  print(x$design)
  cat("\nStructure\n")
  cat("  Connected: ", if (x$connected) "yes" else paste0("no (", x$components, " separate parts)"), "\n", sep = "")
  cat("  Treatment pairs sharing more than one block: ", x$repeated_pairs,
      if (x$repeated_pairs > 0) paste0(" (at most ", x$max_shared, " blocks)"), "\n", sep = "")
  if (nrow(x$chains)) {
    cat("  Chains of size-two blocks: ", nrow(x$chains), ", longest with ", max(x$chains$treatments),
        " treatments\n", sep = "")
  } else cat("  Chains of size-two blocks: none\n")
  if (!is.null(x$least_precise)) {
    cat("\nTreatments compared least precisely (average variance of their differences):\n")
    print(x$least_precise, row.names = FALSE, digits = 4)
  }
  invisible(x)
}

# Structural diagnostics on an unlabelled incidence matrix: repeated pairs, chains of size-two blocks and,
# when every treatment has two replicates, the chain bound.
diagnose_incidence <- function(A) {
  N <- nrow(A); J <- ncol(A); r <- rowSums(A); m <- colSums(A)
  lam <- tcrossprod(A); diag(lam) <- 0
  # Chains: from each block of size two, walk in both directions through vertices of degree two (blocks of
  # size two, treatments with two replicates) until a vertex of another degree is reached.
  deg <- c(r, m)
  nb <- lapply(seq_len(N + J), function(v) if (v <= N) N + which(A[v, ] == 1) else which(A[, v - N] == 1))
  inner <- deg == 2
  seen <- logical(N + J); closed <- FALSE
  ch <- data.frame(size2_blocks = integer(0), treatments = integer(0))
  for (b in N + which(m == 2)) {
    if (seen[b]) next
    seen[b] <- TRUE; nt <- 0L; nbk <- 1L
    for (dir in 1:2) {
      prev <- b; cur <- nb[[b]][dir]
      repeat {
        if (!inner[cur]) break
        if (cur == b) { closed <- TRUE; break }
        if (seen[cur]) break
        seen[cur] <- TRUE
        if (cur <= N) nt <- nt + 1L else nbk <- nbk + 1L
        nxt <- nb[[cur]][nb[[cur]] != prev]
        prev <- cur; cur <- nxt[1]
      }
    }
    ch[nrow(ch) + 1L, ] <- c(nbk, nt)
  }
  ch <- ch[order(-ch$treatments, -ch$size2_blocks), , drop = FALSE]; rownames(ch) <- NULL
  cb <- if (all(r == 2) && nrow(ch) > 0 && !closed && all(m >= 2)) (N - J) / 2 + 2 / 15 * sum(ch$treatments^2 - 4) else NA_real_
  list(repeated_pairs = sum(lam[upper.tri(lam)] >= 2), max_concurrence = max(lam), chains = ch, chain_bound = cb)
}
