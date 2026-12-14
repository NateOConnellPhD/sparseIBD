# Planning, improving and extending designs.

whole <- function(x) is.numeric(x) && all(!is.na(x)) && all(x == round(x))

# Treatment or block labels from a count or a vector of labels.
labels_from <- function(x, what) {
  if (is.numeric(x) && length(x) == 1) {
    if (!whole(x) || x < 1) stop("'", what, "' must be a positive whole number or a vector of labels")
    return(as.character(seq_len(x)))
  }
  l <- as.character(x)
  if (anyNA(l) || anyDuplicated(l)) stop("labels in '", what, "' must be unique and not missing")
  l
}

# A per-treatment or per-block value: one number for all, one per label (in order), or named by label.
per_label <- function(x, labels, what, default = NULL) {
  if (is.null(x)) return(default)
  if (!whole(x) || any(x < 0)) stop("'", what, "' must contain whole numbers of at least 0")
  n <- length(labels)
  if (length(x) == 1 && is.null(names(x))) return(rep(as.numeric(x), n))
  if (!is.null(names(x))) {
    bad <- setdiff(names(x), labels)
    if (length(bad)) stop("'", what, "' names unknown labels: ", paste(utils::head(bad, 5), collapse = ", "))
    if (length(x) < n && what != "optional")
      stop("'", what, "' must give a value for every label (", n, " values)")
    out <- rep(0, n); out[match(names(x), labels)] <- as.numeric(x); return(out)
  }
  if (length(x) != n) stop("'", what, "' must have one value, or ", n, " values (one per label)")
  as.numeric(x)
}

# A set of treatment-block pairs (data frame, list of blocks, or logical matrix) as a logical matrix.
pair_mask <- function(x, tl, bl, what) {
  if (is.null(x)) return(NULL)
  N <- length(tl); J <- length(bl)
  if (is.matrix(x) && is.logical(x)) {
    if (!identical(dim(x), c(N, J))) stop("'", what, "' as a matrix must be ", N, " x ", J, " (treatments by blocks)")
    if (!is.null(dimnames(x)) && !is.null(rownames(x)) && !is.null(colnames(x))) x <- x[tl, bl, drop = FALSE]
    return(unname(x) & TRUE)
  }
  if (is.data.frame(x)) {
    cols <- pair_columns(x, NULL, NULL, what); tr <- as.character(x[[cols[1]]]); b <- as.character(x[[cols[2]]])
  } else if (is.list(x)) {
    if (is.null(names(x))) stop("'", what, "' as a list must be named by block")
    tr <- unlist(lapply(x, as.character), use.names = FALSE); b <- rep(names(x), lengths(x))
  } else stop("'", what, "' must be a data frame of treatment-block pairs, a list of treatments by block, or a logical matrix")
  i <- match(tr, tl); j <- match(b, bl)
  if (anyNA(i)) stop("'", what, "' names unknown treatments: ", paste(utils::head(unique(tr[is.na(i)]), 5), collapse = ", "))
  if (anyNA(j)) stop("'", what, "' names unknown blocks: ", paste(utils::head(unique(b[is.na(j)]), 5), collapse = ", "))
  M <- matrix(FALSE, N, J); M[cbind(i, j)] <- TRUE; M
}

# Evaluate expr with a given seed, restoring the session's generator and its kind afterwards. The kind is set
# explicitly, so a seed gives the same design whatever generator the session uses (the parallel streams of
# future switch the kind to L'Ecuyer-CMRG when the session has no seed yet).
with_seed <- function(seed, expr) {
  if (is.null(seed)) return(expr)
  kind <- RNGkind()
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    RNGkind(kind[1], kind[2], kind[3])
    if (is.null(old)) { if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()) }
    else assign(".Random.seed", old, envir = globalenv())
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}

# Replicates spread as evenly as possible. Treatments that must take the larger number (more kept pairs
# than the smaller one) come first, then those with more permitted blocks, then at random.
even_replicates <- function(N, total, allowed, keep) {
  base <- total %/% N; extra <- total %% N
  if (base < 1) stop("there are fewer observations (", total, ") than treatments (", N, "): every treatment needs at least one")
  kept <- if (is.null(keep)) rep(0, N) else rowSums(keep)
  room <- if (is.null(allowed)) rep(0, N) else rowSums(allowed)
  reps <- rep(base, N)
  if (extra > 0) { o <- order(-(kept > base), -room, stats::runif(N)); reps[o[seq_len(extra)]] <- base + 1 }
  reps
}

check_plan <- function(reps, sizes, allowed, keep, tl, bl) {
  N <- length(reps); J <- length(sizes)
  if (sum(reps) != sum(sizes))
    stop("the blocks hold ", sum(sizes), " observations but the replicates add to ", sum(reps))
  if (max(reps) > J) stop("a treatment has ", max(reps), " replicates but there are only ", J, " blocks")
  if (max(sizes) > N) stop("a block has size ", max(sizes), " but there are only ", N, " treatments")
  if (sum(sizes) < N + J - 1)
    stop("a connected design of ", N, " treatments and ", J, " blocks needs at least ", N + J - 1,
         " observations; these blocks hold ", sum(sizes))
  if (!is.null(keep)) {
    if (!is.null(allowed) && any(keep & !allowed)) {
      k <- which(keep & !allowed, arr.ind = TRUE)[1, ]
      stop("treatment ", tl[k[1]], " in block ", bl[k[2]], " is both kept and excluded")
    }
    over <- which(rowSums(keep) > reps)
    if (length(over)) stop("treatment ", tl[over[1]], " has more kept observations than replicates")
    overb <- which(colSums(keep) > sizes)
    if (length(overb)) stop("block ", bl[overb[1]], " has more kept observations than its size")
  }
  if (!is.null(allowed)) {
    short <- which(rowSums(allowed) < reps)
    if (length(short)) stop("treatment ", tl[short[1]], " has ", reps[short[1]], " replicates but only ",
                            sum(allowed[short[1], ]), " permitted blocks")
  }
  invisible(TRUE)
}

# One construction: farthest-first dealing (around kept pairs) and swap search; retried if dealing fails.
construct_once <- function(reps, sizes, rho, zeta, proposals, allowed, keep) {
  al <- if (is.null(allowed)) NULL else lapply(seq_len(nrow(allowed)), function(i) which(allowed[i, ]))
  start <- if (is.null(keep)) NULL else keep + 0
  A0 <- NULL
  for (k in seq_len(20)) {
    A0 <- tryCatch(deal_farthest(reps, sizes, al, start), error = function(e) NULL)
    if (!is.null(A0) && is.finite(design_Q(A0, rho, zeta)) && is.finite(design_Q(A0))) break
    A0 <- NULL
  }
  if (is.null(A0)) stop("no connected design found that respects the excluded and kept pairs")
  swap_search(A0, rho, zeta, proposals, allowed = allowed, frozen = keep)
}

# Seed for the parallel random-number streams, drawn from the session's generator before future is called (loading
# future can itself draw random numbers, which would make the first call differ from later ones).
stream_seed <- function() sample.int(.Machine$integer.max, 1L)

search_designs <- function(reps, sizes, rho, zeta, proposals, allowed, keep, starts) {
  sd <- stream_seed()
  res <- future.apply::future_lapply(seq_len(starts), function(s)
    construct_once(reps, sizes, rho, zeta, proposals, allowed, keep), future.seed = sd)
  res[[which.min(vapply(res, `[[`, 0, "Q"))]]
}

# Greedy additions. slots[j] observations are added to block j, one at a time, each to the treatment and
# block whose addition lowers the criterion most; 'total', when given, adds that many observations to any
# blocks with slots. The criterion change is computed for every candidate from W = M^{-1} by a rank-two
# update (M = C + zeta I, plus 11'/N with fixed effects and no prior). Returns the added pairs in order with
# the criterion after each addition.
greedy_add <- function(A, slots, allowed, rho, zeta, total = NULL) {
  N <- nrow(A); out <- matrix(0L, 0, 2); qs <- numeric(0)
  n_add <- if (is.null(total)) sum(slots) else total
  fixed <- rho == 0 && zeta == 0
  for (step in seq_len(n_add)) {
    m <- colSums(A)
    M <- diag(rowSums(A) + zeta, N) - tcrossprod(sweep(A, 2, sqrt(m + rho), "/"))
    if (fixed) M <- M + 1 / N
    W <- solve(M); s0 <- rowSums(W); W2d <- rowSums(W * W); Q0 <- sum(diag(W)) - sum(s0) / N
    best <- c(Inf, NA, NA)
    for (j in which(slots > 0)) {
      cand <- which(A[, j] == 0 & (if (is.null(allowed)) TRUE else allowed[, j]))
      if (!length(cand)) next
      a <- A[, j]; Wa <- drop(W %*% a); WWa <- drop(W %*% Wa)
      p <- sum(a * Wa); g11 <- sum(Wa * Wa); sig <- sum(a * s0)
      c2 <- 1 / (m[j] + 1 + rho); c1 <- 1 / (m[j] + rho) - c2
      q <- Wa[cand]; w <- diag(W)[cand]; g12 <- WWa[cand]; g22 <- W2d[cand]; si <- s0[cand]
      b11 <- 1 + p * c1 - q * c2; b12 <- -p * c2 + q * (1 - c2)
      b21 <- q * c1 - w * c2;     b22 <- 1 - q * c2 + w * (1 - c2)
      det <- b11 * b22 - b12 * b21
      k11 <- (c1 * b22 + c2 * b21) / det; k12 <- (-c1 * b12 - c2 * b11) / det
      k21 <- (-c2 * b22 - (1 - c2) * b21) / det; k22 <- (c2 * b12 + (1 - c2) * b11) / det
      dQ <- -(k11 * g11 + (k12 + k21) * g12 + k22 * g22) + (k11 * sig^2 + (k12 + k21) * sig * si + k22 * si^2) / N
      dQ[!is.finite(dQ)] <- Inf
      k <- which.min(dQ)
      if (dQ[k] < best[1]) best <- c(dQ[k], cand[k], j)
    }
    if (!is.finite(best[1])) break
    i <- best[2]; j <- best[3]
    A[i, j] <- 1; slots[j] <- slots[j] - 1
    out <- rbind(out, c(i, j)); qs <- c(qs, Q0 + best[1])
  }
  list(pairs = out, Q = qs, A = A)
}

added_table <- function(g, tl, bl, N) {
  if (!nrow(g$pairs)) return(NULL)
  data.frame(treatment = tl[g$pairs[, 1]], block = bl[g$pairs[, 2]],
             average_variance = 2 * g$Q / (N - 1), stringsAsFactors = FALSE)
}

#' Plan a design
#'
#' Builds a design allocating treatments to blocks so that treatment differences
#' are estimated as precisely as possible: the average variance of the difference
#' between two treatments is made small by farthest-first dealing followed by a
#' swap search, from several independent starts. Each treatment appears at most
#' once in a block.
#'
#' Blocks can be given optional observations: extra treatments a block may or may
#' not take. The guaranteed design is planned on its own, so it is as good as
#' possible if no optional observation happens; the optional ones are then chosen
#' one at a time, each where it lowers the average variance most given the
#' guaranteed design and the optional observations already chosen.
#'
#' @param treatments The number of treatments, a vector of their labels, or a
#'   data frame whose first column holds the labels (and an optional
#'   \code{replicates} column the replicates).
#' @param blocks The number of blocks, a vector of their labels, or a data frame
#'   whose first column holds the labels, with a \code{block_size} column and,
#'   if wanted, an \code{optional} column. Not needed when \code{block_size} has
#'   one entry per block.
#' @param block_size The size of each block (number of treatments it holds): one
#'   number for all blocks, one per block, or a vector named by block label.
#' @param replicates The number of blocks each treatment appears in: one number,
#'   one per treatment, or a vector named by treatment label. By default the
#'   observations are spread over the treatments as evenly as possible.
#' @param optional Optional observations per block: one number for all blocks,
#'   one per block, or a vector named by the labels of the blocks that have them.
#' @param exclude Treatment-block pairs that must not be used: a data frame of
#'   pairs (treatment and block columns), a list of treatments by block, or a
#'   logical treatments-by-blocks matrix.
#' @param keep Treatment-block pairs that must be in the design (for example
#'   observations already made), in the same forms as \code{exclude}.
#' @param rho,zeta Settings (see \code{\link{ibd_design}}); the design is optimized
#'   for them.
#' @param bound If \code{TRUE}, compute the lower bound so the design can be
#'   compared with the best possible one (see \code{\link{ibd_bound}}).
#' @param starts Number of independent starts. They run in parallel when a
#'   parallel plan is set with \code{future::plan()}.
#' @param proposals Number of proposed swaps per start.
#' @param seed Optional random seed, for a reproducible design.
#' @return An \code{ibd_design}. Use \code{\link{assignments}} to get the
#'   observations as a data frame.
#' @examples
#' # 46 treatments; 20 blocks of size 4 and 6 of size 3; the first four blocks
#' # might take one more treatment each
#' d <- ibd_plan(treatments = 46, block_size = rep(c(4, 3), c(20, 6)),
#'               optional = c("1" = 1, "2" = 1, "3" = 1, "4" = 1), seed = 1, bound = FALSE)
#' d
#' head(assignments(d))
#'
#' # The same plan from a table of blocks
#' blocks <- data.frame(block = paste0("B", 1:26), block_size = rep(c(4, 3), c(20, 6)),
#'                      optional = rep(c(1, 0), c(4, 22)))
#' d <- ibd_plan(treatments = 46, blocks = blocks, seed = 1, bound = FALSE)
#' @export
ibd_plan <- function(treatments, blocks = NULL, block_size, replicates = NULL, optional = 0, exclude = NULL,
                     keep = NULL, rho = 0, zeta = 0, bound = TRUE, starts = 4L, proposals = 20000L, seed = NULL) {
  check_settings(rho, zeta)
  sp <- plan_spec(treatments, blocks, if (missing(block_size)) NULL else block_size, replicates,
                  if (missing(optional)) NULL else optional, exclude, keep)
  tl <- sp$tl; bl <- sp$bl; N <- length(tl); J <- length(bl); sizes <- sp$sizes; opt <- sp$optional
  excl <- sp$exclude; kp <- sp$keep
  allowed <- if (is.null(excl)) NULL else !excl
  with_seed(seed, {
    reps <- if (is.null(sp$replicates)) even_replicates(N, sum(sizes), allowed, kp) else sp$replicates
    check_plan(reps, sizes, allowed, kp, tl, bl)
    if (any(sizes + opt > N)) stop("a block's size plus its optional observations exceeds the number of treatments")
    best <- search_designs(reps, sizes, rho, zeta, proposals, allowed, kp, starts)
    A <- best$A; dimnames(A) <- list(tl, bl)
    optm <- NULL
    if (sum(opt) > 0) {
      g <- greedy_add(unname(A), opt, allowed, rho, zeta)
      optm <- matrix(FALSE, N, J, dimnames = list(tl, bl)); optm[g$pairs] <- TRUE
      if (nrow(g$pairs) < sum(opt)) warning("only ", nrow(g$pairs), " of ", sum(opt), " optional observations could be placed")
    }
  })
  d <- new_design(A, optional = optm, rho = rho, zeta = zeta,
                  info = list(starts = starts, proposals = proposals, exclude = excl, keep = kp))
  if (bound) d$bound <- design_bound(A, rho, zeta)
  d
}

# Treatments, blocks, block sizes, replicates, optional observations and pair sets from the arguments of
# ibd_plan() and ibd_random(). Tables: the first column holds the labels; other columns may give the block
# sizes and optional observations (blocks) or the replicates (treatments).
plan_spec <- function(treatments, blocks, block_size, replicates, optional, exclude = NULL, keep = NULL) {
  if (is.data.frame(blocks)) {
    col <- function(nms) { k <- intersect(nms, names(blocks)); if (length(k)) stats::setNames(blocks[[k[1]]], as.character(blocks[[1]])) }
    if (is.null(block_size)) block_size <- col(c("block_size", "size"))
    if (is.null(optional)) optional <- col("optional")
    blocks <- as.character(blocks[[1]])
  }
  if (is.data.frame(treatments)) {
    if (is.null(replicates) && "replicates" %in% names(treatments))
      replicates <- stats::setNames(treatments$replicates, as.character(treatments[[1]]))
    treatments <- as.character(treatments[[1]])
  }
  if (is.null(block_size)) stop("give 'block_size', or a 'blocks' table with a block_size column")
  tl <- labels_from(treatments, "treatments")
  if (is.null(blocks)) {
    if (length(block_size) < 2) stop("give the number of blocks ('blocks'), or one block size per block")
    bl <- if (!is.null(names(block_size))) names(block_size) else as.character(seq_along(block_size))
    bl <- labels_from(bl, "block_size names")
  } else bl <- labels_from(blocks, "blocks")
  sizes <- per_label(block_size, bl, "block_size")
  if (any(sizes < 1)) stop("every block needs a size of at least 1")
  list(tl = tl, bl = bl, sizes = sizes,
       replicates = if (is.null(replicates)) NULL else per_label(replicates, tl, "replicates"),
       optional = per_label(if (is.null(optional)) 0 else optional, bl, "optional", default = rep(0, length(bl))),
       exclude = pair_mask(exclude, tl, bl, "exclude"), keep = pair_mask(keep, tl, bl, "keep"))
}

#' A random design
#'
#' Draws a design at random from all connected designs with the given replicates
#' and block sizes: the observations are dealt to the blocks completely at random
#' and the draw is repeated until no treatment appears twice in a block and the
#' design is connected. A random design is the natural baseline for a planned
#' one: the difference between the two shows what planning buys.
#'
#' With \code{repeated_pairs = FALSE} the design is drawn from those in which no
#' two treatments share more than one block. A random deal is cleared of repeated
#' pairs by swaps of treatments between blocks that never add to them, and swaps
#' that keep it clear are then proposed, 30 per treatment, so that the design
#' wanders over all such designs. This is the random design of the paper for
#' treatments with two replicates.
#'
#' @inheritParams ibd_plan
#' @param repeated_pairs If \code{FALSE}, no two treatments share more than one
#'   block.
#' @return An \code{ibd_design}.
#' @examples
#' r <- ibd_random(treatments = 40, blocks = 20, block_size = 4, seed = 1, bound = FALSE)
#' p <- ibd_plan(treatments = 40, blocks = 20, block_size = 4, seed = 1, bound = FALSE)
#' rbind(random = ibd_criterion(r), planned = ibd_criterion(p))
#' @export
ibd_random <- function(treatments, blocks = NULL, block_size, replicates = NULL, repeated_pairs = TRUE, rho = 0,
                       zeta = 0, bound = TRUE, seed = NULL) {
  check_settings(rho, zeta)
  sp <- plan_spec(treatments, blocks, if (missing(block_size)) NULL else block_size, replicates, NULL)
  tl <- sp$tl; bl <- sp$bl; sizes <- sp$sizes
  with_seed(seed, {
    reps <- if (is.null(sp$replicates)) even_replicates(length(tl), sum(sizes), NULL, NULL) else sp$replicates
    check_plan(reps, sizes, NULL, NULL, tl, bl)
    A <- if (repeated_pairs) random_connected(reps, sizes) else random_no_repeats(reps, sizes)
  })
  dimnames(A) <- list(tl, bl)
  d <- new_design(A, rho = rho, zeta = zeta)
  if (bound) d$bound <- design_bound(A, rho, zeta)
  d
}

# Uniform random allocation (configuration model) conditioned on being binary and connected.
random_connected <- function(reps, sizes, max_tries = 100000L) {
  N <- length(reps); J <- length(sizes); tr <- rep(seq_len(N), reps); slots <- rep(seq_len(J), sizes)
  for (k in seq_len(max_tries)) {
    b <- slots[sample.int(length(slots))]
    if (anyDuplicated(tr * (J + 1) + b)) next
    A <- matrix(0, N, J); A[cbind(tr, b)] <- 1
    if (max(components_of(A)) == 1) return(A)
  }
  stop("no connected design without repeated treatments in a block was drawn in ", max_tries, " tries")
}

# Random design with no two treatments sharing more than one block. A random binary deal is cleared of
# repeated pairs by swaps (treatment i in block b with treatment k in block c) that never raise the
# excess concurrence sum(max(lambda - 1, 0)); once it is zero, 30 swaps per treatment that keep it zero
# are proposed. Proposals are symmetric, so the chain is uniform over the designs it can reach. The
# whole draw is repeated until the design is connected.
random_no_repeats <- function(reps, sizes, max_tries = 100L, clear_budget = 200L) {
  N <- length(reps); J <- length(sizes); tr <- rep(seq_len(N), reps); slots <- rep(seq_len(J), sizes)
  ex <- function(x) pmax(x - 1L, 0L)
  for (try in seq_len(max_tries)) {
    repeat { b <- slots[sample.int(length(slots))]; if (!anyDuplicated(tr * (J + 1) + b)) break }
    inc <- cbind(tr, b); n_obs <- nrow(inc)
    tb <- split(inc[, 2], factor(inc[, 1], levels = seq_len(N)))
    bm <- split(inc[, 1], factor(inc[, 2], levels = seq_len(J)))
    A <- matrix(0L, N, J); A[inc] <- 1L
    L <- tcrossprod(A); excess <- sum(ex(L[upper.tri(L)]))
    left <- 30L * N; spent <- 0L
    while (left > 0L) {
      if (excess > 0L) { spent <- spent + 1L; if (spent > clear_budget * n_obs) break } else left <- left - 1L
      e <- sample.int(n_obs, 2L); i <- inc[e[1], 1]; bb <- inc[e[1], 2]; k <- inc[e[2], 1]; cc <- inc[e[2], 2]
      if (i == k || bb == cc || cc %in% tb[[i]] || bb %in% tb[[k]]) next
      B <- bm[[bb]]; B <- B[B != i]; C <- bm[[cc]]; C <- C[C != k]
      Bo <- B[!B %in% C]; Co <- C[!C %in% B]
      Li <- tabulate(unlist(bm[tb[[i]]], use.names = FALSE), N); Lk <- tabulate(unlist(bm[tb[[k]]], use.names = FALSE), N)
      d <- sum(ex(Li[Bo] - 1L) - ex(Li[Bo]) + ex(Lk[Bo] + 1L) - ex(Lk[Bo])) +
           sum(ex(Li[Co] + 1L) - ex(Li[Co]) + ex(Lk[Co] - 1L) - ex(Lk[Co]))
      if (d > 0L) next
      excess <- excess + d
      inc[e[1], 2] <- cc; inc[e[2], 2] <- bb
      tb[[i]][tb[[i]] == bb] <- cc; tb[[k]][tb[[k]] == cc] <- bb
      bm[[bb]][bm[[bb]] == i] <- k; bm[[cc]][bm[[cc]] == k] <- i
    }
    if (excess > 0L) stop("no design in which every pair of treatments shares at most one block was found; ",
                          "use repeated_pairs = TRUE")
    A <- matrix(0, N, J); A[inc] <- 1
    if (max(components_of(A)) == 1) return(A)
  }
  stop("no connected design without repeated pairs was drawn in ", max_tries, " tries")
}

# Move observations out of excluded pairs by swaps with observations elsewhere, choosing each time the
# admissible swap that raises the criterion least.
repair_excluded <- function(A, allowed, frozen, rho, zeta) {
  bad <- which(A == 1 & !allowed, arr.ind = TRUE)
  for (r in seq_len(nrow(bad))) {
    i <- bad[r, 1]; b <- bad[r, 2]
    inc <- which(A == 1, arr.ind = TRUE)
    ok <- inc[, 2] != b & A[cbind(rep(i, nrow(inc)), inc[, 2])] == 0 & allowed[cbind(rep(i, nrow(inc)), inc[, 2])] &
      A[cbind(inc[, 1], rep(b, nrow(inc)))] == 0 & allowed[cbind(inc[, 1], rep(b, nrow(inc)))]
    if (!is.null(frozen)) ok <- ok & !frozen[inc]
    cand <- inc[ok, , drop = FALSE]
    if (!nrow(cand)) stop("cannot move treatment ", rownames(A)[i], " out of block ", colnames(A)[b],
                          " without breaking the replicates, block sizes or other exclusions")
    if (nrow(cand) > 200) cand <- cand[sample.int(nrow(cand), 200), , drop = FALSE]
    qs <- apply(cand, 1, function(kc) { B <- A; B[i, b] <- 0; B[kc[1], kc[2]] <- 0; B[i, kc[2]] <- 1; B[kc[1], b] <- 1
      crit(B, rho, zeta) })
    kc <- cand[which.min(qs), ]
    A[i, b] <- 0; A[kc[1], kc[2]] <- 0; A[i, kc[2]] <- 1; A[kc[1], b] <- 1
  }
  A
}

#' Improve a design
#'
#' Improves an existing design by swapping treatments between blocks, keeping
#' every treatment's replicates and every block's size. Pairs given in
#' \code{keep} stay where they are, and pairs given in \code{exclude} are not used;
#' if the design already uses an excluded pair, that observation is moved first.
#' Optional observations are chosen again for the improved design.
#'
#' @param x An \code{ibd_design}, or anything \code{\link{ibd_design}} accepts.
#' @param keep,exclude Treatment-block pairs to keep in place or to avoid, as in
#'   \code{\link{ibd_plan}}.
#' @inheritParams ibd_plan
#' @return The improved \code{ibd_design}. \code{$info$changes} lists the
#'   observations removed and added, and \code{$info$start_V} the starting
#'   average variance.
#' @examples
#' set.seed(2)
#' d <- ibd_design(list(c(1, 2, 3), c(1, 2, 4), c(1, 2, 5), c(3, 4, 6), c(5, 6, 3), c(4, 5, 6)))
#' ibd_improve(d, seed = 1)
#' @export
ibd_improve <- function(x, keep = NULL, exclude = NULL, bound = TRUE, starts = 4L, proposals = 20000L, seed = NULL) {
  if (!inherits(x, "ibd_design")) x <- ibd_design(x, bound = FALSE)
  A0 <- x$incidence; tl <- rownames(A0); bl <- colnames(A0); N <- nrow(A0); J <- ncol(A0)
  rho <- x$rho; zeta <- x$zeta
  kp <- pair_mask(keep, tl, bl, "keep"); excl <- pair_mask(exclude, tl, bl, "exclude")
  if (!is.null(kp) && any(kp & A0 == 0)) {
    k <- which(kp & A0 == 0, arr.ind = TRUE)[1, ]
    stop("treatment ", tl[k[1]], " is not in block ", bl[k[2]], ", so that pair cannot be kept")
  }
  allowed <- if (is.null(excl)) NULL else !excl
  opt <- if (is.null(x$optional)) rep(0, J) else colSums(x$optional)
  start_V <- 2 * crit(A0, rho, zeta) / (N - 1)
  with_seed(seed, {
    A <- if (!is.null(allowed) && any(A0 == 1 & !allowed)) repair_excluded(A0, allowed, kp, rho, zeta) else A0
    if (!is.finite(crit(A, rho, zeta))) stop("the design is disconnected; use ibd_plan() to build a connected one")
    sd <- stream_seed()
    res <- future.apply::future_lapply(seq_len(starts), function(s)
      swap_search(unname(A), rho, zeta, proposals, allowed = allowed, frozen = kp), future.seed = sd)
    B <- res[[which.min(vapply(res, `[[`, 0, "Q"))]]$A
    dimnames(B) <- dimnames(A0)
    optm <- NULL
    if (sum(opt) > 0) {
      al2 <- if (is.null(allowed)) NULL else allowed
      g <- greedy_add(unname(B), opt, al2, rho, zeta)
      optm <- matrix(FALSE, N, J, dimnames = dimnames(A0)); optm[g$pairs] <- TRUE
    }
  })
  rm_ <- which(A0 == 1 & B == 0, arr.ind = TRUE); ad_ <- which(A0 == 0 & B == 1, arr.ind = TRUE)
  changes <- list(removed = data.frame(treatment = tl[rm_[, 1]], block = bl[rm_[, 2]], stringsAsFactors = FALSE),
                  added = data.frame(treatment = tl[ad_[, 1]], block = bl[ad_[, 2]], stringsAsFactors = FALSE))
  d <- new_design(B, optional = optm, rho = rho, zeta = zeta,
                  info = list(changes = changes, start_V = start_V, keep = kp, exclude = excl))
  d$bound <- if (!is.null(x$bound)) x$bound else if (bound) design_bound(B, rho, zeta) else NULL
  d
}

#' Add observations to a design
#'
#' Finds the best observations to add to an existing design: each addition puts a
#' treatment into a block where it lowers the average variance of a treatment
#' difference most, given the design and the additions already chosen. Use it to
#' decide, for example, which treatment a block should take if it can take one
#' more.
#'
#' @param x An \code{ibd_design}, or anything \code{\link{ibd_design}} accepts.
#' @param n Number of observations to add: to each block in \code{blocks}, or in
#'   total when \code{blocks} is \code{NULL} (then they go wherever they help
#'   most).
#' @param blocks Labels of the blocks that receive observations, or \code{NULL}.
#' @param exclude Treatment-block pairs that must not be used, as in
#'   \code{\link{ibd_plan}}.
#' @param optional If \code{TRUE}, the additions are recorded as optional
#'   observations (they may or may not happen) rather than added to the design.
#' @param bound If \code{TRUE}, compute the lower bound for the extended design.
#' @return The extended \code{ibd_design}; \code{$info$added} lists the additions
#'   in the order chosen, with the average variance after each.
#' @examples
#' d <- ibd_plan(treatments = 12, blocks = 6, block_size = 4, seed = 1, bound = FALSE)
#' ibd_extend(d, n = 1, blocks = c("2", "5"), bound = FALSE)
#' @export
ibd_extend <- function(x, n = 1, blocks = NULL, exclude = NULL, optional = FALSE, bound = TRUE) {
  if (!inherits(x, "ibd_design")) x <- ibd_design(x, bound = FALSE)
  if (!whole(n) || length(n) != 1 || n < 1) stop("'n' must be a positive whole number")
  A <- x$incidence; tl <- rownames(A); bl <- colnames(A); N <- nrow(A); J <- ncol(A)
  excl <- pair_mask(exclude, tl, bl, "exclude")
  allowed <- matrix(TRUE, N, J)
  if (!is.null(excl)) allowed <- allowed & !excl
  if (!is.null(x$optional)) allowed <- allowed & !x$optional
  if (is.null(blocks)) { slots <- rep(n, J); total <- n } else {
    j <- match(as.character(blocks), bl)
    if (anyNA(j)) stop("unknown blocks: ", paste(blocks[is.na(j)], collapse = ", "))
    slots <- rep(0, J); slots[j] <- n; total <- NULL
  }
  g <- greedy_add(unname(A), slots, allowed, x$rho, x$zeta, total = total)
  if (!nrow(g$pairs)) stop("no admissible observation to add")
  added <- added_table(g, tl, bl, N)
  if (optional) {
    optm <- if (is.null(x$optional)) matrix(FALSE, N, J, dimnames = dimnames(A)) else x$optional
    optm[g$pairs] <- TRUE
    d <- new_design(A, optional = optm, rho = x$rho, zeta = x$zeta, bound = x$bound, info = list(added = added))
  } else {
    B <- A; B[g$pairs] <- 1
    d <- new_design(B, optional = x$optional, rho = x$rho, zeta = x$zeta, info = list(added = added))
    if (bound) d$bound <- design_bound(B, x$rho, x$zeta)
  }
  d
}
