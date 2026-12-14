# Functions on replicate and block-size vectors and bare incidence matrices, used by the paper checks
# (validate_theory.R, validate_general.R) and the tests. The user-facing functions are in design.R, plan.R,
# bound.R and enumerate.R.

check_margins <- function(reps, sizes) {
  if (!is.numeric(reps) || !is.numeric(sizes) || anyNA(reps) || anyNA(sizes))
    stop("'reps' and 'sizes' must be numeric vectors without missing values")
  if (any(reps < 1) || any(sizes < 1) || any(reps != round(reps)) || any(sizes != round(sizes)))
    stop("replications and block sizes must be positive integers")
  if (sum(reps) != sum(sizes))
    stop("the replications (", sum(reps), " observations) and block sizes (", sum(sizes), ") must add to the same total")
  if (max(reps) > length(sizes)) stop("a replication exceeds the number of blocks")
  if (max(sizes) > length(reps)) stop("a block size exceeds the number of treatments")
  invisible(TRUE)
}

as_incidence <- function(x) {
  if (is.data.frame(x) || (is.matrix(x) && ncol(x) == 2 && !all(x %in% c(0, 1)))) {
    x <- as.data.frame(x)
    if (ncol(x) != 2) stop("a data frame must have two columns: treatment and block")
    tf <- factor(x[[1]]); bf <- factor(x[[2]])
    A <- matrix(0, nlevels(tf), nlevels(bf), dimnames = list(levels(tf), levels(bf)))
    idx <- cbind(as.integer(tf), as.integer(bf))
    if (anyDuplicated(idx)) stop("a treatment appears more than once in the same block (designs must be binary)")
    A[idx] <- 1
    return(A)
  }
  A <- as.matrix(x)
  storage.mode(A) <- "double"
  if (!all(A %in% c(0, 1))) stop("an incidence matrix must contain only 0 and 1")
  if (any(rowSums(A) == 0)) stop("every treatment must appear in at least one block")
  if (any(colSums(A) == 0)) stop("every block must contain at least one treatment")
  A
}

paper_Q <- function(A, rho = 0, zeta = 0) {
  A <- as_incidence(A)
  n <- max(length(rho), length(zeta)); rho <- rep_len(rho, n); zeta <- rep_len(zeta, n)
  if (any(rho < 0) || any(zeta < 0)) stop("'rho' and 'zeta' must be nonnegative")
  vapply(seq_len(n), function(k) design_Q(A, rho[k], zeta[k]), 0)
}

paper_V <- function(A, rho = 0, zeta = 0) {
  A <- as_incidence(A)
  2 * paper_Q(A, rho, zeta) / (nrow(A) - 1)
}

paper_bound <- function(reps, sizes, rho = 0, zeta = 0, N = length(reps), method = c("auto", "closed", "general"), ...) {
  check_margins(reps, sizes)
  method <- match.arg(method)
  if (length(rho) != 1 || length(zeta) != 1 || rho < 0 || zeta < 0) stop("'rho' and 'zeta' must be single nonnegative numbers")
  equal <- length(unique(reps)) == 1 && length(unique(sizes)) == 1
  if (method == "auto") method <- if (equal) "closed" else "general"
  if (method == "closed") {
    if (!equal) stop("the closed form needs equal replications and equal block sizes")
    r <- reps[1]; m <- sizes[1]
    if (r < 2 || m < 2) stop("the closed form needs replication and block size of at least two")
    out <- do.call(rbind, lapply(N, function(n) {
      h <- r + zeta; theta <- r * m / (h * (m + rho))
      tf <- tree_floor(n, r, m, theta)
      q <- n / h * tf$F
      if (rho == 0 && zeta == 0 && abs(n * r / m - round(n * r / m)) < 1e-8) q <- max(q, trace_rank_floor(n, r, m))
      data.frame(N = n, rho = rho, zeta = zeta, bound_Q = q, truncation = tf$k)
    }))
  } else {
    out <- general_floor(reps, sizes, rho, zeta, Ns = N, ...)
    out <- out[, c("N", "rho", "zeta", "bound_Q", "truncation")]
  }
  out$bound_V <- 2 * out$bound_Q / (out$N - 1)
  out$method <- method
  class(out) <- c("paper_bound", "data.frame")
  out
}

paper_certify <- function(A, bound) {
  A <- as_incidence(A)
  if (!inherits(bound, "paper_bound")) stop("'bound' must come from paper_bound()")
  row <- bound[bound$N == nrow(A), , drop = FALSE]
  if (nrow(row) != 1) stop("the bound was not computed at N = ", nrow(A))
  q <- design_Q(A, row$rho, row$zeta)
  data.frame(N = nrow(A), rho = row$rho, zeta = row$zeta, Q = q, bound_Q = row$bound_Q,
             certificate = 100 * (q / row$bound_Q - 1))
}

allowed_list <- function(allowed, N, J) {
  if (is.null(allowed)) return(NULL)
  if (is.matrix(allowed)) {
    if (!identical(dim(allowed), c(as.integer(N), as.integer(J)))) stop("'allowed' must be an N x J logical matrix")
    return(lapply(seq_len(N), function(i) which(allowed[i, ])))
  }
  if (is.list(allowed) && length(allowed) == N) return(lapply(allowed, as.integer))
  stop("'allowed' must be an N x J logical matrix or a list of permitted blocks for each treatment")
}

allowed_matrix <- function(allowed, N, J) {
  if (is.null(allowed)) return(NULL)
  if (is.matrix(allowed)) return(allowed)
  M <- matrix(FALSE, N, J); for (i in seq_len(N)) M[i, allowed[[i]]] <- TRUE; M
}

paper_construct <- function(reps, sizes, rho = 0, zeta = 0, proposals = 20000L, start = c("farthest", "random"),
                          allowed = NULL, same_size = FALSE) {
  check_margins(reps, sizes)
  start <- match.arg(start)
  if (start == "random" && !is.null(allowed)) stop("'allowed' is supported with start = \"farthest\"")
  A0 <- if (start == "farthest") paper_deal(reps, sizes, allowed) else paper_random(reps, sizes)
  sw <- paper_swap(A0, rho, zeta, proposals, allowed = allowed, same_size = same_size)
  list(A = sw$A, Q = sw$Q, start_Q = design_Q(A0, rho, zeta))
}

paper_deal <- function(reps, sizes, allowed = NULL) {
  check_margins(reps, sizes)
  deal_farthest(reps, sizes, allowed_list(allowed, length(reps), length(sizes)))
}

paper_random <- function(reps, sizes) {
  check_margins(reps, sizes)
  random_design(reps, sizes)
}

paper_swap <- function(A, rho = 0, zeta = 0, proposals = 20000L, allowed = NULL, same_size = FALSE) {
  A <- as_incidence(A)
  if (!is.finite(design_Q(A, rho, zeta))) stop("the starting design must be connected")
  swap_search(A, rho, zeta, proposals, same_size = same_size,
              allowed = allowed_matrix(allowed, nrow(A), ncol(A)))
}

paper_optimize <- function(reps, sizes, rho = 0, zeta = 0, bound = NULL, target = 1, starts = 4L, max_starts = 40L,
                         proposals = 20000L, allowed = NULL, same_size = FALSE, seed = TRUE) {
  check_margins(reps, sizes)
  if (is.null(bound)) bound <- paper_bound(reps, sizes, rho, zeta)
  bq <- bound$bound_Q[bound$N == length(reps)]
  if (length(bq) != 1) stop("the bound was not computed at N = ", length(reps))
  best <- NULL; used <- 0L
  while (used < max_starts) {
    k <- min(starts, max_starts - used)
    res <- future.apply::future_lapply(seq_len(k), function(i)
      paper_construct(reps, sizes, rho, zeta, proposals, allowed = allowed, same_size = same_size),
      future.seed = if (isTRUE(seed)) TRUE else seed + used)
    used <- used + k
    q <- vapply(res, `[[`, 0, "Q")
    if (is.null(best) || min(q) < best$Q) best <- res[[which.min(q)]]
    if (100 * (best$Q / bq - 1) <= target) break
  }
  cert <- 100 * (best$Q / bq - 1)
  list(A = best$A, Q = best$Q, bound = bound, certificate = cert, starts = used, reached = cert <= target)
}

paper_diagnose <- function(A) {
  A <- as_incidence(A); N <- nrow(A); J <- ncol(A); r <- rowSums(A); m <- colSums(A)
  g <- igraph::graph_from_biadjacency_matrix(A)
  lam <- tcrossprod(A); diag(lam) <- 0
  # Chains: from each block of size two, walk in both directions through vertices of
  # degree two (blocks of size two, treatments replicated twice) until a vertex of
  # another degree is reached.
  deg <- c(r, m)                                # vertices 1..N treatments, N+1..N+J blocks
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
  pl <- do.call(rbind, lapply(sort(unique(r)), function(rr)
    data.frame(replication = rr, treatments = sum(r == rr), mean_block_size = sum(A[r == rr, , drop = FALSE] %*% m) / sum(A[r == rr, ]))))
  list(N = N, J = J, connected = igraph::is_connected(g),
       repeated_pairs = sum(lam[upper.tri(lam)] >= 2), max_concurrence = max(lam),
       chains = ch, chain_bound = cb, placement = pl)
}

paper_enumerate <- function(reps, sizes, rho = 0, zeta = 0, repeated_pairs = TRUE, keep = c("best", "values", "all"),
                          max_designs = Inf, method = c("auto", "general", "replication2")) {
  check_margins(reps, sizes)
  keep <- match.arg(keep); method <- match.arg(method)
  if (method == "replication2" && any(reps != 2)) stop("method \"replication2\" needs every treatment replicated twice")
  if (length(sizes) > 64 || (method != "replication2" && !all(reps == 2) && length(reps) > 64))
    stop("exhaustive enumeration supports at most 64 blocks (and 64 treatments unless every treatment is replicated twice)")
  if (all(reps == 2) && method != "general" && max(sizes) > 8 && repeated_pairs)
    stop("with repeated pairs, replication-two enumeration supports block sizes up to 8")
  n <- max(length(rho), length(zeta)); rho <- rep_len(rho, n); zeta <- rep_len(zeta, n)
  if (any(rho < 0) || any(zeta < 0)) stop("'rho' and 'zeta' must be nonnegative")
  rv <- sort(unique(reps)); kv <- sort(unique(sizes))
  out <- .enumerate_cpp(as.integer(rv), as.integer(tabulate(match(reps, rv), length(rv))),
                        as.integer(kv), as.integer(tabulate(match(sizes, kv), length(kv))),
                        repeated_pairs, rho, zeta, keep != "best", keep == "all", as.numeric(max_designs),
                        match(method, c("auto", "general", "replication2")) - 1L)
  to_A <- function(pr) {
    t_r <- tabulate(pr[, 1], length(reps)); b_m <- tabulate(pr[, 2], length(sizes))
    rmap <- integer(length(reps)); bmap <- integer(length(sizes))
    for (rr in rv) rmap[which(t_r == rr)] <- which(reps == rr)
    for (kk in kv) bmap[which(b_m == kk)] <- which(sizes == kk)
    A <- matrix(0, length(reps), length(sizes)); A[cbind(rmap[pr[, 1]], bmap[pr[, 2]])] <- 1; A
  }
  N <- length(reps)
  best <- data.frame(rho = rho, zeta = zeta, Q = out$best_Q, V = 2 * out$best_Q / (N - 1))
  res <- list(count = out$count, best = best,
              designs = if (out$count > 0) lapply(out$best_pairs, to_A) else list(),
              complete = !out$truncated, level_count = out$level_count, stats = out$stats)
  if (keep != "best") res$values <- t(out$values)
  if (keep == "all") res$all <- lapply(out$designs, to_A)
  res
}

# Canonical form of a design (tests): equal for two designs exactly when they are isomorphic.
canonical_form <- function(A) {
  A <- as_incidence(A)
  idx <- which(A == 1, arr.ind = TRUE)
  rv <- sort(unique(rowSums(A))); kv <- sort(unique(colSums(A)))
  .canonical_form_cpp(idx, match(rowSums(A), rv) - 1L, match(colSums(A), kv) - 1L)
}
