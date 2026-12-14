# Checks for designs with unequal replication and block sizes, ported from general_experiment.R of the
# reproduction suite. Results are returned in memory; nothing is written to disk. Parallel work uses
# future.apply; choose a plan first, e.g. future::plan(future::multisession).

# 75% of treatments replicated three times and 25% twice; N/4 blocks of size five and 3N/8 of size four.
unequal_composition <- function(N) {
  stopifnot(N %% 8 == 0)
  n3 <- 3 * N / 4; n2 <- N / 4; j5 <- N / 4; j4 <- (3 * n3 + 2 * n2 - 5 * j5) / 4
  list(reps = c(rep(3, n3), rep(2, n2)), sizes = c(rep(5, j5), rep(4, j4)))
}

# ---------------------------------------------------------------------------------------------------
# Checks of the general bound. Return a data frame of checks; stop on failure.

# Power series of the tree return probabilities omega_t(i), t = 0..T, for every treatment of A,
# from first-passage generating functions on the directed edges of the incidence graph.
cover_returns <- function(A, rho = 0, zeta = 0, T = 8L) {
  N <- nrow(A); J <- ncol(A); inc <- which(A == 1, arr.ind = TRUE)
  from <- c(inc[, 1], N + inc[, 2]); to <- c(N + inc[, 2], inc[, 1]); E <- length(from)
  deg <- c(rowSums(A) + zeta, colSums(A) + rho); n <- 2L * T + 1L
  mul <- function(a, b) { out <- numeric(n); for (k in seq_len(n)) out[k] <- sum(a[seq_len(k)] * b[k:1]); out }
  inv1m <- function(a) { out <- numeric(n); out[1] <- 1; for (k in 2:n) out[k] <- sum(a[2:k] * out[(k - 1):1]); out }
  succ <- lapply(seq_len(E), function(e) which(from == to[e] & to != from[e]))
  F <- matrix(0, E, n)                                  # F[e, ] = series of the first return across edge e
  zd <- function(v) { s <- numeric(n); s[2] <- 1 / deg[v]; s }
  for (pass in seq_len(n)) {
    Fn <- F
    for (e in seq_len(E)) { X <- if (length(succ[[e]])) colSums(F[succ[[e]], , drop = FALSE]) else numeric(n)
      a <- zd(to[e]); Fn[e, ] <- mul(a, inv1m(mul(a, X))) }
    F <- Fn
  }
  t(vapply(seq_len(N), function(i) { X <- colSums(F[from == i, , drop = FALSE]); G <- inv1m(mul(zd(i), X)); G[seq(1, n, 2)] }, numeric(T + 1)))
}

cover_G <- function(A, theta, rho = 0, zeta = 0, iters = 20000L) {
  N <- nrow(A); inc <- which(A == 1, arr.ind = TRUE); z <- sqrt(theta)
  from <- c(inc[, 1], N + inc[, 2]); to <- c(N + inc[, 2], inc[, 1]); E <- length(from)
  deg <- c(rowSums(A) + zeta, colSums(A) + rho)
  rev <- match(paste(to, from), paste(from, to)); F <- numeric(E)
  vsum <- function(F) as.vector(rowsum(F, from, reorder = TRUE))       # every vertex has an edge
  for (it in seq_len(iters)) {
    Fn <- 1 / (deg[to] / z - (vsum(F)[to] - F[rev]))
    if (max(abs(Fn - F)) < 1e-14) { F <- Fn; break }
    F <- Fn
  }
  mean((1 / z) / (deg[seq_len(N)] / z - vsum(F)[seq_len(N)]))
}

# All binary designs with the given margins, up to permutations of treatments with equal replication
# (rows within such a group are generated in nondecreasing order).
enumerate_designs <- function(reps, sizes) {
  N <- length(reps); J <- length(sizes); out <- list()
  subsets <- lapply(sort(unique(reps)), function(r) t(utils::combn(J, r)))
  names(subsets) <- sort(unique(reps))
  rec <- function(i, cap, A, last) {
    if (i > N) { if (all(cap == 0)) out[[length(out) + 1L]] <<- A; return(invisible()) }
    rem <- sum(reps[i:N]); if (rem != sum(cap)) return(invisible())
    S <- subsets[[as.character(reps[i])]]
    start <- if (i > 1 && reps[i] == reps[i - 1]) last else 1L
    for (k in start:nrow(S)) { b <- S[k, ]; if (any(cap[b] == 0)) next
      A[i, b] <- 1; cap[b] <- cap[b] - 1; rec(i + 1L, cap, A, k); A[i, b] <- 0; cap[b] <- cap[b] + 1 }
  }
  rec(1L, sizes, matrix(0, N, J), 1L)
  out
}

#' @rdname validate_theory
#' @keywords internal
validate_general <- function(seed = 20261215L) {
  set.seed(seed); chk <- list()
  rec <- function(name, value, ref, ok) { chk[[length(chk) + 1L]] <<- data.frame(check = name, value = value, reference = ref, pass = ok)
    message(sprintf("%-75s %s  value %.8g  reference %.8g", name, if (ok) "pass" else "FAIL", value, ref))
    if (!ok) stop("check failed: ", name) }
  ca <- list(max_refine = 3L)                    # fewer refinements: a slightly smaller, still valid bound
  # (a) series identity and nonnegative terms, arbitrary margins
  A <- deal_farthest(c(rep(2, 18), rep(3, 4)), c(rep(3, 8), rep(4, 6)))
  for (pz in list(c(0, 0), c(0, 1), c(0.5, 0), c(0.5, 1), c(2, 0.3))) {
    rho <- pz[1]; zeta <- pz[2]; N <- nrow(A); h <- rowSums(A) + zeta; m <- colSums(A)
    P <- diag(1 / h) %*% A %*% diag(1 / (m + rho)) %*% t(A); S <- diag(sqrt(h)) %*% P %*% diag(1 / sqrt(h)); w <- 1 / sqrt(h)
    Pt <- diag(N); St <- diag(N); tot <- 0; mn <- Inf
    for (t in 0:6000) { term <- sum(diag(Pt) / h) - drop(t(w) %*% St %*% w) / N; tot <- tot + term; mn <- min(mn, term); Pt <- Pt %*% P; St <- St %*% S }
    Q <- design_Q(A, rho, zeta)
    rec(sprintf("series identity rho=%g zeta=%g", rho, zeta), tot, Q, abs(tot - Q) < 1e-6 * Q && mn > -1e-12)
    # (b) the mean term is at most eta * cbar^t; the theorem's bound holds with the design's own tree moments
    eta <- mean(1 / h); cb <- max(rowSums(A)) * max(m) / ((max(rowSums(A)) + zeta) * (max(m) + rho))
    om <- cover_returns(A, rho, zeta, T = 8L)
    St <- diag(N); ok <- TRUE
    for (t in 0:8) { ok <- ok && drop(t(w) %*% St %*% w) / N <= eta * cb^t + 1e-12; St <- St %*% S }
    rec(sprintf("mean term bound rho=%g zeta=%g", rho, zeta), 0, 0, ok)
    Pt <- diag(N); ok <- TRUE; ch <- chain_bounds(rowSums(A), m, rho, zeta, 8L)
    for (t in 0:8) { ok <- ok && all(diag(Pt) >= om[, t + 1] - 1e-12) && all(om[, t + 1] >= ch$lower[t + 1] - 1e-12) && all(om[, t + 1] <= ch$upper[t + 1] + 1e-12); Pt <- Pt %*% P }
    rec(sprintf("design >= tree >= lower chain, tree <= upper chain, rho=%g zeta=%g", rho, zeta), 0, 0, ok)
    a <- colMeans(om / h); bound <- max(cumsum(N * a - eta * cb^(0:8)))
    rec(sprintf("theorem with design tree moments rho=%g zeta=%g", rho, zeta), bound, Q, bound <= Q)
    for (th in c(0.7, 0.95, if (rho > 0 || zeta > 0) 1 else 0.999)) {
      rg <- relaxation_G(th, rowSums(A), m, rho, zeta); cg <- cover_G(A, th, rho, zeta)
      rec(sprintf("relaxation <= tree generating function rho=%g zeta=%g theta=%g", rho, zeta, th), rg, cg, rg <= cg)
    }
  }
  # (c) constant degrees: the general benchmark reproduces Theorem 1
  for (cs in list(c(2, 4, 0, 0), c(3, 4, 0.5, 0), c(2, 4, 0, 1), c(3, 4, 2, 1))) {
    r <- cs[1]; m <- cs[2]; rho <- cs[3]; zeta <- cs[4]; hh <- r + zeta; th <- r * m / (hh * (m + rho))
    b <- killed_returns(1 / r, 0, 1 / m, 0, 400); fl <- general_floor(rep(r, 80), rep(m, 80 * r / m), rho, zeta, Ns = c(80, 640), Ls = 0:45, cert_args = ca)
    for (k in 1:2) { N <- fl$N[k]; thm <- (N / hh) * max(cumsum(th^(0:400) * (b - 1 / N)))
      rec(sprintf("constant degrees r=%g m=%g rho=%g zeta=%g N=%d", r, m, rho, zeta, N), fl$bound_Q[k], thm, abs(fl$bound_Q[k] / thm - 1) < 1e-4) }
  }
  # (d) exhaustive small classes: the benchmark lies below the exact optimum
  for (cl in list(list(reps = c(rep(2, 4), 3, 3), sizes = c(4, 4, 3, 3)), list(reps = c(rep(2, 6), 3, 3), sizes = rep(3, 6)))) {
    des <- enumerate_designs(cl$reps, cl$sizes); N <- length(cl$reps)
    des <- des[is.finite(vapply(des, design_Q, 0))]                     # connected designs only
    for (pz in list(c(0, 0), c(0.5, 0), c(0, 1), c(2, 0.3))) {
      q <- vapply(des, design_Q, 0, rho = pz[1], zeta = pz[2]); opt <- min(q)
      fl <- general_floor(cl$reps, cl$sizes, pz[1], pz[2], Ns = N, Ls = 0:30, cert_args = ca)
      rec(sprintf("exhaustive N=%d (%d designs) rho=%g zeta=%g", N, length(q), pz[1], pz[2]), fl$bound_Q, opt, fl$bound_Q <= opt)
    }
  }
  do.call(rbind, chk)
}
