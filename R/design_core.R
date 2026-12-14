# Functions for designs with replication two and their block graphs, ported from
# design_core.R of the reproduction suite. In a replication-two design every
# treatment lies in two blocks, so the design is a multigraph on the blocks with
# one edge per treatment. Edge lists E are two-column matrices of one-based block
# indices, one row per treatment.

tr <- function(x) sum(diag(x))

close_enough <- function(x, y, atol = 1e-8, rtol = 1e-8) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)), all(abs(x - y) <= atol + rtol * abs(y)))
  invisible(TRUE)
}

read_edges <- function(dat) as.matrix(dat[, c("u", "v")]) + 1L

edge_H <- function(E, J = max(E), sparse = FALSE) {
  H <- Matrix::sparseMatrix(i = c(E[, 1], E[, 2]), j = c(E[, 2], E[, 1]), x = 1, dims = c(J, J))
  if (sparse) H else as.matrix(H)
}

incidence <- function(E, J = max(E)) {
  N <- nrow(E); A <- matrix(0, N, J)
  A[cbind(rep(seq_len(N), 2), c(E[, 1], E[, 2]))] <- 1
  stopifnot(all(rowSums(A) == 2))
  A
}

connected <- function(E, J = max(E)) {
  g <- igraph::make_empty_graph(J, directed = FALSE)
  g <- igraph::add_edges(g, as.vector(t(E)))
  igraph::is_connected(g)
}

assert_graph <- function(E, d = NULL, require_simple = TRUE) {
  stopifnot(ncol(E) == 2, all(E > 0), all(E[, 1] != E[, 2]), connected(E))
  if (require_simple) stopifnot(!anyDuplicated(paste(pmin(E[, 1], E[, 2]), pmax(E[, 1], E[, 2]))))
  if (!is.null(d)) stopifnot(all(tabulate(c(E), nbins = length(d)) == d))
  invisible(TRUE)
}

# Criterion of a connected binary incidence matrix, arbitrary replication and block sizes.
full_Q <- function(A, rho = 0, zeta = 0) {
  N <- nrow(A); d <- colSums(A); r <- rowSums(A)
  C <- diag(r + zeta, nrow = N) - tcrossprod(sweep(A, 2, sqrt(d + rho), "/"))
  if (rho == 0 && zeta == 0) {
    ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
    stopifnot(abs(utils::tail(ev, 1)) < 1e-7, min(utils::head(ev, -1)) > 0)
    return(sum(1 / utils::head(ev, -1)))
  }
  V <- chol2inv(chol(C)); tr(V) - sum(V) / N
}

# Fixed-effects criterion of a replication-two design from its block graph.
fixed_Q <- function(E) {
  H <- edge_H(E); d <- rowSums(H); J <- length(d); N <- nrow(E)
  L <- diag(J) - H / sqrt(outer(d, d)); ev <- eigen(L, symmetric = TRUE, only.values = TRUE)$values
  stopifnot(abs(utils::tail(ev, 1)) < 1e-7, min(utils::head(ev, -1)) > 0)
  (N - J) / 2 + sum(1 / utils::head(ev, -1))
}

# Criterion of a replication-two design computed in the block space.
dual_Q <- function(E, rho = 0, zeta = 0) {
  if (rho == 0 && zeta == 0) return(fixed_Q(E))
  H <- edge_H(E); d <- rowSums(H); J <- length(d); N <- nrow(E); h <- 2 + zeta
  K <- diag(d, nrow = J) + H; M <- diag(d + rho, nrow = J) - K / h
  V <- chol2inv(chol(M)); (N - 1) / h + sum(V * (K - tcrossprod(d) / N)) / h^2
}

# Return probabilities at times 2t, t = 0..T, of the simple random walk on the
# infinite tree in which treatments have degree r and blocks degree m.
return_probs <- function(r, m, T = 256L) {
  stopifnot(r >= 2, m >= 2, T >= 0)
  q <- numeric(2 * T + 2L); q[1] <- 1; out <- numeric(T + 1L); out[1] <- 1
  if (T == 0) return(out)
  for (s in seq_len(2 * T)) {
    new <- numeric(length(q)); new[2] <- q[1]
    k <- seq_len(s); d <- ifelse(k %% 2 == 1, m, r)
    new[k] <- new[k] + q[k + 1L] / d
    new[k + 2L] <- new[k + 2L] + q[k + 1L] * (1 - 1 / d)
    q <- new; if (s %% 2 == 0) out[s / 2 + 1L] <- q[1]
  }
  out
}

# Closed-form floor for equal replication r and block size m (the paper's main
# bound in the equal-margin case). theta < 1 gives the attenuated version.
tree_floor <- function(N, r, m, theta = 1) {
  T <- 32L
  repeat {
    b <- return_probs(r, m, T)
    if (utils::tail(b, 1) <= 1 / N) break
    T <- T * 2L
    if (T > 2^17) stop("Truncation too large; degenerate graph.")
  }
  v <- cumsum(theta^(seq_along(b) - 1L) * (b - 1 / N)); k <- which.max(v) - 1L
  list(F = v[k + 1L], Q = N / r * v[k + 1L], k = k, b = b)
}

# Trace and rank bounds for equal replication r and block size m.
trace_rank_floor <- function(N, r, m) {
  J <- N * r / m; stopifnot(abs(J - round(J)) < 1e-8)
  trace <- (N - 1)^2 / (N * r - J)
  rank <- if (J < N) (N - J) / r + (J - 1)^2 / (J * (r - 1)) else trace
  c(trace = trace, rank = rank)
}

# Bound 2, then the dual transformation (bound 6), Dean & Lewis (1984), pp. 279-280.
# Only apply this comparison within the scope of the concurrence restriction.
conniffe_stone <- function(v, r, k) {
  u <- v * (k - 1) / (k * (v - 1)); alpha <- (r * (k - 1) / (v - 1)) %% 1
  if (alpha < 1e-12 || 1 - alpha < 1e-12) return(u)
  S2 <- v * alpha * (1 - alpha) / ((v - 2) * r^2 * k^2); S <- sqrt(S2)
  u / (1 + (v - 2) * S2 / ((u + (v - 2) * S) * (u - S)))
}

dean_lewis_dual <- function(N, r, m) {
  J <- N * r / m; stopifnot(J > 2, J < N)
  U2 <- conniffe_stone(J, m, r); (N - 1) / (N - J + (J - 1) / U2)
}

# Sparse two-column inverse update for a switch; avoids subtracting large traces near the crossing.
switch_delta <- function(E, sw, rho, zeta = 0) {
  J <- max(E); N <- nrow(E); h <- 2 + zeta; H <- edge_H(E, J, TRUE); d <- as.numeric(Matrix::rowSums(H))
  M <- Matrix::forceSymmetric(Matrix::Diagonal(J, rho + (h - 1) * d / h) - H / h)
  u <- sw[1]; v <- sw[2]; x <- sw[3]; y <- sw[4]
  U <- matrix(0, J, 2); U[c(u, x), 1] <- c(1, -1); U[c(y, v), 2] <- c(1, -1)
  V <- as.matrix(Matrix::solve(M, U)); R <- solve(matrix(c(0, -h, -h, 0), 2) + crossprod(U, V))
  W <- crossprod(V, (d + rho) * V); zz <- crossprod(V, d)
  -sum(R * t(W)) / h + drop(crossprod(zz, R %*% zz)) / (N * h^2)
}

apply_switch <- function(E, sw) {
  u <- sw[1]; v <- sw[2]; x <- sw[3]; y <- sw[4]
  index <- function(a, b) which((E[, 1] == a & E[, 2] == b) | (E[, 1] == b & E[, 2] == a))
  i <- index(u, v); j <- index(x, y); stopifnot(length(i) == 1, length(j) == 1)
  E[i, ] <- c(u, y); E[j, ] <- c(x, v); E
}

reference_file <- function(name) {
  f <- system.file("extdata", "reference", name, package = "sparseIBD")
  if (!nzchar(f)) stop("reference file not found: ", name)
  f
}

load_base <- function() {
  E <- read_edges(utils::read.csv(reference_file("switch_base_edges.csv")))
  sw <- as.integer(unlist(utils::read.csv(reference_file("switch_definition.csv"))[1, ])) + 1L
  list(E = E, sw = sw[1:4], twist = sw[5:6])
}

cyclic_lift <- function(E, k, twist) {
  J <- max(E)
  do.call(rbind, lapply(seq_len(k) - 1L, function(i) {
    G <- E + i * J
    ix <- which((E[, 1] == twist[1] & E[, 2] == twist[2]) | (E[, 1] == twist[2] & E[, 2] == twist[1]))
    stopifnot(length(ix) == 1)
    G[ix, 2] <- E[ix, 2] + ((i + 1L) %% k) * J
    G
  }))
}

# Native R generation of regular block graphs. The switch chain is not claimed to be uniform.
regular_seed <- function(J, m) {
  stopifnot(J > m, J * m %% 2 == 0)
  E <- do.call(rbind, lapply(seq_len(m %/% 2), function(k) cbind(seq_len(J), (seq_len(J) - 1L + k) %% J + 1L)))
  if (m %% 2 == 1) E <- rbind(E, cbind(seq_len(J / 2), seq_len(J / 2) + J / 2))
  assert_graph(E, rep(m, J)); E
}

rewire_edges <- function(E, attempts, split = NULL) {
  J <- max(E); N <- nrow(E); H <- edge_H(E, J)
  if (!is.null(split)) { ix <- E[, 1] > split; E[ix, ] <- E[ix, 2:1, drop = FALSE] }
  for (ii in seq_len(attempts)) {
    ij <- sample.int(N, 2L); u <- E[ij[1], 1]; v <- E[ij[1], 2]; x <- E[ij[2], 1]; y <- E[ij[2], 2]
    if (is.null(split) && sample.int(2, 1) == 2) { tmp <- x; x <- y; y <- tmp }
    if (length(unique(c(u, v, x, y))) != 4 || H[u, y] > 0 || H[x, v] > 0) next
    H[u, v] <- H[v, u] <- H[x, y] <- H[y, x] <- 0; H[u, y] <- H[y, u] <- H[x, v] <- H[v, x] <- 1
    E[ij[1], ] <- c(u, y); E[ij[2], ] <- c(x, v)
  }
  E
}

randomize_connected <- function(E, attempts, split = NULL) {
  for (i in seq_len(100L)) { out <- rewire_edges(E, attempts, split); if (connected(out)) return(out) }
  stop("No connected graph obtained after 100 starts")
}

# A-optimal local search on regular block graphs, exact rank-two acceptance.
greedy_A <- function(E, attempts) {
  J <- max(E); N <- nrow(E); H <- edge_H(E, J); m <- rowSums(H)[1]; stopifnot(all(rowSums(H) == m))
  R <- solve(diag(J) - H / m + matrix(1 / J, J, J)); n_accept <- 0L
  for (ii in seq_len(attempts)) {
    ij <- sample.int(N, 2); u <- E[ij[1], 1]; v <- E[ij[1], 2]; x <- E[ij[2], 1]; y <- E[ij[2], 2]
    if (sample.int(2, 1) == 2) { tmp <- x; x <- y; y <- tmp }
    if (length(unique(c(u, v, x, y))) != 4 || H[u, y] > 0 || H[x, v] > 0) next
    V <- cbind(R[, u] - R[, x], R[, y] - R[, v])
    S <- matrix(c(0, -m, -m, 0), 2) + rbind(V[u, ] - V[x, ], V[y, ] - V[v, ]); if (abs(det(S)) < 1e-10) next
    T <- solve(S); dq <- -sum(T * crossprod(V)); if (dq >= -1e-10) next
    enew <- E; enew[ij[1], ] <- c(u, y); enew[ij[2], ] <- c(x, v); if (!connected(enew, J)) next
    R <- R - V %*% T %*% t(V); H[u, v] <- H[v, u] <- H[x, y] <- H[y, x] <- 0; H[u, y] <- H[y, u] <- H[x, v] <- H[v, x] <- 1
    E <- enew; n_accept <- n_accept + 1L
    if (n_accept %% 100L == 0) R <- solve(diag(J) - H / m + matrix(1 / J, J, J))
  }
  E
}

# Chain core: E is in the randomized order in which edges receive subdivisions.
subdivide <- function(E, s, ninsert = 120L) {
  stopifnot(s >= 1, s <= ninsert, s <= nrow(E)); j <- max(E); lens <- integer(s); out <- vector("list", s + 1L)
  for (i in seq_len(s)) {
    k <- ninsert %/% s + as.integer(i <= ninsert %% s); ins <- j + seq_len(k); j <- j + k
    p <- c(E[i, 1], ins, E[i, 2]); out[[i]] <- cbind(utils::head(p, -1), utils::tail(p, -1)); lens[i] <- k + 1L
  }
  out[[s + 1L]] <- E[-seq_len(s), , drop = FALSE]
  list(E = do.call(rbind, out), lens = lens)
}
