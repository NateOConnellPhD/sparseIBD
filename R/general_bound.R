# Finite-design bound for arbitrary treatment replications and block sizes, with fixed or random block
# effects (rho = sigma^2 / sigma_beta^2) and an optional treatment prior (zeta = sigma^2 / sigma_alpha^2).
# Ported from general_bound.R of the reproduction suite. Linear programs use Rglpk, second-order cone
# programs ECOSolveR. Nothing is written to disk.

# ---------------------------------------------------------------------------------------------------
# Criterion Q_{rho,zeta}(A) = tr[P_N (C_rho + zeta I)^{-1}]; generalized inverse at rho = zeta = 0.
design_Q <- function(A, rho = 0, zeta = 0) {
  N <- nrow(A); m <- colSums(A); r <- rowSums(A)
  C <- diag(r + zeta, N) - tcrossprod(sweep(A, 2, sqrt(m + rho), "/"))
  if (rho == 0 && zeta == 0) {
    ev <- eigen(C, symmetric = TRUE, only.values = TRUE)$values
    if (ev[N - 1] < 1e-9) return(Inf)
    return(sum(1 / ev[-N]))
  }
  V <- chol2inv(chol(C)); sum(diag(V)) - sum(V) / N
}

# ---------------------------------------------------------------------------------------------------
# Return probabilities at times 2t of the distance-from-start chain of the terminated walk on a tree.
# At a treatment (even distance > 0) the chain moves in with probability t_in and stops with probability
# t_kill; at a block (odd distance) it moves in with probability b_in and stops with probability b_kill;
# otherwise it moves out. From the root it stops with probability t_kill or moves to distance one.
killed_returns <- function(t_in, t_kill, b_in, b_kill, T) {
  q <- numeric(2 * T + 3); q[1] <- 1; out <- numeric(T + 1); out[1] <- 1
  for (s in seq_len(2 * T)) {
    new <- numeric(length(q)); new[2] <- q[1] * (1 - t_kill)
    k <- seq_len(s); odd <- k %% 2 == 1
    pin <- ifelse(odd, b_in, t_in); pkill <- ifelse(odd, b_kill, t_kill)
    new[k] <- new[k] + q[k + 1] * pin
    new[k + 2] <- new[k + 2] + q[k + 1] * (1 - pin - pkill)
    q <- new
    if (s %% 2 == 0) out[s / 2 + 1] <- q[1]
  }
  out
}

# Lower and upper return-probability chains for designs with the given replication and size ranges.
chain_bounds <- function(reps, sizes, rho = 0, zeta = 0, T = 250L) {
  rM <- max(reps); rm <- min(reps); M <- max(sizes); mm <- min(sizes)
  list(lower = killed_returns(1 / (rM + zeta), zeta / (rm + zeta), 1 / (M + rho), rho / (mm + rho), T),
       upper = killed_returns(1 / (rm + zeta), zeta / (rM + zeta), 1 / (mm + rho), rho / (M + rho), T))
}

# All nondecreasing k-tuples (multisets) from the vector v.
multisets <- function(v, k) {
  if (k == 0) return(matrix(v[0], 1, 0))
  do.call(rbind, lapply(seq_along(v), function(i) cbind(v[i], multisets(v[i:length(v)], k - 1))))
}

# Treatment types: a replication together with the multiset of the sizes of its blocks.
treatment_types <- function(reps, sizes) {
  sv <- sort(unique(sizes)); out <- list()
  for (rr in sort(unique(reps))) {
    ms <- multisets(sv, rr)
    for (k in seq_len(nrow(ms))) out[[length(out) + 1L]] <- list(r = rr, sizes = ms[k, ])
  }
  out
}

# Linear constraints on type proportions x: proportions of each replication and incidences of each size.
type_constraints <- function(reps, sizes, types) {
  N <- length(reps); sv <- sort(unique(sizes)); rv <- sort(unique(reps))
  Arep <- t(vapply(rv, function(rr) vapply(types, function(tp) as.numeric(tp$r == rr), 0), numeric(length(types))))
  Asz <- t(vapply(sv, function(s) vapply(types, function(tp) sum(tp$sizes == s), 0), numeric(length(types))))
  list(A = rbind(Arep, Asz), b = c(vapply(rv, function(rr) sum(reps == rr), 0), sv * vapply(sv, function(s) sum(sizes == s), 0)) / N)
}

# Bounds on a_1 = N^{-1} sum_i h_i^{-2} sum_{j in i} 1/(m_j + rho) over all designs. The type proportions of
# every design lie in the polytope {x >= 0 : A x = b}, so the minimum and maximum of the linear function over
# the polytope bound a_1 below and above (the polytope may also contain proportions of no connected design).
# The returned values are certified from the solver's dual multipliers y by weak duality with 0 <= x <= 1:
# min >= b'y + sum_i min(c_i - (A'y)_i, 0) and max <= b'y + sum_i max(c_i - (A'y)_i, 0), less rounding margins.
first_moment_range <- function(reps, sizes, rho = 0, zeta = 0) {
  types <- treatment_types(reps, sizes); tc <- type_constraints(reps, sizes, types)
  cf <- vapply(types, function(tp) sum(1 / (tp$sizes + rho)) / (tp$r + zeta)^2, 0)
  bound <- function(mx) {
    res <- Rglpk::Rglpk_solve_LP(cf, tc$A, rep("==", nrow(tc$A)), tc$b, max = mx)
    if (res$status != 0) stop("type linear program failed")
    y <- res$auxiliary$dual; red <- cf - drop(crossprod(tc$A, y))
    err <- 1e-12 * (sum(abs(tc$b * y)) + sum(abs(cf)) + sum(abs(crossprod(abs(tc$A), abs(y)))))
    if (mx) sum(tc$b * y) + sum(pmax(red, 0)) + err else sum(tc$b * y) + sum(pmin(red, 0)) - err
  }
  c(bound(FALSE), bound(TRUE))
}

# ---------------------------------------------------------------------------------------------------
# Convex relaxation: a design-free lower bound on G(theta) = sum_t theta^t a_t(A), where
# a_t(A) = N^{-1} sum_i omega_t(i)/(r_i + zeta) and omega_t(i) is the 2t-step return probability of the
# terminated walk on the covering tree. Solved as a second-order cone program with ECOS; the returned
# value is a lower bound certified from the dual solution (see the end of the function), reduced by a
# relative margin.
relaxation_G <- function(theta, reps, sizes, rho = 0, zeta = 0, margin = 1e-6) {
  stopifnot(theta > 0, theta <= 1, theta < 1 || rho > 0 || zeta > 0)
  N <- length(reps); z <- sqrt(theta)
  types <- treatment_types(reps, sizes); T <- length(types); sv <- sort(unique(sizes))
  K <- matrix(vapply(types, function(tp) vapply(sv, function(s) sum(tp$sizes == s), 0), numeric(length(sv))), nrow = length(sv))
  comps <- list()
  for (si in seq_along(sv)) {
    mem <- which(K[si, ] > 0); ms <- multisets(mem, sv[si])
    for (k in seq_len(nrow(ms))) comps[[length(comps) + 1L]] <- list(s = sv[si], si = si, members = ms[k, ])
  }
  C <- length(comps)
  mult <- matrix(t(vapply(comps, function(cp) tabulate(cp$members, nbins = T), numeric(T))), nrow = C)
  pr <- which(mult > 0, arr.ind = TRUE); P <- nrow(pr)
  pc <- pr[, 1]; pt <- pr[, 2]; psize <- vapply(comps, `[[`, 0, "s")[pc]; psi <- vapply(comps, `[[`, 0, "si")[pc]
  ix <- seq_len(T); iz <- T + seq_len(C); iY <- T + C + seq_len(P); iW <- T + C + P + seq_len(P); iS <- T + C + 2 * P + seq_len(T)
  nv <- T + C + 2 * P + T; h <- vapply(types, `[[`, 0, "r") + zeta
  # equality constraints
  tc <- type_constraints(reps, sizes, types)
  Aeq <- cbind(tc$A, matrix(0, nrow(tc$A), nv - T)); beq <- tc$b
  for (si in seq_along(sv)) for (tau in which(K[si, ] > 0)) {
    row <- numeric(nv); cs <- which(vapply(comps, `[[`, 0, "si") == si)
    row[iz[cs]] <- mult[cs, tau]; row[ix[tau]] <- -K[si, tau]
    Aeq <- rbind(Aeq, row); beq <- c(beq, 0)
  }
  q <- qr(t(Aeq)); keep <- sort(q$pivot[seq_len(q$rank)]); Aeq <- Aeq[keep, , drop = FALSE]; beq <- beq[keep]
  # cones: rotated cone a*b >= c^2 written as ||(2c, a - b)|| <= a + b
  rows_i <- integer(0); rows_j <- integer(0); rows_x <- numeric(0); nrow_G <- 0L
  add <- function(coef) {   # coef: named numeric vector over variable indices -> one row of -G
    nrow_G <<- nrow_G + 1L; nz <- coef != 0
    rows_i <<- c(rows_i, rep(nrow_G, sum(nz))); rows_j <<- c(rows_j, as.integer(names(coef))[nz]); rows_x <<- c(rows_x, -coef[nz])
  }
  vec <- function(idx, val) { v <- numeric(0); for (k in seq_along(idx)) { key <- as.character(idx[k]); v[key] <- (if (is.na(v[key])) 0 else v[key]) + val[k] }; v }
  plus <- function(a, b) { keys <- union(names(a), names(b)); out <- numeric(length(keys)); names(out) <- keys
    out[names(a)] <- out[names(a)] + a; out[names(b)] <- out[names(b)] + b; out }
  scale <- function(a, k) a * k
  for (j in seq_len(nv)) add(vec(j, 1))                               # nonnegativity
  l <- nrow_G
  cone <- function(a, b, cc) { add(plus(a, b)); add(scale(cc, 2)); add(plus(a, scale(b, -1))) }
  for (p in seq_len(P)) {                                               # block step
    cpi <- pc[p]; mu <- mult[cpi, pt[p]]; same <- which(pc == cpi)
    a <- vec(iY[p], 1 / mu)
    b <- vec(c(iz[cpi], iW[same], iW[p]), c((psize[p] + rho) / z, rep(-1, length(same)), 1 / mu))
    cone(a, b, vec(iz[cpi], 1))
  }
  for (tau in seq_len(T)) for (si in seq_along(sv)) {                  # treatment step
    k <- K[si, tau]; if (k == 0) next
    mine <- which(pt == tau); here <- mine[psi[mine] == si]
    a <- vec(iW[here], rep(1 / k, length(here)))
    b <- vec(c(ix[tau], iY[mine], iY[here]), c(h[tau] / z, rep(-1, length(mine)), rep(1 / k, length(here))))
    cone(a, b, vec(ix[tau], 1))
  }
  for (tau in seq_len(T)) {                                             # root: epigraph of x^2/(x h/z - Y)
    mine <- which(pt == tau)
    cone(vec(iS[tau], 1), vec(c(ix[tau], iY[mine]), c(h[tau] / z, rep(-1, length(mine)))), vec(ix[tau], 1))
  }
  G <- Matrix::sparseMatrix(i = rows_i, j = rows_j, x = rows_x, dims = c(nrow_G, nv))
  obj <- numeric(nv); obj[iS] <- 1 / z
  ctl <- ECOSolveR::ecos.control(maxit = 500L, feastol = 1e-10, reltol = 1e-10, abstol = 1e-10)
  sol <- ECOSolveR::ECOS_csolve(c = obj, G = G, h = numeric(nrow_G), dims = list(l = l, q = rep(3L, (nrow_G - l) / 3), e = 0L),
                                A = Matrix::Matrix(Aeq, sparse = TRUE), b = beq, control = ctl)
  if (!sol$retcodes[["exitFlag"]] %in% c(0L, 10L)) stop("relaxation solver failed: ", sol$infostring)
  # Certified lower bound by weak duality. For primal-feasible v and any z in the cone K, with
  # r = c + A'y + G'z, c'v >= -b'y + r'v >= -b'y + sum_i min(r_i, 0) U_i whenever 0 <= v <= U. The aggregates
  # of every design satisfy 0 <= v <= U with U as below (first-passage generating functions are at most one
  # for z <= 1, and each type's root term is at most G(theta) <= eta / (1 - theta cbar)), so the result is a
  # lower bound on the value of every design. The solver's z is first projected onto K.
  y <- sol$y; zz <- sol$z
  zz[seq_len(l)] <- pmax(zz[seq_len(l)], 0)
  for (k in seq_len((nrow_G - l) / 3)) { j <- l + 3 * (k - 1) + 1:3; nu <- sqrt(sum(zz[j[2:3]]^2))
    if (zz[j[1]] < nu) zz[j[1]] <- nu * (1 + 1e-12) + 1e-300 }
  Gm <- as.matrix(G); Am <- Aeq
  r <- obj + drop(crossprod(Am, y)) + drop(crossprod(Gm, zz))
  err <- 1e-12 * (abs(obj) + drop(crossprod(abs(Am), abs(y))) + drop(crossprod(abs(Gm), abs(zz))))
  Rn <- sum(reps) / N; rM <- max(reps); M <- max(sizes)
  cbar <- rM * M / ((rM + zeta) * (M + rho)); eta <- mean(1 / (reps + zeta))
  if (theta * cbar >= 1) stop("theta * cbar must be below one")
  U <- c(rep(1, T), rep(length(sizes) / N, C), rep(Rn, 2 * P), rep(eta / (1 - theta * cbar), T))
  lb <- -sum(beq * y) + sum(pmin(r - err, 0) * U) - 1e-12 * sum(abs(beq * y))
  lb * (1 - margin)
}

# ---------------------------------------------------------------------------------------------------
# Moment problem. a_t(A) are moments of a measure of mass eta on [0, cbar]. Constraint rows are stored
# as (kind, parameter, multiplier, right-hand side) so that the dual certificate can re-evaluate them.
moment_setup <- function(reps, sizes, rho = 0, zeta = 0, ngrid = 2000L, thetas = NULL, tmax = 250L, parallel = FALSE) {
  rM <- max(reps); M <- max(sizes)
  cbar <- rM * M / ((rM + zeta) * (M + rho)); eta <- mean(1 / (reps + zeta))
  ch <- chain_bounds(reps, sizes, rho, zeta, tmax); a1 <- first_moment_range(reps, sizes, rho, zeta)
  if (is.null(thetas)) {
    thetas <- c(seq(0.6, 0.95, length.out = 8), 1 - 10^seq(-1.3, -6, length.out = 10))
    if (rho > 0 || zeta > 0) thetas <- c(thetas, 1)
  }
  Gv <- if (parallel) unlist(future.apply::future_lapply(thetas, function(th) relaxation_G(th, reps, sizes, rho, zeta), future.seed = NULL))
        else vapply(thetas, function(th) relaxation_G(th, reps, sizes, rho, zeta), 0)
  xs <- seq(0, cbar, length.out = ngrid)
  rows <- list()
  for (t in seq_len(tmax)) {
    sc <- cbar^t; if (sc < 1e-12) break
    rows[[length(rows) + 1L]] <- list(kind = "pow", p = t, mult = -1 / sc, rhs = -eta * ch$lower[t + 1] * (1 - 1e-6) / sc)
    rows[[length(rows) + 1L]] <- list(kind = "pow", p = t, mult = 1 / sc, rhs = eta * ch$upper[t + 1] * (1 + 1e-5 + 3 * t / ngrid) / sc + 1e-9)
  }
  rows[[length(rows) + 1L]] <- list(kind = "pow", p = 1, mult = -1 / cbar, rhs = -a1[1] * (1 - 1e-7) / cbar)
  rows[[length(rows) + 1L]] <- list(kind = "pow", p = 1, mult = 1 / cbar, rhs = a1[2] * (1 + 1e-7) / cbar + 1e-9)
  for (k in seq_along(thetas)) rows[[length(rows) + 1L]] <- list(kind = "res", p = thetas[k], mult = -1, rhs = -Gv[k])
  A_ub <- t(vapply(rows, function(rw) rw$mult * row_fun(rw$kind, rw$p, xs), numeric(ngrid)))
  # Entries below 1e-9 in absolute value are set to zero in the matrix passed to the LP solver, which
  # stabilizes it. This affects only the choice of dual multipliers: certified_min re-evaluates the exact
  # constraint functions, so the bound remains valid.
  A_lp <- A_ub; A_lp[abs(A_lp) < 1e-9] <- 0
  list(reps = reps, sizes = sizes, rho = rho, zeta = zeta, cbar = cbar, eta = eta, xs = xs, rows = rows, A_ub = A_lp,
       b_ub = vapply(rows, `[[`, 0, "rhs"), thetas = thetas, G = Gv, a1 = a1, chain = ch)
}

row_fun <- function(kind, p, x) if (kind == "pow") x^p else 1 / (1 - p * x)

# Lower bound on sum_t coef_t a_t over every measure on [0, cbar] (not only grid measures) meeting the
# constraints. Weak duality with multipliers lam <= 0 reduces this to the minimum over [0, cbar] of the
# reduced cost r(x) = sum_t coef_t x^t - sum_k lam_k mult_k g_k(x) - nu. Every g_k increases on [0, cbar],
# so r = r_pos - r_neg with both parts nondecreasing, and on a cell [a, b] r >= r_pos(a) - r_neg(b) - nu.
# This bounds the minimum without a Lipschitz constant. Cells whose bound falls below min(0, smallest value
# of r at the partition points) are split repeatedly, which tightens the bound and keeps it rigorous.
certified_min <- function(S, coef, nfine = 400001L, nsplit = 32L, max_refine = 10L, time_limit = 60) {
  L <- length(coef) - 1L; xs <- S$xs
  obj <- Reduce(`+`, lapply(0:L, function(t) coef[t + 1] * xs^t))
  nr <- nrow(S$A_ub)
  # The resolvent rows can reach 1e6 and the simplex method alone then sometimes reports no feasible point;
  # with presolve it solves. Any dual multipliers give a valid bound, since they are certified below. A setup
  # with a 'state' environment remembers that presolve was needed and uses it straight away.
  pre <- !is.null(S$state) && isTRUE(S$state$presolve)
  res <- Rglpk::Rglpk_solve_LP(obj, rbind(S$A_ub, 1), c(rep("<=", nr), "=="), c(S$b_ub, S$eta), max = FALSE,
                               control = list(tm_limit = 1000 * time_limit, presolve = pre))
  if (res$status != 0 && !pre) {
    res <- Rglpk::Rglpk_solve_LP(obj, rbind(S$A_ub, 1), c(rep("<=", nr), "=="), c(S$b_ub, S$eta), max = FALSE,
                                 control = list(tm_limit = 1000 * time_limit, presolve = TRUE))
    if (res$status == 0 && !is.null(S$state)) S$state$presolve <- TRUE
  }
  if (res$status != 0) return(-Inf)                       # unsolved: skip this truncation (L_N can only fall)
  dual <- res$auxiliary$dual; lam <- pmin(dual[seq_len(nr)], 0); nu <- dual[nr + 1]
  value <- sum(lam * S$b_ub) + S$eta * nu
  value <- value - 1e-12 * (sum(abs(lam * S$b_ub)) + S$eta * abs(nu))      # rounding margin
  act <- which(lam != 0); w <- -lam[act] * vapply(S$rows[act], `[[`, 0, "mult")
  rpos <- function(x) { v <- rep(coef[L + 1], length(x))       # Horner evaluation of sum_t coef_t x^t
    for (t in rev(seq_len(L))) v <- v * x + coef[t]
    for (j in which(w > 0)) { rw <- S$rows[[act[j]]]; v <- v + w[j] * row_fun(rw$kind, rw$p, x) }; v }
  rneg <- function(x) { v <- numeric(length(x))
    for (j in which(w < 0)) { rw <- S$rows[[act[j]]]; v <- v - w[j] * row_fun(rw$kind, rw$p, x) }; v }
  cb <- S$cbar
  x <- sort(unique(c(seq(0, cb, length.out = nfine), cb * (1 - 10^seq(-12, 0, length.out = 20001)))))
  x <- x[x >= 0 & x <= cb]
  pp <- rpos(x); pn <- rneg(x)
  target <- min(0, min(pp - pn) - nu)                    # min(0, smallest point value): no cell can beat it
  n <- length(x); low0 <- pp[-n] - pn[-1] - nu
  tol <- 1e-8 * sum(abs(coef))                           # cells within tol of the target need no refinement
  fr <- (0:nsplit) / nsplit; k <- length(fr)
  isbad <- low0 < target - tol
  good_min <- min(c(Inf, low0[!isbad])); ca <- x[-n][isbad]; cb2 <- x[-1][isbad]; cl <- low0[isbad]
  for (it in seq_len(max_refine)) {
    if (!length(ca)) break
    na <- nb <- nl <- list(); stored <- 0; over_min <- Inf
    for (ch in split(seq_along(ca), ceiling(seq_along(ca) / 5000))) {   # chunks limit memory
      pts <- outer(cb2[ch] - ca[ch], fr) + ca[ch]
      vp <- matrix(rpos(as.vector(pts)), nrow(pts)); vn <- matrix(rneg(as.vector(pts)), nrow(pts))
      target <- min(target, min(vp - vn) - nu)
      ll <- as.vector(vp[, -k] - vn[, -1]) - nu; bad <- ll < target - tol
      good_min <- min(good_min, ll[!bad])
      if (stored + sum(bad) <= 2e5) {                     # keep still-bad cells for the next level
        na[[length(na) + 1L]] <- as.vector(pts[, -k])[bad]; nb[[length(nb) + 1L]] <- as.vector(pts[, -1])[bad]
        nl[[length(nl) + 1L]] <- ll[bad]; stored <- stored + sum(bad)
      } else over_min <- min(over_min, ll[bad])         # too many to refine further: keep their bound only
    }
    good_min <- min(good_min, over_min)
    ca <- unlist(na); cb2 <- unlist(nb); cl <- unlist(nl)
  }
  low <- c(good_min, cl) - 1e-12 * (pp[n] + pn[n] + abs(nu))   # rounding margin; pp, pn are largest at cbar
  value + min(0, min(low)) * S$eta
}

# Benchmark L_N = max_L { N * min_mu sum_{t<=L} int x^t dmu - eta * sum_{t<=L} cbar^t } for each N in Ns.
# The moment set depends on the design class only through the proportions of replications and block
# sizes, so one setup serves every N with the same proportions.
general_floor <- function(reps, sizes, rho = 0, zeta = 0, Ns = length(reps), Ls = c(0:40, seq(45, 200, 5)),
                          setup = NULL, parallel = TRUE, cert_args = list()) {
  S <- if (is.null(setup)) moment_setup(reps, sizes, rho, zeta) else setup
  f <- function(L) do.call(certified_min, c(list(S, rep(1, L + 1)), cert_args))
  v <- if (parallel) unlist(future.apply::future_lapply(Ls, f, future.seed = NULL)) else vapply(Ls, f, 0)
  pen <- vapply(Ls, function(L) S$eta * sum(S$cbar^(0:L)), 0)
  do.call(rbind, lapply(Ns, function(N) { val <- N * v - pen; k <- which.max(val)
    data.frame(N = N, rho = rho, zeta = zeta, bound_Q = val[k], truncation = Ls[k], bound_V = 2 * val[k] / (N - 1)) }))
}

# ---------------------------------------------------------------------------------------------------
# Design construction. Farthest-first dealing: each observation of a treatment goes to a block with spare
# capacity that is farthest, in the current incidence graph, from the treatment (unreachable counts as
# farthest), ties broken by larger spare capacity and then at random. 'allowed' optionally restricts the
# blocks available to each treatment; treatments with fewer allowed blocks are placed first.
deal_farthest <- function(reps, sizes, allowed = NULL, start = NULL) {
  N <- length(reps); J <- length(sizes); cap <- sizes
  g <- igraph::make_empty_graph(N + J, directed = FALSE)
  if (is.null(allowed)) allowed <- rep(list(seq_len(J)), N)
  ord <- order(lengths(allowed), stats::runif(N))
  A <- matrix(0, N, J)
  # 'start' (package addition): observations placed beforehand; the rest are dealt around them
  if (!is.null(start)) {
    A <- start; cap <- sizes - colSums(start); reps <- reps - rowSums(start)
    pr <- which(start == 1, arr.ind = TRUE)
    if (nrow(pr)) g <- igraph::add_edges(g, as.vector(t(cbind(pr[, 1], N + pr[, 2]))))
  }
  for (i in ord) for (k in seq_len(reps[i])) {
    d <- igraph::distances(g, v = i, to = N + seq_len(J))[1, ]
    ok <- cap > 0 & A[i, ] == 0 & seq_len(J) %in% allowed[[i]]
    cand <- which(ok); if (!length(cand)) stop("dealing failed: no admissible block")
    cand <- cand[d[cand] == max(d[cand])]; cand <- cand[cap[cand] == max(cap[cand])]
    b <- if (length(cand) == 1) cand else sample(cand, 1)
    A[i, b] <- 1; cap[b] <- cap[b] - 1; g <- igraph::add_edges(g, c(i, N + b))
  }
  A
}

# Random binary allocation with the given margins (configuration model), conditioned on being binary
# and connected.
random_design <- function(reps, sizes, max_tries = 10000L) {
  N <- length(reps); J <- length(sizes)
  for (k in seq_len(max_tries)) {
    tb <- cbind(rep(seq_len(N), reps), sample(rep(seq_len(J), sizes)))
    if (anyDuplicated(tb)) next
    A <- matrix(0, N, J); A[tb] <- 1
    if (is.finite(design_Q(A))) return(A)
  }
  stop("no binary connected allocation found")
}

# Local search over swaps that exchange treatments i (in block b) and k (in block c). Replications and
# block sizes are unchanged. 'allowed' (package addition) is an optional N x J logical matrix of permitted
# treatment-block pairs; swaps that would use a forbidden pair are skipped. The criterion is tracked by a rank-two update of W = (C + zeta I)^{-1}, or of
# (C + 11'/N)^{-1} at rho = zeta = 0, and is recomputed directly at the end.
swap_search <- function(A, rho = 0, zeta = 0, proposals = 20000L, same_size = FALSE, recompute_every = 200L,
                        allowed = NULL, frozen = NULL) {
  N <- nrow(A); mu <- colSums(A) + rho; one <- rep(1, N)
  fresh <- function(A) {
    C <- diag(rowSums(A) + zeta, N) - tcrossprod(sweep(A, 2, sqrt(mu), "/"))
    if (rho == 0 && zeta == 0) C <- C + 1 / N
    W <- solve(C); list(W = W, Q = sum(diag(W)) - sum(W) / N)
  }
  st <- fresh(A); W <- st$W; Q <- st$Q
  inc <- which(A == 1, arr.ind = TRUE); E <- nrow(inc); acc <- 0L
  for (it in seq_len(proposals)) {
    e <- sample.int(E, 2); i <- inc[e[1], 1]; b <- inc[e[1], 2]; k <- inc[e[2], 1]; cc <- inc[e[2], 2]
    if (i == k || b == cc || A[i, cc] == 1 || A[k, b] == 1) next
    if (same_size && mu[b] != mu[cc]) next
    if (!is.null(allowed) && (!allowed[i, cc] || !allowed[k, b])) next
    if (!is.null(frozen) && (frozen[i, b] || frozen[k, cc])) next     # package addition: observations kept in place
    g <- A[, b] / mu[b] - A[, cc] / mu[cc]; d <- numeric(N); d[k] <- 1; d[i] <- -1
    U <- cbind(g, d); WU <- W %*% U
    Kmat <- matrix(c(1 / mu[b] + 1 / mu[cc], -1, -1, 0), 2) + crossprod(U, WU)
    if (abs(det(Kmat)) < 1e-12) next
    s <- crossprod(WU, one); Ki <- solve(Kmat)
    dQ <- -sum(Ki * crossprod(WU)) + drop(crossprod(s, Ki %*% s)) / N
    if (dQ < -1e-12) {
      W <- W - WU %*% Ki %*% t(WU); Q <- Q + dQ
      A[i, b] <- 0; A[k, cc] <- 0; A[i, cc] <- 1; A[k, b] <- 1
      inc[e[1], ] <- c(i, cc); inc[e[2], ] <- c(k, b); acc <- acc + 1L
      if (acc %% recompute_every == 0) { st <- fresh(A); W <- st$W; Q <- st$Q }
    }
  }
  Qd <- design_Q(A, rho, zeta)
  stopifnot(abs(Q - Qd) < 1e-6 * max(1, Qd))
  list(A = A, Q = Qd)
}
