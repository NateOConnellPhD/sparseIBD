test_that("criterion agrees with the block-space and spectral forms", {
  set.seed(1)
  E <- sparseIBD:::randomize_connected(sparseIBD:::regular_seed(12, 4), 500L)
  A <- sparseIBD:::incidence(E)
  for (rho in c(0, 0.5, 2)) for (zeta in c(0, 1)) {
    expect_equal(sparseIBD:::paper_Q(A, rho, zeta), sparseIBD:::dual_Q(E, rho, zeta), tolerance = 1e-10)
    expect_equal(sparseIBD:::paper_Q(A, rho, zeta), sparseIBD:::full_Q(A, rho, zeta), tolerance = 1e-10)
  }
  expect_equal(sparseIBD:::paper_V(A), 2 * sparseIBD:::paper_Q(A) / (nrow(A) - 1))
  expect_equal(sparseIBD:::paper_Q(A, rho = c(0, 1)), c(sparseIBD:::paper_Q(A, 0), sparseIBD:::paper_Q(A, 1)))
})

test_that("disconnected designs have infinite fixed-effects criterion", {
  A <- sparseIBD:::as_incidence(data.frame(t = c(1, 1, 2, 2, 3, 3, 4, 4), b = c(1, 2, 1, 2, 3, 4, 3, 4)))
  expect_equal(sparseIBD:::paper_Q(A), Inf)
  expect_true(is.finite(sparseIBD:::paper_Q(A, rho = 1)))
})

test_that("as_incidence reads data frames and rejects bad input", {
  A <- sparseIBD:::as_incidence(data.frame(treatment = c("a", "a", "b", "b"), block = c("x", "y", "x", "y")))
  expect_equal(dim(A), c(2, 2)); expect_equal(sum(A), 4)
  expect_error(sparseIBD:::as_incidence(data.frame(t = c(1, 1), b = c(1, 1))), "binary")
  expect_error(sparseIBD:::as_incidence(matrix(c(1, 2, 0, 1, 1, 0), 2)), "0 and 1")
})

test_that("closed-form bound reproduces Table 2 floors and truncations", {
  ref <- utils::read.csv(system.file("extdata", "reference", "finite_designs.csv", package = "sparseIBD"))
  for (N in unique(ref$N)) {
    b <- sparseIBD:::paper_bound(rep(2, N), rep(4, N / 2)); x <- ref[ref$N == N, ][1, ]
    expect_equal(b$bound_Q, x$floor_Q, tolerance = 1e-10)
    expect_equal(b$truncation, x$truncation)
  }
})

test_that("closed-form bound lies below the exact optimum", {
  for (pz in list(c(0, 0), c(0.5, 0), c(0, 1), c(2, 0.3))) {
    e <- sparseIBD:::paper_enumerate(rep(2, 15), rep(3, 10), rho = pz[1], zeta = pz[2])
    b <- sparseIBD:::paper_bound(rep(2, 15), rep(3, 10), rho = pz[1], zeta = pz[2])
    expect_lte(b$bound_Q, e$best$Q)
  }
})

test_that("margins are checked", {
  expect_error(sparseIBD:::paper_bound(rep(2, 10), rep(3, 5)), "same total")
  expect_error(sparseIBD:::paper_bound(c(2, 2.5), c(3, 1.5)), "integers")
})

test_that("general bound lies below the exact optimum for a small class", {
  skip_on_cran()
  reps <- c(rep(2, 4), 3, 3); sizes <- c(4, 4, 3, 3)
  b <- sparseIBD:::paper_bound(reps, sizes, rho = 0.5, Ls = 0:30, cert_args = list(max_refine = 3L))
  e <- sparseIBD:::paper_enumerate(reps, sizes, rho = 0.5)
  expect_lte(b$bound_Q, e$best$Q)
})
