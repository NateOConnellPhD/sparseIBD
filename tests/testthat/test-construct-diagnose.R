test_that("construction keeps the margins and the swap search improves the criterion", {
  set.seed(2)
  reps <- c(rep(3, 30), rep(2, 10)); sizes <- c(rep(5, 10), rep(4, 15))
  d <- sparseIBD:::paper_construct(reps, sizes, rho = 0.5, proposals = 2000)
  expect_equal(rowSums(d$A), reps); expect_equal(colSums(d$A), sizes)
  expect_lte(d$Q, d$start_Q + 1e-12)
  expect_equal(d$Q, sparseIBD:::paper_Q(d$A, 0.5))
  r <- sparseIBD:::paper_random(reps, sizes)
  expect_equal(rowSums(r), reps); expect_equal(colSums(r), sizes)
})

test_that("permitted pairs are respected by dealing and swaps", {
  set.seed(4)
  reps <- rep(2, 40); sizes <- rep(4, 20)
  al <- matrix(TRUE, 40, 20); al[1:10, 1:5] <- FALSE
  d <- sparseIBD:::paper_construct(reps, sizes, proposals = 3000, allowed = al)
  expect_equal(sum(d$A[!al]), 0)
  expect_equal(rowSums(d$A), reps); expect_equal(colSums(d$A), sizes)
})

test_that("certificate is the percentage above the bound", {
  set.seed(5)
  reps <- rep(2, 40); sizes <- rep(4, 20)
  b <- sparseIBD:::paper_bound(reps, sizes)
  A <- sparseIBD:::paper_construct(reps, sizes, proposals = 2000)$A
  ct <- sparseIBD:::paper_certify(A, b)
  expect_equal(ct$certificate, 100 * (sparseIBD:::paper_Q(A) / b$bound_Q - 1))
  expect_gt(ct$certificate, 0)
})

test_that("chain diagnostics match the construction and the chain bound holds", {
  set.seed(6)
  E <- sparseIBD:::randomize_connected(sparseIBD:::regular_seed(20, 6), 2000L)
  E <- E[sample.int(nrow(E)), , drop = FALSE]
  for (s in c(24, 6, 1)) {
    x <- sparseIBD:::subdivide(E, s, 24L); A <- sparseIBD:::incidence(x$E)
    dg <- sparseIBD:::paper_diagnose(A)
    expect_equal(sort(dg$chains$treatments), sort(x$lens))
    expect_equal(dg$chain_bound, (nrow(A) - ncol(A)) / 2 + 2 / 15 * sum(x$lens^2 - 4))
    expect_gte(sparseIBD:::paper_Q(A), dg$chain_bound)
  }
})

test_that("repeated pairs are counted", {
  A <- sparseIBD:::as_incidence(data.frame(t = c(1, 1, 2, 2, 3, 3, 4, 4), b = c(1, 2, 1, 2, 2, 3, 3, 1)))
  dg <- sparseIBD:::paper_diagnose(A)
  expect_equal(dg$repeated_pairs, 1)
  expect_equal(dg$max_concurrence, 2)
})
