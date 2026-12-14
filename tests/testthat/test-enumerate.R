# Counts of isomorphism classes. Replication two with blocks of three is the class of
# connected cubic multigraphs on the blocks (OEIS A000421) and, without repeated
# pairs, of connected simple cubic graphs (OEIS A002851). The mixed classes were
# counted with nauty's genbg and filtered to the exact replications and sizes.

test_that("cubic classes match the published counts", {
  multi <- c(`4` = 2, `6` = 6, `8` = 20, `10` = 91, `12` = 509)
  simple <- c(`4` = 1, `6` = 2, `8` = 5, `10` = 19, `12` = 85)
  for (J in c(4, 6, 8, 10, 12)) {
    N <- 3 * J / 2
    expect_equal(sparseIBD:::paper_enumerate(rep(2, N), rep(3, J))$count, unname(multi[as.character(J)]))
    expect_equal(sparseIBD:::paper_enumerate(rep(2, N), rep(3, J), repeated_pairs = FALSE)$count, unname(simple[as.character(J)]))
  }
})

test_that("mixed classes match genbg", {
  cases <- list(
    list(r = c(rep(2, 8), 3, 3), k = c(4, 4, 4, 4, 3, 3), n = 1217, s = 2),
    list(r = c(3, 3, 3, 3, 2, 2, 2, 2), k = c(5, 5, 4, 3, 3), n = 438, s = 0),
    list(r = rep(2, 12), k = rep(4, 6), n = 19, s = 1),
    list(r = rep(3, 8), k = rep(4, 6), n = 18, s = 0))
  for (cs in cases) {
    expect_equal(sparseIBD:::paper_enumerate(cs$r, cs$k)$count, cs$n)
    expect_equal(sparseIBD:::paper_enumerate(cs$r, cs$k, repeated_pairs = FALSE)$count, cs$s)
  }
  skip_on_cran()
  expect_equal(sparseIBD:::paper_enumerate(c(rep(2, 6), rep(3, 4)), c(4, 4, 4, 3, 3, 3, 3))$count, 35471)
})

test_that("enumeration agrees with brute force over labelled designs", {
  for (cl in list(list(reps = c(rep(2, 4), 3, 3), sizes = c(4, 4, 3, 3)),
                  list(reps = c(rep(2, 6), 3, 3), sizes = rep(3, 6)))) {
    des <- sparseIBD:::enumerate_designs(cl$reps, cl$sizes)
    des <- des[is.finite(vapply(des, sparseIBD:::design_Q, 0))]
    cf <- unique(vapply(des, function(A) paste(sparseIBD:::canonical_form(A), collapse = ","), ""))
    rho <- c(0, 0.5, 0, 2); zeta <- c(0, 0, 1, 0.3)
    e <- sparseIBD:::paper_enumerate(cl$reps, cl$sizes, rho = rho, zeta = zeta, keep = "all")
    ce <- vapply(e$all, function(A) paste(sparseIBD:::canonical_form(A), collapse = ","), "")
    expect_equal(e$count, length(cf))
    expect_true(setequal(cf, ce))
    opt <- vapply(seq_along(rho), function(k) min(vapply(des, sparseIBD:::design_Q, 0, rho = rho[k], zeta = zeta[k])), 0)
    expect_equal(e$best$Q, opt, tolerance = 1e-10)
    # returned designs have the requested margins and the reported criterion
    for (k in seq_along(rho)) {
      A <- e$designs[[k]]
      expect_equal(rowSums(A), cl$reps); expect_equal(colSums(A), cl$sizes)
      expect_equal(sparseIBD:::paper_Q(A, rho[k], zeta[k]), e$best$Q[k], tolerance = 1e-10)
    }
    expect_equal(dim(e$values), c(e$count, length(rho)))
  }
})

test_that("canonical form is invariant under relabelling and separates classes", {
  set.seed(3)
  e <- sparseIBD:::paper_enumerate(rep(2, 15), rep(3, 10), keep = "all")
  forms <- vapply(e$all, function(A) paste(sparseIBD:::canonical_form(A), collapse = ","), "")
  expect_equal(length(unique(forms)), e$count)
  for (A in e$all[1:20]) {
    B <- A[sample(nrow(A)), sample(ncol(A))]
    expect_identical(sparseIBD:::canonical_form(A), sparseIBD:::canonical_form(B))
  }
})

test_that("the two generators agree on replication-two classes", {
  cases <- list(list(n = 15, k = rep(3, 10)), list(n = 12, k = rep(4, 6)),
                list(n = 9, k = c(4, 4, 4, 3, 3)), list(n = 10, k = c(4, 4, 3, 3, 3, 3)),
                list(n = 8, k = c(5, 5, 3, 3)))
  for (cs in cases) for (rp in c(TRUE, FALSE)) {
    a <- sparseIBD:::paper_enumerate(rep(2, cs$n), cs$k, rho = c(0, 1), repeated_pairs = rp, method = "replication2")
    b <- sparseIBD:::paper_enumerate(rep(2, cs$n), cs$k, rho = c(0, 1), repeated_pairs = rp, method = "general")
    expect_equal(a$count, b$count)
    expect_equal(a$best$Q, b$best$Q, tolerance = 1e-10)
  }
})

test_that("max_designs stops the enumeration", {
  e <- sparseIBD:::paper_enumerate(rep(2, 15), rep(3, 10), max_designs = 10)
  expect_equal(e$count, 10)
  expect_false(e$complete)
})
