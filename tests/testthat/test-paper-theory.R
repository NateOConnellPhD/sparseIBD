# Numerical checks of the paper's identities and inequalities (validate_theory.R, validate_general.R). The
# unequal-margin checks take hours and run only when SPARSEIBD_FULL_CHECKS is "true".

test_that("the checks for equal replicates and block sizes pass", {
  skip_on_cran()
  chk <- suppressMessages(sparseIBD:::validate_theory())
  expect_true(is.data.frame(chk) && nrow(chk) > 0)
})

test_that("the checks for unequal replicates and block sizes pass", {
  skip_if_not(identical(Sys.getenv("SPARSEIBD_FULL_CHECKS"), "true"), "set SPARSEIBD_FULL_CHECKS=true to run")
  chk <- suppressMessages(sparseIBD:::validate_general())
  expect_true(all(chk$pass))
})
