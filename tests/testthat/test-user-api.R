two_by_two <- function() {
  # 9 treatments, 6 blocks of size 3, every treatment twice
  data.frame(item = c("a", "b", "c", "d", "e", "f", "g", "h", "i", "a", "d", "g", "b", "e", "h", "c", "f", "i"),
             rater = rep(paste0("R", 1:6), each = 3))
}

test_that("a design reads the same from a data frame, a list and a matrix, with the user's labels", {
  df <- two_by_two()
  d1 <- ibd_design(df, treatment = "item", block = "rater", bound = FALSE)
  expect_equal(rownames(as.matrix(d1)), letters[1:9])
  expect_equal(colnames(as.matrix(d1)), paste0("R", 1:6))
  d2 <- ibd_design(split(df$item, df$rater), bound = FALSE)
  d3 <- ibd_design(as.matrix(d1), bound = FALSE)
  d4 <- ibd_design(df, bound = FALSE)                      # two columns: treatment then block
  q <- ibd_criterion(d1)$Q
  for (d in list(d2, d3, d4)) expect_equal(ibd_criterion(d)$Q, q)
  a <- assignments(d1)
  expect_named(a, c("treatment", "block"))
  expect_equal(nrow(a), 18)
  expect_equal(ibd_criterion(ibd_design(a, bound = FALSE))$Q, q)
})

test_that("input errors name the problem", {
  df <- two_by_two(); df$extra <- 1
  expect_error(ibd_design(df), "Say which hold the treatments and the blocks")
  expect_error(ibd_design(df, treatment = "item", block = "nope"), "no column")
  dup <- rbind(two_by_two(), data.frame(item = "a", rater = "R1"))
  expect_error(ibd_design(dup), "more than once in block R1")
  expect_error(ibd_plan(10, blocks = 4, block_size = 3, replicates = 2, bound = FALSE), "hold 12 observations but the replicates add to 20")
  expect_error(ibd_plan(10, blocks = 2, block_size = 3, bound = FALSE), "fewer observations")
  expect_error(ibd_plan(10, block_size = 3), "number of blocks")
})

test_that("planning keeps the requested margins, exclusions and kept pairs", {
  sizes <- rep(c(4, 3), c(8, 4))
  ex <- data.frame(treatment = c("1", "2", "3"), block = c("1", "1", "2"))
  kp <- data.frame(treatment = c("5", "6"), block = c("3", "3"))
  d <- ibd_plan(treatments = 20, block_size = sizes, exclude = ex, keep = kp, starts = 2, proposals = 2000,
                seed = 1, bound = FALSE)
  A <- as.matrix(d)
  expect_equal(unname(colSums(A)), sizes)
  r <- rowSums(A); expect_true(all(r %in% c(2, 3))); expect_equal(sum(r), sum(sizes))
  expect_equal(unname(A[cbind(c("1", "2", "3"), c("1", "1", "2"))]), c(0, 0, 0))
  expect_equal(unname(A[cbind(c("5", "6"), c("3", "3"))]), c(1, 1))
  expect_true(is.finite(ibd_criterion(d)$Q))
  # same seed, same design
  d2 <- ibd_plan(treatments = 20, block_size = sizes, exclude = ex, keep = kp, starts = 2, proposals = 2000,
                 seed = 1, bound = FALSE)
  expect_identical(as.matrix(d2), A)
})

test_that("a table of blocks gives the same plan as separate arguments", {
  blocks <- data.frame(block = paste0("B", 1:10), block_size = rep(c(4, 3), c(6, 4)), optional = rep(c(1, 0), c(2, 8)))
  d1 <- ibd_plan(treatments = 12, blocks = blocks, starts = 1, proposals = 1000, seed = 4, bound = FALSE)
  d2 <- ibd_plan(treatments = 12, blocks = paste0("B", 1:10), block_size = rep(c(4, 3), c(6, 4)),
                 optional = c(B1 = 1, B2 = 1), starts = 1, proposals = 1000, seed = 4, bound = FALSE)
  expect_identical(assignments(d1), assignments(d2))
})

test_that("optional observations are chosen after the guaranteed design, best first", {
  d <- ibd_plan(treatments = 24, block_size = rep(4, 12), optional = c("1" = 1, "2" = 1, "3" = 1),
                starts = 2, proposals = 3000, seed = 2, bound = FALSE)
  a <- assignments(d)
  expect_equal(sum(a$status == "optional"), 3)
  expect_equal(sort(unique(a$block[a$status == "optional"])), c("1", "2", "3"))
  # the guaranteed part has the requested margins on its own
  expect_equal(unname(colSums(as.matrix(d))), rep(4, 12))
  # the first optional observation is the best single addition among the three blocks
  A <- unname(as.matrix(d)); best <- Inf
  for (j in 1:3) for (i in which(A[, j] == 0)) { B <- A; B[i, j] <- 1; best <- min(best, sparseIBD:::crit(B, 0, 0)) }
  g <- sparseIBD:::greedy_add(A, c(1, 1, 1, rep(0, 9)), NULL, 0, 0)
  expect_equal(g$Q[1], best)
  expect_lt(ibd_criterion(d, optional = TRUE)$V, ibd_criterion(d)$V)
})

test_that("the rank-two prediction of an addition matches direct recomputation", {
  set.seed(3)
  for (st in list(c(0, 0), c(0.5, 0), c(0, 1), c(2, 0.3))) {
    A <- unname(sparseIBD:::paper_construct(rep(2, 30), rep(c(4, 3), c(9, 8)), rho = st[1], zeta = st[2], proposals = 1000)$A)
    g <- sparseIBD:::greedy_add(A, rep(1, ncol(A)), NULL, st[1], st[2], total = 3)
    B <- A
    for (k in seq_len(nrow(g$pairs))) {
      B[g$pairs[k, , drop = FALSE]] <- 1
      expect_equal(g$Q[k], sparseIBD:::crit(B, st[1], st[2]), tolerance = 1e-10)
    }
  }
})

test_that("improving keeps the margins and kept pairs, removes excluded pairs, and does not get worse", {
  bad <- ibd_design(list(R1 = c("a", "b", "c"), R2 = c("a", "b", "d"), R3 = c("a", "b", "e"),
                         R4 = c("c", "d", "f"), R5 = c("e", "f", "c"), R6 = c("d", "e", "f")), bound = FALSE)
  im <- ibd_improve(bad, keep = list(R1 = "a"), exclude = list(R2 = "b"), seed = 3, bound = FALSE)
  A0 <- as.matrix(bad); A <- as.matrix(im)
  expect_equal(rowSums(A), rowSums(A0)); expect_equal(colSums(A), colSums(A0))
  expect_equal(A["a", "R1"], 1); expect_equal(A["b", "R2"], 0)
  expect_lte(ibd_criterion(im)$Q, ibd_criterion(bad)$Q + 1e-12)
  expect_equal(nrow(im$info$changes$removed), nrow(im$info$changes$added))
})

test_that("extending adds the best observations to the named blocks", {
  d <- ibd_design(two_by_two(), bound = FALSE)
  e <- ibd_extend(d, n = 1, blocks = c("R2", "R5"), bound = FALSE)
  A0 <- as.matrix(d); A <- as.matrix(e)
  expect_equal(sum(A) - sum(A0), 2)
  expect_equal(unname(colSums(A - A0)[c("R2", "R5")]), c(1, 1))
  expect_equal(nrow(e$info$added), 2)
  o <- ibd_extend(d, n = 2, optional = TRUE, bound = FALSE)
  expect_equal(as.matrix(o), A0)
  expect_equal(sum(o$optional), 2)
})

test_that("the bound is below every design and uses the closed form for equal margins", {
  d <- ibd_plan(treatments = 40, block_size = rep(4, 20), starts = 1, proposals = 2000, seed = 5)
  expect_equal(d$bound$method, "closed form")
  expect_lt(d$bound$bound_V, ibd_criterion(d)$V)
  b <- ibd_bound(rep(2, 40), block_size = rep(4, 20))
  expect_equal(b$bound_Q, sparseIBD:::paper_bound(rep(2, 40), rep(4, 20))$bound_Q)
  # trace bound for any margins
  reps <- c(rep(3, 6), rep(2, 12)); sizes <- c(rep(4, 6), rep(3, 6))
  tb <- sparseIBD:::trace_bound(reps, sizes, 0, 0)
  A <- sparseIBD:::paper_construct(reps, sizes, proposals = 1000)$A
  expect_lt(tb, sparseIBD:::crit(A, 0, 0))
  expect_lt(sparseIBD:::trace_bound(reps, sizes, 0.7, 0.2), sparseIBD:::crit(A, 0.7, 0.2))
})

test_that("summary reports structure and the least precisely compared treatments", {
  s <- summary(ibd_design(two_by_two(), bound = FALSE), worst = 3)
  expect_true(s$connected)
  expect_equal(nrow(s$least_precise), 3)
  expect_equal(mean(sparseIBD:::treatment_variances(as.matrix(s$design), 0, 0)), s$V)
  expect_output(print(s), "least precisely")
})

test_that("exhaustive search returns labelled designs", {
  e <- ibd_enumerate(replicates = rep(2, 9), block_size = rep(3, 6))
  expect_equal(e$count, 6)
  expect_s3_class(e$designs[[1]], "ibd_design")
  expect_equal(ibd_criterion(e$designs[[1]])$Q, e$best$Q)
})

test_that("random designs keep the margins and can avoid repeated pairs", {
  reps <- c(rep(3, 12), rep(2, 4)); sizes <- c(rep(5, 4), rep(4, 6))
  for (rp in c(TRUE, FALSE)) {
    r <- ibd_random(treatments = 16, block_size = sizes, replicates = reps, repeated_pairs = rp, seed = 3, bound = FALSE)
    expect_equal(unname(rowSums(r$incidence)), reps)
    expect_equal(unname(colSums(r$incidence)), sizes)
    s <- summary(r)
    expect_true(s$connected)
    if (!rp) expect_equal(s$repeated_pairs, 0)
    r2 <- ibd_random(treatments = 16, block_size = sizes, replicates = reps, repeated_pairs = rp, seed = 3, bound = FALSE)
    expect_identical(r$incidence, r2$incidence)
  }
  expect_error(ibd_random(treatments = 4, blocks = 3, block_size = 4, replicates = 3, repeated_pairs = FALSE,
                          seed = 1, bound = FALSE), "at most one block")
})
