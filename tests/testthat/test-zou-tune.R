# two blocks of variables, each driven by one factor, plus a little noise
zou_tune_data = function(n, p) {
  F = matrix(rnorm(2 * n), n)
  scale(F[, rep(1:2, each = p / 2)] * rep(c(2, 1), each = n * p / 2) +
          matrix(rnorm(n * p, sd = 0.2), n), scale = FALSE)
}

test_that("spca_zou_tune meets the PEV target on tall and wide matrices", {
  set.seed(214)
  for (dims in list(c(80, 10), c(20, 40))) {
    X = zou_tune_data(dims[1], dims[2])
    original = X + 0
    for (method in c("Z", "C")) {
      fit = spca_zou_tune(X, n_comps = 2, method = method, alpha = 0.9)
      expect_identical(class(fit), c("cspca", "spca", "list"))
      expect_identical(fit$method_name, paste0("sPCA_M_", method))
      expect_identical(fit$fitting_function, "spca_zou_tune")
      expect_identical(dim(fit$weights), c(ncol(X), 2L))
      expect_equal(unname(colSums(fit$weights^2)), c(1, 1))
      expect_equal(unname(colSums(fit$weights != 0)),
                   as.numeric(fit$cardinality))
      expect_equal(fit$pev, compute_pev(fit$weights, X))
      # the target applies to the PEV the method was tuned on
      reached = if (method == "Z") sum(fit$pev) else fit$pev_pq
      expect_gte(reached, 0.9 * fit$pev_pca[2] - 1e-10)
      expect_equal(fit$lambda, if (ncol(X) >= nrow(X)) 1e-6 else 0)
    }
    expect_identical(X, original)
  }
})

test_that("spca_zou_tune fits support argument help and reject bad input", {
  set.seed(215)
  X = zou_tune_data(30, 8)
  fit = spca_zou_tune(X, n_comps = 1)
  expect_output(spca::show_argument(fit, "alpha"), "alpha")
  expect_error(spca_zou_tune(X, n_comps = 0), "n_comps must be between")
  expect_error(spca_zou_tune(X, alpha = 0), "alpha must be in")
  expect_error(spca_zou_tune(X, lambda = -1), "lambda must be finite")
  expect_error(spca_zou_tune(X, method = "M"), "spca_zou_tune")
  X[1, 1] = NA_real_
  expect_error(spca_zou_tune(X), "missing values")
})
