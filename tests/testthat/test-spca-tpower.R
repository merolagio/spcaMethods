test_that("TPower matches a literal R iteration with staged starts and deflation", {
  set.seed(42)
  X = scale(matrix(rnorm(60 * 9), 60), scale = FALSE)
  init = matrix(rnorm(9 * 3), 9)
  ks = c(2L, 3L, 4L)
  for (warm in c(FALSE, TRUE)) {
    fit = spca_tpower(X, ks, 3, init = init, warm_start = warm, eps = 1e-9)
    A = crossprod(X)
    expected = matrix(0, 9, 3)
    obj = numeric(3)
    trunc = function(x, k) {
      keep = order(-abs(x), seq_along(x))[seq_len(k)]
      x[-keep] = 0
      x / sqrt(sum(x^2))
    }
    for (j in 1:3) {
      x = init[, j]
      stages = unique(pmin(9L, ks[j] * if (warm) c(8L, 4L, 2L, 1L) else 1L))
      for (k in stages) {
        x = trunc(x, k)
        for (it in 1:1000) {
          y = drop(A %*% x)
          y = trunc(y / sqrt(sum(y^2)), k)
          change = min(sqrt(sum((x-y)^2)), sqrt(sum((x+y)^2)))
          x = y
          if (change <= 1e-9) break
        }
      }
      expected[, j] = x
      obj[j] = drop(crossprod(x, A %*% x))
      P = diag(9) - tcrossprod(x)
      A = P %*% A %*% P
    }
    expect_equal(unname(fit$weights), expected, tolerance = 1e-7)
    expect_equal(as.numeric(fit$objective), obj, tolerance = 1e-7)
    expect_equal(unname(fit$cardinality), ks)
    expect_equal(unname(colSums(fit$weights^2)), rep(1, 3))
    expect_equal(fit$pev, compute_pev(fit$weights, X))
  }
})

test_that("dense TPower recovers PCA for tall and wide data without changing X", {
  set.seed(17)
  for (dims in list(c(40, 8), c(8, 12))) {
    X = scale(matrix(rnorm(prod(dims)), dims[1]), scale = FALSE)
    original = X
    fit = spca_tpower(X, ncol(X), 3)
    pc = svd(X, nu = 0, nv = 3)
    expect_equal(abs(unname(fit$weights)), abs(pc$v), tolerance = 1e-7)
    expect_equal(as.numeric(fit$objective), pc$d[1:3]^2, tolerance = 1e-7)
    expect_identical(X, original)
    expect_s3_class(fit, "cspca")
  }
})

test_that("degenerate data, ties, conversion and convergence are handled", {
  X = rbind(diag(4), -diag(4))
  fit = spca_tpower(X, 2, init = rep(1, 4), warm_start = FALSE)
  expect_equal(which(fit$weights[, 1] != 0), 1:2)
  expect_equal(spca_tpower(as.data.frame(X), 2)$pev, spca_tpower(X, 2)$pev)
  rank_one = outer(seq(-2, 2), c(1, 2, 3))
  expect_warning(fit <- spca_tpower(rank_one, 3, 2), "exhausted")
  expect_true(fit$exhausted[2])
  expect_equal(as.numeric(fit$weights[, 2]), rep(0, 3))
  expect_true(all(is.finite(fit$pev)))
  expect_error(spca_tpower(X * 0, 2), "positive")
  expect_error(spca_tpower(X, 1.5), "cardinality")
  expect_error(spca_tpower(X, 2, init = rep(0, 4)), "nonzero")
  expect_error(spca_tpower(X, 2, eps = NA), "eps")
  expect_error(spca_tpower(X, 2, n_comps = 1.5), "n_comps")
  set.seed(8)
  Z = matrix(rnorm(120), 20)
  expect_warning(spca_tpower(Z, 3, init = rep(1, 6),
                            warm_start = FALSE, iter_max = 1, eps = 1e-15),
                 "Iteration limit")
})
