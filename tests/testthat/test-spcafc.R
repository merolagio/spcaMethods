make_data = function(n, p, seed = 1) {
  set.seed(seed)
  scale(matrix(rnorm(n * p), n, p) %*% chol(0.5 * diag(p) + 0.5), TRUE, FALSE)
}

same_fit = function(a, b, tol = 1e-8) {
  expect_equal(a$weights, b$weights, tolerance = tol, ignore_attr = TRUE)
  expect_equal(unname(a$indices), unname(b$indices))
  expect_equal(a$vexp, b$vexp, tolerance = tol)
  expect_equal(a$cardinality, b$cardinality)
}

test_that("fixed_cardinality = NULL reproduces spca2::spca (tall and fat)", {
  skip_if_not_installed("spca2")
  for (X in list(make_data(300, 20), make_data(40, 120))) {
    for (m in c("cspca", "uspca", "pspca")) {
      for (o in c("cvexp", "r2")) {
        a = suppressWarnings(spcafc(X, n_comps = 3, method = m, objective = o))
        b = suppressWarnings(spca2::spca(X, n_comps = 3, method = m,
                                         objective = o))
        same_fit(a, b)
      }
    }
  }
})

test_that("covariance input works with and without fixed cardinality", {
  X = make_data(300, 20)
  S = crossprod(X) / (nrow(X) - 1)
  f = suppressWarnings(spcafc(S, n_comps = 3, fixed_cardinality = c(4, 5, 6)))
  expect_s3_class(f, "spca")
  expect_equal(as.integer(f$cardinality), c(4L, 5L, 6L))
  skip_if_not_installed("spca2")
  same_fit(suppressWarnings(spcafc(S, n_comps = 3)),
           suppressWarnings(spca2::spca(S, n_comps = 3)))
})

test_that("fixed_cardinality sets the cardinality of every component", {
  for (X in list(make_data(300, 20), make_data(40, 120))) {
    for (m in c("cspca", "uspca", "pspca")) {
      f = suppressWarnings(spcafc(X, n_comps = 3, fixed_cardinality = 5,
                                  method = m))
      expect_s3_class(f, "spca")
      expect_equal(as.integer(f$cardinality), rep(5L, 3))
      expect_equal(unname(lengths(f$indices)), rep(5L, 3))
      expect_equal(colSums(f$weights != 0), c(sPC1 = 5, sPC2 = 5, sPC3 = 5))
      g = suppressWarnings(spcafc(X, n_comps = 3,
                                  fixed_cardinality = c(3, 5, 7), method = m))
      expect_equal(as.integer(g$cardinality), c(3L, 5L, 7L))
    }
  }
})

test_that("the selection path is nested: first k indices of a longer fit", {
  for (X in list(make_data(300, 20), make_data(40, 120))) {
    for (o in c("cvexp", "r2")) {
      long = suppressWarnings(spcafc(X, n_comps = 1, fixed_cardinality = 9,
                                     objective = o))
      for (k in c(1, 3, 6)) {
        short = suppressWarnings(spcafc(X, n_comps = 1, fixed_cardinality = k,
                                        objective = o))
        expect_equal(unname(short$indices[[1]]),
                     unname(long$indices[[1]][seq_len(k)]))
      }
    }
  }
})

test_that("fixed supports give the same fit as fixed_index_list", {
  skip_if_not_installed("spca2")
  for (X in list(make_data(300, 20), make_data(40, 120))) {
    for (m in c("cspca", "uspca", "pspca")) {
      g = suppressWarnings(spcafc(X, n_comps = 3,
                                  fixed_cardinality = c(3, 5, 7), method = m))
      h = suppressWarnings(spca2::spca(X, n_comps = 3, method = m,
                                       fixed_index_list = unname(g$indices)))
      same_fit(g, h, 1e-6)
    }
  }
})

test_that("explained variance increases with the cardinality", {
  X = make_data(300, 20)
  v = sapply(c(2, 4, 8), function(k) {
    suppressWarnings(spcafc(X, n_comps = 1, fixed_cardinality = k))$vexp
  })
  expect_true(all(diff(v) > 0))
})

test_that("invalid fixed_cardinality requests are rejected", {
  X = make_data(300, 20)
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = 0))
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = 2.5))
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = 21))
  expect_error(spcafc(X, n_comps = 3, fixed_cardinality = c(2, 3)))
  expect_error(spcafc(X, ncomp_by_cvexp = 0.8, fixed_cardinality = c(2, 3)))
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = 3,
                      var_selection = "bkw"))
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = 3, intensive = TRUE))
  expect_error(spcafc(X, n_comps = 3, method = "uspca",
                      fixed_cardinality = c(3, 3, 2)))
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = 3,
                      fixed_index_list = list(1:3)))
  Xf = make_data(40, 120)
  expect_error(spcafc(Xf, n_comps = 2, fixed_cardinality = 40))
})

test_that("fixed_cardinality and fixed_index_list cannot share a component", {
  X = make_data(300, 20)
  expect_error(spcafc(X, n_comps = 2, fixed_cardinality = c(3, 4),
                      fixed_index_list = list(NULL, 1:4)))
})
