test_that("PMA fits the dense limit on tall and wide matrices", {
  set.seed(78)
  for (n in c(30, 75)) {
    X = scale(matrix(rnorm(n * 45), n), scale = FALSE)
    original = X + 0
    ref = svd(X, nu = 0, nv = 3)
    fit = spca_pma(X, sqrt(45), 3)
    expect_identical(X, original)
    expect_identical(class(fit), c("cspca", "spca", "list"))
    expect_equal(abs(unname(fit$weights)), abs(ref$v), tolerance = 1e-6)
    expect_equal(as.numeric(fit$d), ref$d[1:3], tolerance = 1e-6)
    expect_equal(fit$pev, compute_pev(fit$weights, X))
    expect_true(all(fit$converged))
  }
})

test_that("PMA uses constrained unit weights and fitted deflation scales", {
  set.seed(123)
  X = scale(matrix(rnorm(500), 20), scale = FALSE)
  for (orth in c(FALSE, TRUE)) {
    fit = spca_pma(X, 2, 3, orth, 1500)
    expect_true(all(fit$converged))
    expect_true(all(colSums(abs(fit$weights)) <= 2 + 1e-8))
    expect_equal(unname(colSums(fit$weights^2)), rep(1,3))
    if (orth) expect_equal(crossprod(fit$U), diag(3), tolerance = 1e-7)
    E = X
    for (j in 1:3) {
      u = fit$U[,j]
      v = fit$weights[,j]
      expect_equal(fit$d[j], as.numeric(crossprod(u, E %*% v)))
      if (!orth) E = E - fit$d[j] * tcrossprod(u,v)
    }
  }
  expect_warning(z <- spca_pma(X, 1.5, iter_max = 1), "did not converge")
  expect_false(z$converged[1])
  expect_equal(as.integer(spca_pma(X,1)$cardinality), 1L)
  expect_error(spca_pma(X, c(1,2)), "sumabsv")
  expect_error(spca_pma(X, 2, initial_vectors = matrix(0,25,1)), "start")
  X[1,1] = NA_real_
  expect_error(spca_pma(X, 2), "Invalid PMA input")
})

test_that("rSVD subtracts the unnormalised thresholded fit", {
  set.seed(41)
  X = scale(matrix(rnorm(600),30), scale=FALSE)
  fit = spca_rsvd(X, 2, cardinality = 6)
  E = X
  for (j in 1:2) {
    u = fit$U[,j]
    v = fit$weights[,j]
    a = as.vector(crossprod(E,u))
    expect_equal(unname(fit$d[j]*v), sign(a)*pmax(abs(a)-fit$lambda[j],0),
                 tolerance = 1e-5)
    E = E - fit$d[j]*tcrossprod(u,v)
  }
  expect_false("deflation" %in% names(formals(spca_rsvd)))
  expect_equal(dim(spca_rsvd(X,2,n_zeros_grid=c(0,5))$cpev_grid), c(2L,2L))
})
