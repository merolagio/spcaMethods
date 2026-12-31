test_that("blockwise moments and products match R without changing input", {
  set.seed(12)
  X = matrix(rnorm(1027 * 5), 1027) + 10
  Y = X[, 1:3]
  original = X + 0
  expect_equal(corC(X), cor(X))
  expect_equal(corC(X, scale = FALSE), cov(X))
  expect_equal(crossCovC(X, Y), cov(X, Y))
  expect_equal(colVarsC(X), apply(X, 2, var))
  expect_equal(scaleC(X), scale(X))
  expect_equal(scaleC(X, scale = FALSE, divisors = rep(2, 5)),
               scale(X, scale = FALSE) / 2)
  expect_equal(matMultC(X, Y, TRUE), crossprod(X, Y))
  expect_equal(matMultC(t(X), t(Y), FALSE, TRUE), crossprod(X, Y))
  expect_equal(matMultC(X, t(Y), TRUE, TRUE), crossprod(X, Y))
  expect_equal(X, original)
  expect_error(matMultC(X, Y), "Non-conformable")
})

test_that("raw and QR-adjusted PEV use their respective denominators and scores", {
  set.seed(17)
  X = matrix(rnorm(240), 40) + 3
  W = diag(6)[, 1:2]
  W[1, 2] = 0.6
  W[2, 2] = 0.8
  Z = scale(X, scale = FALSE)
  T = Z %*% W
  expect_equal(make_scoresC(Z, W), T)
  expect_equal(pevRawC(W, X), colSums(T^2) / sum(Z^2))
  adjusted = diag(qr.R(qr(T)))^2 / sum(Z^2)
  expect_equal(pevQRC(W, Z), adjusted)
  expect_equal(compute_pev(W, S = cov(X)), adjusted)
  expect_equal(compute_pev(W, X = Z), adjusted)
  expect_error(pevRawC(W, matrix(1, 40, 6)), "variance")
})

test_that("Gram roots clip only roundoff and reject indefinite matrices", {
  for (k in c(1e-8, 1, 1e8)) {
    S = k * diag(c(4, -.Machine$double.eps, 9))
    expect_equal(gramRootC(S), sqrt(k) * diag(c(2, 0, 3)))
    expect_equal(gramRootC(S)[2, 2], 0, tolerance = 0)
    bad = k * diag(c(4, -1e-8, 9))
    expect_error(spca_zou(gram = bad, para = 1), "not positive semidefinite")
    expect_error(spca_zou_soft(gram = bad, stop = 0.1), "not positive semidefinite")
  }
  expect_equal(gramRootC(matrix(0, 3, 3)), matrix(0, 3, 3))
})

test_that("factorized recovery agrees with the explicit projection", {
  sim = generate_data(40, 3, 13, 0.7, seed = 41)
  W = matrix(rnorm(39), 13)
  S = sim$S
  Q = W %*% solve(crossprod(W, S %*% W), crossprod(W, S))
  P = cov(sim$signal)
  rec = evaluate_signal_recovery(W, sim, cumulative = FALSE)$metrics
  expect_equal(rec$loss, sqrt(sum((P - crossprod(Q, P %*% Q))^2) / sum(P^2)))
  expect_equal(rec$pev, sum(Q * (S %*% Q)) / sum(diag(S)))
  expect_equal(rec$total_variance, rec$signal_variance + rec$noise_variance +
                 rec$cross_variance)
  expect_equal(evaluate_signal_recovery(W, sim, "model", weight_scale = 1:13)$metrics$cross_variance,
               rep(0, 3))
})
