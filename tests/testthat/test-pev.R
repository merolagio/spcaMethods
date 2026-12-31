test_that("PEV agrees with direct calculations on tall and wide data", {
  set.seed(7)
  for(n in c(16, 95)) {
    X = scale(matrix(rnorm(n*60),n), scale=FALSE)
    original = X + 0
    W = matrix(rnorm(60*4),60)
    W[abs(W)<1.45] = 0
    W[1:4,] = diag(4)
    T = X %*% W
    ref = list(qr = diag(qr.R(qr(T)))^2 / sum(X^2),
               vanilla = colSums(T^2) / colSums(W^2) / sum(X^2),
               weights = colSums((X %*% qr.Q(qr(W)))^2) / sum(X^2))
    for (type in names(ref)) {
      expect_equal(compute_pev(W,X,type=type), ref[[type]])
      expect_equal(compute_pev(W,S=cov(X),type=type), ref[[type]])
      expect_equal(compute_pev(W,S=cov(X),type=type,cumulative=TRUE), cumsum(ref[[type]]))
      expect_equal(compute_pev(W,X,type=type,cumulative=TRUE), cumsum(ref[[type]]))
    }
    expect_equal(compute_pev(W,X,normalize=TRUE),ref$qr/colSums(W^2))
    expect_equal(compute_pev(W,X,type="vanilla",normalize=FALSE),pevRawC(W,X))
    expect_equal(compute_pev(W,X,type="weights",cumulative=TRUE)[4],
                 sum((X %*% W %*% solve(crossprod(W)) %*% t(W))^2)/sum(X^2))
    expect_equal(X,original)
  }
})

test_that("dependent and exhausted directions add no spurious variance", {
  X = scale(iris[,1:4],scale=FALSE)
  A = diag(4)[,1:2]
  W = cbind(A[,1],2*A[,1],0*A[,1],A[,2])
  for (type in c("weights","qr")) {
    ref = compute_pev(A,X,type=type)
    expect_equal(compute_pev(W,X,type=type),c(ref[1],0,0,ref[2]))
    expect_equal(compute_pev(W,S=cov(X),type=type),c(ref[1],0,0,ref[2]))
  }
  expect_error(compute_pev(A,X,S=cov(X)),"exactly one")
})

test_that("PMA, rSVD and Zou agree with the shared PEV routines", {
  set.seed(11)
  X = scale(matrix(rnorm(600),50),scale=FALSE)
  fits = list(spca_pma(X,2,2,iter_max=1000), spca_rsvd(X,2,cardinality=5),
              spca_zou(X,2,para=c(4,5),sparse="varnum",center=FALSE),
              spca_zou_seq(X,2,card=c(4,5)), spca_zou_soft(X,2,stop=c(.1,.2)))
  for (fit in fits) {
    expect_equal(fit$pev, compute_pev(fit$weights,X), tolerance=1e-7)
    expect_true(is.character(fit$fitting_function))
  }
  for (fit in fits[1:2])
    expect_equal(fit$own_pev,compute_pev(fit$weights,X,type="weights",cumulative=TRUE))
  fit = fits[[1]]
  fit$method_name = "any display label"
  expect_output(spca::show_argument(fit, "sumabsv"),"sumabsv")
  fit$fitting_function = "unknown"
  expect_error(spca::show_argument(fit), "Invalid cspca fitting function")
})
