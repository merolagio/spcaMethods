test_that("cspca fits use the spca generic and retain saved settings", {
  fit = spca_tpower(scale(iris[, 1:4]), cardinality = 2, n_comps = 2)
  expect_output(spca::show_argument(fit, group = "show_groups"),
                "sparsity: cardinality")
  expect_output(spca::show_argument(fit, "cardinality"), "Target cardinality: 2 2")
  expect_output(spca::show_argument(fit, "n_comps", show_default = FALSE),
                "Components fitted: 2")
  expect_output(spca::show_argument(fit, "iter_max"), "iter_max = 1000L")
  out = capture.output(spca::show_argument(fit, "iter_max", show_default = FALSE))
  expect_false(any(grepl("iter_max =", out)))
  expect_error(spca::show_argument(fit, group = "unknown"), "group not available")
})

test_that("saved cspca method labels resolve to the right wrappers", {
  args = c(TPower = "warm_start", GPower_l1 = "mu", GPower_l0_block = "rho",
           rSVD = "deflation", sPCA_Z = "para", sPCA_soft = "stop",
           zSPCA_seq = "alpha")
  for (label in names(args)) {
    fit = structure(list(method_name = label), class = c("cspca", "spca", "list"))
    expect_output(spca::show_argument(fit, args[[label]]), args[[label]])
  }
  fit$method_name = "unknown"
  expect_error(spca::show_argument(fit), "Unknown cspca method")
})
