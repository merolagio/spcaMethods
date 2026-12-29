
# n = 500
# r = 4
# niter = 100

# Unstructured
# p 	10, 100, 1000
# VAF	80, 95
# PS	cspca, 0.8, 0.5	
# tot = 6 x 3 = 18 
# 
# Block
# p 	10, 100, 1000
# VAF	80, 95
# BWN	0, 0.25, 0.5
# PS	cspca, 0.8, 0.5	
# 
# tot 6 x 3 x 3 = 36

#SET UP=================
# Each fit contains the original matrices, lists, weights and $records.
n = 500
r = 4
niter = 100
rsvd_deflation = "original"
gu_out = file.path("Ignore/RUN_Simulations/GU_results",
                   paste0("GU_", rsvd_deflation, "_n", n, "_", niter, "iter")
)
i = 0
while (dir.exists(if (i == 0) gu_out else paste0(gu_out, "_", i)))
  i = i + 1
if (i > 0) gu_out = paste0(gu_out, "_", i)

dir.create(gu_out, recursive = TRUE, showWarnings = FALSE)

writeou = function(x) {
  write.table(x, file = "clipboard", sep = "\t", quote = FALSE,
              row.names = FALSE, na = "")
}

# Table formatting only. This function never fits a model.
# Supply a named list of completed runs. The names identify the scenarios.
# $Rcv_cPc and $cor_spcs use every successful fit for each method.
# $paired_Rcv_cPc and $paired_cor_spcs use common successful iterations
# within each scenario. Infeasible cSPCA does not exclude other methods.
# $diagnostics counts fits once per method and iteration. VIFs are means
# of the within-component medians and maxima on full-rank supports.
# $fit_log gives the seed, status and message for each exception or warning.
simulation_tables = function(results) {
  methods = c("cspca", "zspca", "rspca", "tspca")
  mean_ok = function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  component_rows = paired_rows = correlations = paired_correlations = list()
  diagnostics = logs = list()

  for (name in names(results)) {
    fit = results[[name]]
    d = fit$records
    first = d[d$comp == 1, ]
    stopifnot(nrow(first) == 4 * fit$niter, length(fit$seed) >= fit$niter)
    failed = first$status %in% c("failed", "no_target")
    keep = !(fit$seed[seq_len(fit$niter)] %in% first$seed[failed])
    exceptions = first[first$status != "ok" | nzchar(first$note),
                       c("seed","setting","method","rank_x","status","note")]
    logs[[name]] = data.frame(scenario = rep(name, nrow(exceptions)), exceptions)

    # Rebuild the three horizontal blocks for the common iterations.
    paired_mean = function(matrices) {
      ans = matrices[[1]]
      ans[] = NA_real_
      if (any(keep)) ans = Reduce("+", matrices[keep]) / sum(keep)
      ans
    }
    horizontal = function(rcv, pc, qr) {
      data.frame(scenario = name, comp = rownames(rcv),
                 RCVEXP = as.data.frame(rcv), PC = as.data.frame(pc),
                 QR = as.data.frame(qr))
    }
    component_rows[[name]] = horizontal(fit$cvexps, fit$cor_with_pc, fit$pev_qr)
    paired_rows[[name]] = horizontal(paired_mean(fit$list_cvexps),
      paired_mean(fit$list_cor_with_pc), paired_mean(fit$list_pev_qr))

    # Average the six within-fit summaries, as in run_simulation().
    correlations[[name]] = data.frame(scenario = name, method = methods,
                                       fit$cor_spcs)
    paired_cor = fit$cor_spcs
    paired_cor[] = NA_real_
    for (m in methods) {
      a = first[first$method == m, ]
      ok = a$status == "ok"
      common = keep & ok
      if (any(common)) {
        stats = lapply(fit$list_cor_spcs[common], function(x)
          as.numeric(summary(abs(x[m, ]))))
        paired_cor[m, ] = Reduce("+", stats) / sum(common)
      }
      y = d[d$method == m & d$status == "ok", ]
      diagnostics[[paste(name,m)]] = data.frame(
        scenario = name, method = m, attempted = sum(ok | a$status == "failed"),
        successful = sum(ok), paired = sum(common),
        failed = sum(a$status == "failed"),
        fail_pct = 100 * mean_ok((a$status == "failed")[ok | a$status ==
                                                          "failed"]),
        infeasible = sum(a$status == "infeasible"),
        no_target = sum(a$status == "no_target"),
        warnings = sum(ok & nzchar(a$note)),
        cardinality = mean_ok(y$cardinality),
        missed_pct = 100 * mean_ok(y$requested != y$cardinality),
        vif_med = mean_ok(y$vif_med), vif_max = mean_ok(y$vif_max),
        deficient_pct = 100 * mean_ok(y$deficient))
    }
    paired_correlations[[name]] = data.frame(scenario = name, method = methods,
                                              paired_cor)
  }
  list(Rcv_cPc = do.call(rbind, component_rows),
       cor_spcs = do.call(rbind, correlations),
       paired_Rcv_cPc = do.call(rbind, paired_rows),
       paired_cor_spcs = do.call(rbind, paired_correlations),
       diagnostics = do.call(rbind, diagnostics),
       fit_log = do.call(rbind, logs))
}

# Export the six ordinary data frames for one group of completed runs.
save_tables = function(tables, prefix) {
  for (nm in names(tables))
    write.csv(tables[[nm]], file.path(gu_out, paste0(prefix, "_", nm, ".csv")),
              row.names = FALSE, na = "")
}

#UNSTRUCTURED===============================================

# Unstructured p = 10 --------------------------------------------

#niter = 1
## VAF = 0.80 ---------
st = Sys.time()
sim_u_r4_p10_v80 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p10_v80, file.path(gu_out,
  "sim_u_r4_p10_v80.rds"))

sim_u_r4_p10_v80_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p10_v80_ps80, file.path(gu_out,
  "sim_u_r4_p10_v80_ps80.rds"))

sim_u_r4_p10_v80_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p10_v80_ps50, file.path(gu_out,
  "sim_u_r4_p10_v80_ps50.rds"))
en = Sys.time()
en - st

## VAF = 0.95 ---------
sim_u_r4_p10_v95 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p10_v95, file.path(gu_out,
  "sim_u_r4_p10_v95.rds"))

sim_u_r4_p10_v95_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p10_v95_ps80, file.path(gu_out,
  "sim_u_r4_p10_v95_ps80.rds"))

sim_u_r4_p10_v95_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p10_v95_ps50, file.path(gu_out,
  "sim_u_r4_p10_v95_ps50.rds"))

# Tables for p = 10 -------------------------------------------------
results_u_p10 = list(
  sim_u_r4_p10_v80 = sim_u_r4_p10_v80,
  sim_u_r4_p10_v80_ps80 = sim_u_r4_p10_v80_ps80,
  sim_u_r4_p10_v80_ps50 = sim_u_r4_p10_v80_ps50,
  sim_u_r4_p10_v95 = sim_u_r4_p10_v95,
  sim_u_r4_p10_v95_ps80 = sim_u_r4_p10_v95_ps80,
  sim_u_r4_p10_v95_ps50 = sim_u_r4_p10_v95_ps50)
tables_u_p10 = simulation_tables(results_u_p10)
sim_u_r4_p10_All_Rcv_cPc = tables_u_p10$Rcv_cPc
sim_u_r4_p10_All_cor_spcs = tables_u_p10$cor_spcs
save_tables(tables_u_p10, "sim_u_r4_p10")
# writeou(sim_u_r4_p10_All_Rcv_cPc)
# writeou(tables_u_p10$paired_Rcv_cPc)
# writeou(tables_u_p10$diagnostics)


# Unstructured p = 100 --------------------------------------------

## VAF = 0.80 ---------
sim_u_r4_p100_v80 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p100_v80, file.path(gu_out,
  "sim_u_r4_p100_v80.rds"))

sim_u_r4_p100_v80_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p100_v80_ps80, file.path(gu_out,
  "sim_u_r4_p100_v80_ps80.rds"))

sim_u_r4_p100_v80_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p100_v80_ps50, file.path(gu_out,
  "sim_u_r4_p100_v80_ps50.rds"))


## VAF = 0.95 ---------
sim_u_r4_p100_v95 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p100_v95, file.path(gu_out,
  "sim_u_r4_p100_v95.rds"))

sim_u_r4_p100_v95_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p100_v95_ps80, file.path(gu_out,
  "sim_u_r4_p100_v95_ps80.rds"))

sim_u_r4_p100_v95_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p100_v95_ps50, file.path(gu_out,
  "sim_u_r4_p100_v95_ps50.rds"))

# Tables for p = 100 -------------------------------------------------
results_u_p100 = list(
  sim_u_r4_p100_v80 = sim_u_r4_p100_v80,
  sim_u_r4_p100_v80_ps80 = sim_u_r4_p100_v80_ps80,
  sim_u_r4_p100_v80_ps50 = sim_u_r4_p100_v80_ps50,
  sim_u_r4_p100_v95 = sim_u_r4_p100_v95,
  sim_u_r4_p100_v95_ps80 = sim_u_r4_p100_v95_ps80,
  sim_u_r4_p100_v95_ps50 = sim_u_r4_p100_v95_ps50)
tables_u_p100 = simulation_tables(results_u_p100)
sim_u_r4_p100_All_Rcv_cPc = tables_u_p100$Rcv_cPc
sim_u_r4_p100_All_cor_spcs = tables_u_p100$cor_spcs
save_tables(tables_u_p100, "sim_u_r4_p100")
# writeou(sim_u_r4_p100_All_Rcv_cPc)
# writeou(tables_u_p100$paired_Rcv_cPc)
# writeou(tables_u_p100$diagnostics)


# Unstructured p = 1000 --------------------------------------------

## VAF = 0.80 ---------
sim_u_r4_p1000_v80 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p1000_v80, file.path(gu_out,
  "sim_u_r4_p1000_v80.rds"))

sim_u_r4_p1000_v80_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p1000_v80_ps80, file.path(gu_out,
  "sim_u_r4_p1000_v80_ps80.rds"))

sim_u_r4_p1000_v80_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p1000_v80_ps50, file.path(gu_out,
  "sim_u_r4_p1000_v80_ps50.rds"))


## VAF = 0.95 ---------
sim_u_r4_p1000_v95 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p1000_v95, file.path(gu_out,
  "sim_u_r4_p1000_v95.rds"))

sim_u_r4_p1000_v95_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p1000_v95_ps80, file.path(gu_out,
  "sim_u_r4_p1000_v95_ps80.rds"))

sim_u_r4_p1000_v95_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 1,
  model = "unstructured", orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_u_r4_p1000_v95_ps50, file.path(gu_out,
  "sim_u_r4_p1000_v95_ps50.rds"))

# Tables for p = 1000 -------------------------------------------------
results_u_p1000 = list(
  sim_u_r4_p1000_v80 = sim_u_r4_p1000_v80,
  sim_u_r4_p1000_v80_ps80 = sim_u_r4_p1000_v80_ps80,
  sim_u_r4_p1000_v80_ps50 = sim_u_r4_p1000_v80_ps50,
  sim_u_r4_p1000_v95 = sim_u_r4_p1000_v95,
  sim_u_r4_p1000_v95_ps80 = sim_u_r4_p1000_v95_ps80,
  sim_u_r4_p1000_v95_ps50 = sim_u_r4_p1000_v95_ps50)
tables_u_p1000 = simulation_tables(results_u_p1000)
sim_u_r4_p1000_All_Rcv_cPc = tables_u_p1000$Rcv_cPc
sim_u_r4_p1000_All_cor_spcs = tables_u_p1000$cor_spcs
save_tables(tables_u_p1000, "sim_u_r4_p1000")
# writeou(sim_u_r4_p1000_All_Rcv_cPc)
# writeou(tables_u_p1000$paired_Rcv_cPc)
# writeou(tables_u_p1000$diagnostics)

# All completed unstructured runs --------------------------------
results_u = c(results_u_p10, results_u_p100, results_u_p1000)
tables_u = simulation_tables(results_u)
fit_log_u = tables_u$fit_log

#BLOCKED====================================================

# Blocked p = 10 --------------------------------------------
st = Sys.time()
## VAF = 0.80, between = 0 ---------
sim_b_r4_p10_v80_b0 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b0, file.path(gu_out,
  "sim_b_r4_p10_v80_b0.rds"))
en = Sys.time()
en - st

sim_b_r4_p10_v80_b0_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b0_ps80, file.path(gu_out,
  "sim_b_r4_p10_v80_b0_ps80.rds"))

sim_b_r4_p10_v80_b0_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b0_ps50, file.path(gu_out,
                                            "sim_b_r4_p10_v80_b0_ps50.rds"))


## VAF = 0.80, between = 0.25 ---------
sim_b_r4_p10_v80_b25 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b25, file.path(gu_out,
                                        "sim_b_r4_p10_v80_b25.rds"))

sim_b_r4_p10_v80_b25_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b25_ps80, file.path(gu_out,
                                             "sim_b_r4_p10_v80_b25_ps80.rds"))

sim_b_r4_p10_v80_b25_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b25_ps50, file.path(gu_out,
                                             "sim_b_r4_p10_v80_b25_ps50.rds"))


## VAF = 0.80, between = 0.5 ---------
sim_b_r4_p10_v80_b50 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b50, file.path(gu_out,
                                        "sim_b_r4_p10_v80_b50.rds"))

sim_b_r4_p10_v80_b50_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b50_ps80, file.path(gu_out,
                                             "sim_b_r4_p10_v80_b50_ps80.rds"))

sim_b_r4_p10_v80_b50_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v80_b50_ps50, file.path(gu_out,
                                             "sim_b_r4_p10_v80_b50_ps50.rds"))


## VAF = 0.95, between = 0 ---------
sim_b_r4_p10_v95_b0 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b0, file.path(gu_out,
                                       "sim_b_r4_p10_v95_b0.rds"))

sim_b_r4_p10_v95_b0_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b0_ps80, file.path(gu_out,
                                            "sim_b_r4_p10_v95_b0_ps80.rds"))

sim_b_r4_p10_v95_b0_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b0_ps50, file.path(gu_out,
                                            "sim_b_r4_p10_v95_b0_ps50.rds"))


## VAF = 0.95, between = 0.25 ---------
sim_b_r4_p10_v95_b25 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b25, file.path(gu_out,
                                        "sim_b_r4_p10_v95_b25.rds"))

sim_b_r4_p10_v95_b25_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b25_ps80, file.path(gu_out,
                                             "sim_b_r4_p10_v95_b25_ps80.rds"))

sim_b_r4_p10_v95_b25_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b25_ps50, file.path(gu_out,
                                             "sim_b_r4_p10_v95_b25_ps50.rds"))


## VAF = 0.95, between = 0.5 ---------
sim_b_r4_p10_v95_b50 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b50, file.path(gu_out,
                                        "sim_b_r4_p10_v95_b50.rds"))

sim_b_r4_p10_v95_b50_ps80 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b50_ps80, file.path(gu_out,
                                             "sim_b_r4_p10_v95_b50_ps80.rds"))

sim_b_r4_p10_v95_b50_ps50 = run_simulation(
  n, r, p = 10, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p10_v95_b50_ps50, file.path(gu_out,
                                             "sim_b_r4_p10_v95_b50_ps50.rds"))

# Tables for p = 10 -------------------------------------------------
results_b_p10 = list(
  sim_b_r4_p10_v80_b0 = sim_b_r4_p10_v80_b0,
  sim_b_r4_p10_v80_b0_ps80 = sim_b_r4_p10_v80_b0_ps80,
  sim_b_r4_p10_v80_b0_ps50 = sim_b_r4_p10_v80_b0_ps50,
  sim_b_r4_p10_v80_b25 = sim_b_r4_p10_v80_b25,
  sim_b_r4_p10_v80_b25_ps80 = sim_b_r4_p10_v80_b25_ps80,
  sim_b_r4_p10_v80_b25_ps50 = sim_b_r4_p10_v80_b25_ps50,
  sim_b_r4_p10_v80_b50 = sim_b_r4_p10_v80_b50,
  sim_b_r4_p10_v80_b50_ps80 = sim_b_r4_p10_v80_b50_ps80,
  sim_b_r4_p10_v80_b50_ps50 = sim_b_r4_p10_v80_b50_ps50,
  sim_b_r4_p10_v95_b0 = sim_b_r4_p10_v95_b0,
  sim_b_r4_p10_v95_b0_ps80 = sim_b_r4_p10_v95_b0_ps80,
  sim_b_r4_p10_v95_b0_ps50 = sim_b_r4_p10_v95_b0_ps50,
  sim_b_r4_p10_v95_b25 = sim_b_r4_p10_v95_b25,
  sim_b_r4_p10_v95_b25_ps80 = sim_b_r4_p10_v95_b25_ps80,
  sim_b_r4_p10_v95_b25_ps50 = sim_b_r4_p10_v95_b25_ps50,
  sim_b_r4_p10_v95_b50 = sim_b_r4_p10_v95_b50,
  sim_b_r4_p10_v95_b50_ps80 = sim_b_r4_p10_v95_b50_ps80,
  sim_b_r4_p10_v95_b50_ps50 = sim_b_r4_p10_v95_b50_ps50)
tables_b_p10 = simulation_tables(results_b_p10)
sim_b_r4_p10_All_Rcv_cPc = tables_b_p10$Rcv_cPc
sim_b_r4_p10_All_cor_spcs = tables_b_p10$cor_spcs
save_tables(tables_b_p10, "sim_b_r4_p10")
# writeou(sim_b_r4_p10_All_Rcv_cPc)
# writeou(tables_b_p10$paired_Rcv_cPc)
# writeou(tables_b_p10$diagnostics)


# Blocked p = 100 --------------------------------------------

## VAF = 0.80, between = 0 ---------
st = Sys.time()
sim_b_r4_p100_v80_b0 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b0, file.path(gu_out,
  "sim_b_r4_p100_v80_b0.rds"))
en = Sys.time()
en - st


sim_b_r4_p100_v80_b0_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b0_ps80, file.path(gu_out,
  "sim_b_r4_p100_v80_b0_ps80.rds"))

sim_b_r4_p100_v80_b0_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b0_ps50, file.path(gu_out,
  "sim_b_r4_p100_v80_b0_ps50.rds"))


## VAF = 0.80, between = 0.25 ---------
sim_b_r4_p100_v80_b25 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b25, file.path(gu_out,
  "sim_b_r4_p100_v80_b25.rds"))

sim_b_r4_p100_v80_b25_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b25_ps80, file.path(gu_out,
  "sim_b_r4_p100_v80_b25_ps80.rds"))

sim_b_r4_p100_v80_b25_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b25_ps50, file.path(gu_out,
  "sim_b_r4_p100_v80_b25_ps50.rds"))


## VAF = 0.80, between = 0.5 ---------
sim_b_r4_p100_v80_b50 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b50, file.path(gu_out,
  "sim_b_r4_p100_v80_b50.rds"))

sim_b_r4_p100_v80_b50_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b50_ps80, file.path(gu_out,
  "sim_b_r4_p100_v80_b50_ps80.rds"))

sim_b_r4_p100_v80_b50_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v80_b50_ps50, file.path(gu_out,
  "sim_b_r4_p100_v80_b50_ps50.rds"))


## VAF = 0.95, between = 0 ---------
sim_b_r4_p100_v95_b0 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b0, file.path(gu_out,
  "sim_b_r4_p100_v95_b0.rds"))

sim_b_r4_p100_v95_b0_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b0_ps80, file.path(gu_out,
  "sim_b_r4_p100_v95_b0_ps80.rds"))

sim_b_r4_p100_v95_b0_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b0_ps50, file.path(gu_out,
  "sim_b_r4_p100_v95_b0_ps50.rds"))


## VAF = 0.95, between = 0.25 ---------
sim_b_r4_p100_v95_b25 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b25, file.path(gu_out,
  "sim_b_r4_p100_v95_b25.rds"))

sim_b_r4_p100_v95_b25_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b25_ps80, file.path(gu_out,
  "sim_b_r4_p100_v95_b25_ps80.rds"))

sim_b_r4_p100_v95_b25_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b25_ps50, file.path(gu_out,
  "sim_b_r4_p100_v95_b25_ps50.rds"))


## VAF = 0.95, between = 0.5 ---------
sim_b_r4_p100_v95_b50 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b50, file.path(gu_out,
  "sim_b_r4_p100_v95_b50.rds"))

sim_b_r4_p100_v95_b50_ps80 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b50_ps80, file.path(gu_out,
  "sim_b_r4_p100_v95_b50_ps80.rds"))

sim_b_r4_p100_v95_b50_ps50 = run_simulation(
  n, r, p = 100, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p100_v95_b50_ps50, file.path(gu_out,
  "sim_b_r4_p100_v95_b50_ps50.rds"))

# Tables for p = 100 -------------------------------------------------
results_b_p100 = list(
  sim_b_r4_p100_v80_b0 = sim_b_r4_p100_v80_b0,
  sim_b_r4_p100_v80_b0_ps80 = sim_b_r4_p100_v80_b0_ps80,
  sim_b_r4_p100_v80_b0_ps50 = sim_b_r4_p100_v80_b0_ps50,
  sim_b_r4_p100_v80_b25 = sim_b_r4_p100_v80_b25,
  sim_b_r4_p100_v80_b25_ps80 = sim_b_r4_p100_v80_b25_ps80,
  sim_b_r4_p100_v80_b25_ps50 = sim_b_r4_p100_v80_b25_ps50,
  sim_b_r4_p100_v80_b50 = sim_b_r4_p100_v80_b50,
  sim_b_r4_p100_v80_b50_ps80 = sim_b_r4_p100_v80_b50_ps80,
  sim_b_r4_p100_v80_b50_ps50 = sim_b_r4_p100_v80_b50_ps50,
  sim_b_r4_p100_v95_b0 = sim_b_r4_p100_v95_b0,
  sim_b_r4_p100_v95_b0_ps80 = sim_b_r4_p100_v95_b0_ps80,
  sim_b_r4_p100_v95_b0_ps50 = sim_b_r4_p100_v95_b0_ps50,
  sim_b_r4_p100_v95_b25 = sim_b_r4_p100_v95_b25,
  sim_b_r4_p100_v95_b25_ps80 = sim_b_r4_p100_v95_b25_ps80,
  sim_b_r4_p100_v95_b25_ps50 = sim_b_r4_p100_v95_b25_ps50,
  sim_b_r4_p100_v95_b50 = sim_b_r4_p100_v95_b50,
  sim_b_r4_p100_v95_b50_ps80 = sim_b_r4_p100_v95_b50_ps80,
  sim_b_r4_p100_v95_b50_ps50 = sim_b_r4_p100_v95_b50_ps50)
tables_b_p100 = simulation_tables(results_b_p100)
sim_b_r4_p100_All_Rcv_cPc = tables_b_p100$Rcv_cPc
sim_b_r4_p100_All_cor_spcs = tables_b_p100$cor_spcs
save_tables(tables_b_p100, "sim_b_r4_p100")
# writeou(sim_b_r4_p100_All_Rcv_cPc)
# writeou(tables_b_p100$paired_Rcv_cPc)
# writeou(tables_b_p100$diagnostics)


# Blocked p = 1000 --------------------------------------------
niter
## VAF = 0.80, between = 0 ---------
st = Sys.time()
sim_b_r4_p1000_v80_b0 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b0, file.path(gu_out,
  "sim_b_r4_p1000_v80_b0.rds"))

en = Sys.time()
en - st
#old_time = en - st

sim_b_r4_p1000_v80_b0_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b0_ps80, file.path(gu_out,
  "sim_b_r4_p1000_v80_b0_ps80.rds"))

sim_b_r4_p1000_v80_b0_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b0_ps50, file.path(gu_out,
  "sim_b_r4_p1000_v80_b0_ps50.rds"))


## VAF = 0.80, between = 0.25 ---------
sim_b_r4_p1000_v80_b25 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b25, file.path(gu_out,
  "sim_b_r4_p1000_v80_b25.rds"))
#from here
en = Sys.time()
en
sim_b_r4_p1000_v80_b25_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b25_ps80, file.path(gu_out,
  "sim_b_r4_p1000_v80_b25_ps80.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v80_b25_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b25_ps50, file.path(gu_out,
  "sim_b_r4_p1000_v80_b25_ps50.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

## VAF = 0.80, between = 0.5 ---------
sim_b_r4_p1000_v80_b50 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b50, file.path(gu_out,
  "sim_b_r4_p1000_v80_b50.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v80_b50_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b50_ps80, file.path(gu_out,
  "sim_b_r4_p1000_v80_b50_ps80.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v80_b50_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.80, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v80_b50_ps50, file.path(gu_out,
  "sim_b_r4_p1000_v80_b50_ps50.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

## VAF = 0.95, between = 0 ---------
sim_b_r4_p1000_v95_b0 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b0, file.path(gu_out,
  "sim_b_r4_p1000_v95_b0.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v95_b0_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b0_ps80, file.path(gu_out,
  "sim_b_r4_p1000_v95_b0_ps80.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v95_b0_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b0_ps50, file.path(gu_out,
  "sim_b_r4_p1000_v95_b0_ps50.rds"))
st = Sys.time()
st - en
en = Sys.time()
en


## VAF = 0.95, between = 0.25 ---------
sim_b_r4_p1000_v95_b25 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b25, file.path(gu_out,
  "sim_b_r4_p1000_v95_b25.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v95_b25_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b25_ps80, file.path(gu_out,
  "sim_b_r4_p1000_v95_b25_ps80.rds"))
st = Sys.time()
st - en

## TO HERE
##############################################
save(list = obje("^sim_._r4"), file = "Ignore/RUN_Simulations/GU_results/GU_original_n500_100iter/TempSaved.rda"
     )
rm(list = obje("^sim_._r4"))
###############################################
en = Sys.time()
en
sim_b_r4_p1000_v95_b25_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.25, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b25_ps50, file.path(gu_out,
  "sim_b_r4_p1000_v95_b25_ps50.rds"))
st = Sys.time()
st - en

en = Sys.time()
en


## VAF = 0.95, between = 0.5 ---------
sim_b_r4_p1000_v95_b50 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = NULL, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b50, file.path(gu_out,
  "sim_b_r4_p1000_v95_b50.rds"))
st = Sys.time()
st - en
en = Sys.time()
en
#FROM HERE====================
sim_b_r4_p1000_v95_b50_ps80 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.80, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b50_ps80, file.path(gu_out,
  "sim_b_r4_p1000_v95_b50_ps80.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

sim_b_r4_p1000_v95_b50_ps50 = run_simulation(
  n, r, p = 1000, vaf = 0.95, niter = niter, seed = 100,
  model = "grouped", n_groups = r, between = 0.5, strength_decay = 1,
  orthogonal_noise = FALSE,
  ps = 0.50, rsvd_deflation = rsvd_deflation, print_output = FALSE)
saveRDS(sim_b_r4_p1000_v95_b50_ps50, file.path(gu_out,
  "sim_b_r4_p1000_v95_b50_ps50.rds"))
st = Sys.time()
st - en
en = Sys.time()
en

# Tables for p = 1000 -------------------------------------------------
results_b_p1000 = list(
  sim_b_r4_p1000_v80_b0 = sim_b_r4_p1000_v80_b0,
  sim_b_r4_p1000_v80_b0_ps80 = sim_b_r4_p1000_v80_b0_ps80,
  sim_b_r4_p1000_v80_b0_ps50 = sim_b_r4_p1000_v80_b0_ps50,
  sim_b_r4_p1000_v80_b25 = sim_b_r4_p1000_v80_b25,
  sim_b_r4_p1000_v80_b25_ps80 = sim_b_r4_p1000_v80_b25_ps80,
  sim_b_r4_p1000_v80_b25_ps50 = sim_b_r4_p1000_v80_b25_ps50,
  sim_b_r4_p1000_v80_b50 = sim_b_r4_p1000_v80_b50,
  sim_b_r4_p1000_v80_b50_ps80 = sim_b_r4_p1000_v80_b50_ps80,
  sim_b_r4_p1000_v80_b50_ps50 = sim_b_r4_p1000_v80_b50_ps50,
  sim_b_r4_p1000_v95_b0 = sim_b_r4_p1000_v95_b0,
  sim_b_r4_p1000_v95_b0_ps80 = sim_b_r4_p1000_v95_b0_ps80,
  sim_b_r4_p1000_v95_b0_ps50 = sim_b_r4_p1000_v95_b0_ps50,
  sim_b_r4_p1000_v95_b25 = sim_b_r4_p1000_v95_b25,
  sim_b_r4_p1000_v95_b25_ps80 = sim_b_r4_p1000_v95_b25_ps80,
  sim_b_r4_p1000_v95_b25_ps50 = sim_b_r4_p1000_v95_b25_ps50,
  sim_b_r4_p1000_v95_b50 = sim_b_r4_p1000_v95_b50,
  sim_b_r4_p1000_v95_b50_ps80 = sim_b_r4_p1000_v95_b50_ps80,
  sim_b_r4_p1000_v95_b50_ps50 = sim_b_r4_p1000_v95_b50_ps50)
tables_b_p1000 = simulation_tables(results_b_p1000)
sim_b_r4_p1000_All_Rcv_cPc = tables_b_p1000$Rcv_cPc
sim_b_r4_p1000_All_cor_spcs = tables_b_p1000$cor_spcs
save_tables(tables_b_p1000, "sim_b_r4_p1000")
# writeou(sim_b_r4_p1000_All_Rcv_cPc)
# writeou(tables_b_p1000$paired_Rcv_cPc)
# writeou(tables_b_p1000$diagnostics)

# All completed blocked runs --------------------------------
results_b = c(results_b_p10, results_b_p100, results_b_p1000)
tables_b = simulation_tables(results_b)
fit_log_b = tables_b$fit_log


# load("C:/Users/merol/Dropbox/Papers/Spca_Methods_comparison/spcaMethods/Ignore/RUN_Simulations/GU_results/GU_original_n500_100iter/TempSaved.rda",
#      verbose = T)

##SAVE ALL==================
length(obje("sim_u_r4")) # 24
length(obje("sim_b_r4")) # 63

save(list = obje("sim_u_r4"), 
     file = "C:/Users/merol/Dropbox/Papers/Spca_Methods_comparison/spcaMethods/Ignore/RUN_Simulations/GU_results/GU_original_n500_100iter/sim_u_r4_All.Rda")
save(list = obje("sim_b_r4"), 
     file = "C:/Users/merol/Dropbox/Papers/Spca_Methods_comparison/spcaMethods/Ignore/RUN_Simulations/GU_results/GU_original_n500_100iter/sim_b_r4_All.Rda")

rm(list = c(obje("sim_u_r4"), obje("sim_b_r4")))

