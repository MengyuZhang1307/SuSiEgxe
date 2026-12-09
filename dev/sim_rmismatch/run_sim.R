suppressMessages(devtools::load_all("../..", quiet = TRUE)  # run from dev/sim_rmismatch)
source("sim_fun.R"); library(parallel)
q = function(e) suppressMessages(suppressWarnings(e))
scen = list(
  A_mismatch_1big   = list(n = 20000, causal = 100, bG = 0.47, bE = 0.16, B = 500,  rho = 0.9, rho_ref = 0.8),
  B_match_2signals  = list(n = 20000, causal = c(60,140), bG = c(0.15,0.05), bE = c(0.05,0.10), B = 2504, rho = 0.9, rho_ref = 0.9),
  C_mismatch_2sig   = list(n = 20000, causal = c(60,140), bG = c(0.47,0.09), bE = c(0.16,0.13), B = 500, rho = 0.9, rho_ref = 0.8),
  D_insample_1big   = list(n = 20000, causal = 100, bG = 0.47, bE = 0.16, B = 500,  rho = 0.9, rho_ref = 0.9))
one = function(sc, seed) {
  d = do.call(sim_data, c(list(seed = seed, p = 200), scen[[sc]]))
  res = NULL
  for (m in c("v020","finite","eb","eb_insampleR")) {
    R = if (m == "eb_insampleR") d$R_in else d$R_ref
    f = tryCatch(q(switch(m,
      v020   = fit_gxe(d, R, L = 5, max_iter = 100, convergence_method = "pip"),
      finite = fit_gxe(d, R, L = 5, max_iter = 100, R_finite = d$B),
      fit_gxe(d, R, L = 5, max_iter = 100, R_finite = d$B, R_mismatch = "eb"))), error = function(e) NULL)
    if (is.null(f)) { res = rbind(res, data.frame(sc, seed, m, ncs = NA, true_cs = NA, false_cs = NA, conv = NA, lambda = NA, maxlbf_false = NA)); next }
    cs = f$sets$cs; hit = vapply(cs, function(x) any(x %in% d$causal), TRUE)
    lam = if (is.null(f$R_finite_diagnostics)) NA else f$R_finite_diagnostics$lambda_bias
    res = rbind(res, data.frame(sc, seed, m, ncs = length(cs), true_cs = sum(d$causal %in% unlist(cs)), false_cs = sum(!hit),
                conv = f$converged, lambda = lam,
                maxlbf_false = if (any(!hit)) max(f$lbf[f$sets$cs_index[!hit]]) else NA))
  }
  write.table(res, "sim2_progress.tsv", append = TRUE, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  rm(d); gc(); res
}
jobs = expand.grid(sc = names(scen), seed = 1:20, stringsAsFactors = FALSE)
out = do.call(rbind, mclapply(seq_len(nrow(jobs)), function(i) one(jobs$sc[i], jobs$seed[i]), mc.cores = 2, mc.preschedule = FALSE))
saveRDS(out, "sim2_out.rds")
agg = aggregate(cbind(true_cs, false_cs, conv, lambda) ~ sc + m, out, function(x) round(mean(x, na.rm = TRUE), 4), na.action = na.pass)
print(agg[order(agg$sc, agg$m),], row.names = FALSE)
cat("n causal per scenario:", sapply(scen, function(s) length(s$causal)), "\n")
cat("errors:", sum(is.na(out$ncs)), "\n")
