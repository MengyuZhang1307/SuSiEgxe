# check_alpha_pip_cycle_gxe, summarize_bf_attenuation_gxe and the effective rank
# in mismatch_setup_gxe are adapted from susieR 2.0
# (https://github.com/stephenslab/susieR), BSD 3-clause license,
# Copyright (c) 2017-2022 Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang,
# Matthew Stephens. See inst/COPYRIGHTS.

# Finite reference panel correction (R_finite).

# Set up the inputs of the correction.
# ld_R: p x p LD matrix. a, c, d: diagonals of XtX, XtZ, ZtZ.
# R_finite: reference panel size B.
mismatch_setup_gxe = function (ld_R, a, c, d, R_finite) {
  if (!is.numeric(R_finite) || length(R_finite) != 1 || !is.finite(R_finite) ||
      R_finite <= 0)
    stop("R_finite must be a single positive number: the number of samples ",
         "in the LD reference panel")
  if (any(c < 0))
    stop("R_finite requires diag(XtZ) >= 0")
  p = length(a)
  if (nrow(ld_R) != p || ncol(ld_R) != p)
    stop("ld_R must be a p by p matrix")
  frob = sum(ld_R * ld_R)
  # Effective rank of R.
  frob_db = (R_finite * frob - p^2) / (R_finite + 1)
  eff_rank = p^2 / max(frob_db,1)
  list(R = ld_R, sa = sqrt(a), sc = sqrt(c), sd = sqrt(d), B = R_finite,
       effective_rank = eff_rank, r_over_B = eff_rank / R_finite)
}

# B times the 2 x 2 covariance of the LD error in each SNP's residual:
# gg = G, ee = GxE, ge = between G and GxE.
# b: posterior means of the other effects. eta: their fitted values.
mismatch_cov_gxe = function (mm, b, eta) {
  p = length(mm$sa)
  if (all(b == 0))
    return(list(gg = rep(0,p), ge = rep(0,p), ee = rep(0,p)))
  bG = b[1:p]; bE = b[p + (1:p)]
  etaG = eta[1:p]; etaE = eta[p + (1:p)]
  sa = mm$sa; sc = mm$sc; sd = mm$sd
  U = cbind(sa*bG, sc*bE, sc*bG, sd*bE) # columns 1-2: G, 3-4: GxE
  Q = as.matrix(crossprod(U, mm$R %*% U))
  gg = etaG^2 + sa^2*Q[1,1] + 2*sa*sc*Q[1,2] + sc^2*Q[2,2]
  ee = etaE^2 + sc^2*Q[3,3] + 2*sc*sd*Q[3,4] + sd^2*Q[4,4]
  ge = etaG*etaE + sa*sc*Q[1,3] + sa*sd*Q[1,4] + sc^2*Q[2,3] + sc*sd*Q[2,4]
  gg = pmax(gg,0); ee = pmax(ee,0)
  # Keep each 2 x 2 covariance valid.
  lim = sqrt(gg*ee)
  ge = pmin(pmax(ge,-lim),lim)
  list(gg = gg, ge = ge, ee = ee)
}

# New sampling covariance of each SNP: the original plus the LD error.
# Sig: inverse of (Kj'Kj). S: from mismatch_cov_gxe. kappa: 1/B.
inflate_shat2_gxe = function (Sig, S, kappa, sigma2 = 1) {
  s11 = Sig$dXtX; s12 = Sig$dXtZ; s22 = Sig$dZtZ
  t11 = s11*S$gg + s12*S$ge; t12 = s11*S$ge + s12*S$ee # Sig times S
  t21 = s12*S$gg + s22*S$ge; t22 = s12*S$ge + s22*S$ee
  list(a = sigma2*s11 + kappa*(t11*s11 + t12*s12),
       b = sigma2*s12 + kappa*(t11*s12 + t12*s22),
       c = sigma2*s22 + kappa*(t21*s12 + t22*s22))
}

# Convergence check under R_finite: alpha and the PIPs stop changing, or repeat
# in a cycle (alpha is then averaged over the cycle).
check_alpha_pip_cycle_gxe = function (s, pip, alpha_history, pip_history, tol,
                                      window = 5) {
  alpha = s$alpha
  state_diff = function (k)
    max(max(abs(alpha - alpha_history[[k]])),max(abs(pip - pip_history[[k]])))
  h = length(alpha_history)
  diff = state_diff(h)
  reason = NULL
  if (diff < tol)
    reason = "alpha_pip_fixed_point"
  else if (h >= 2)
    for (lag in 2:min(window,h)) {
      d = state_diff(h - lag + 1)
      if (d < tol) {
        diff = d
        reason = paste0("alpha_pip_cycle_",lag)
        alpha = Reduce(`+`,c(alpha_history[(h - lag + 2):h],list(alpha)))/lag
        break
      }
    }
  alpha_history = c(alpha_history,list(alpha))
  pip_history = c(pip_history,list(pip))
  if (length(alpha_history) > window) {
    keep = length(alpha_history) - window + 1:window
    alpha_history = alpha_history[keep]
    pip_history = pip_history[keep]
  }
  list(diff = diff, reason = reason, alpha = alpha,
       alpha_history = alpha_history, pip_history = pip_history)
}

# Summarize how much the correction lowered the log BF, per SNP and per CS.
summarize_bf_attenuation_gxe = function (s, threshold = 30) {
  D = s$R_bf_attenuation
  if (is.null(D) || is.null(s$R_finite_diagnostics))
    return(s)
  label_atten = function (x) {
    out = rep(as.character(NA),length(x))
    out[is.finite(x) & x < log(3)] = "stable"
    out[is.finite(x) & x >= log(3) & x < log(20)] = "mildly_sensitive"
    out[is.finite(x) & x >= log(20) & x < log(150)] = "sensitive"
    out[is.finite(x) & x >= log(150)] = "highly_sensitive"
    out
  }
  variant_max = apply(D,2,function (x)
    if (all(is.na(x))) NA else max(x,na.rm = TRUE))
  variant_component = apply(D,2,function (x)
    if (all(is.na(x))) NA else which.max(replace(x,is.na(x),-Inf)))
  cs_max = cs_weighted = cs_top_attenuation = numeric(0)
  cs_top_variable = integer(0)
  cs_label = character(0)
  n_cs = length(s$sets$cs)
  if (n_cs > 0) {
    cs_max = cs_weighted = cs_top_attenuation = rep(as.numeric(NA),n_cs)
    cs_top_variable = rep(as.integer(NA),n_cs)
    for (i in 1:n_cs) {
      l = s$sets$cs_index[i]
      vars = s$sets$cs[[i]]
      vals = D[l,vars]
      if (any(is.finite(vals))) {
        cs_max[i] = max(vals,na.rm = TRUE)
        j = which.max(replace(vals,!is.finite(vals),-Inf))
        cs_top_variable[i] = vars[j]
        cs_top_attenuation[i] = vals[j]
      }
      cs_weighted[i] = sum(s$alpha[l,vars] * vals,na.rm = TRUE)
    }
    cs_label = label_atten(cs_max)
    names(cs_max) = names(cs_weighted) = names(cs_label) =
      names(cs_top_variable) = names(cs_top_attenuation) = names(s$sets$cs)
  }
  s$R_finite_diagnostics$bf_attenuation = list(
    variant_max = variant_max,
    variant_component = variant_component,
    variant_label = label_atten(variant_max),
    cs_max = cs_max,
    cs_weighted = cs_weighted,
    cs_label = cs_label,
    cs_top_variable = cs_top_variable,
    cs_top_attenuation = cs_top_attenuation,
    threshold = threshold)
  s$R_finite_diagnostics$R_sensitivity_flag =
    any(is.finite(cs_max) & cs_max >= threshold)
  s
}
