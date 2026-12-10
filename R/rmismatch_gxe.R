# check_alpha_pip_cycle_gxe, summarize_bf_attenuation_gxe and the effective rank
# in mismatch_setup_gxe are adapted from susieR 2.0
# (https://github.com/stephenslab/susieR), BSD 3-clause license,
# Copyright (c) 2017-2022 Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang,
# Matthew Stephens. See inst/COPYRIGHTS.

# Finite reference panel correction for the 2-df model.
#
# This follows the R_finite option of susieR 2.0, extended to the 2-df
# (G, GxE) model.
#
# Model. The LD matrix R used in the fit differs from the LD of the study by
# an error dR with Wishart-type second moments,
#
#   Cov((dR f)_j, (dR h)_j) = kappa * (f'Rh + (Rf)_j (Rh)_j),
#   kappa = 1/B,
#
# where B is the reference panel size.
#
# In susie_rss_gxe, K'K = [D_a^.5 R D_a^.5, D_c^.5 R D_c^.5;
#                          D_c^.5 R D_c^.5, D_d^.5 R D_d^.5],
# where [a_j c_j; c_j d_j] is the inverse of the 2 x 2 sampling covariance of
# (bhat_j, bhat_gxe_j). The error in K'K b (b = (b_G, b_E), the posterior mean
# of the other effects) then has, for SNP j, the 2 x 2 covariance kappa * S_j:
#
#   S_GG = eta_Gj^2 + a_j q_uu + 2 sqrt(a_j c_j) q_uw + c_j q_ww
#   S_EE = eta_Ej^2 + c_j q_vv + 2 sqrt(c_j d_j) q_vx + d_j q_xx
#   S_GE = eta_Gj eta_Ej + sqrt(a_j c_j) q_uv + sqrt(a_j d_j) q_ux +
#          c_j q_wv + sqrt(c_j d_j) q_wx
#
# with eta = K'K b, u = sqrt(a) b_G, w = sqrt(c) b_E, v = sqrt(c) b_G,
# x = sqrt(d) b_E and q_fh = f'Rh. With one degree of freedom (c = d = 0) this
# is a_j (eta_j^2 + v_g) on the z scale, the quantity used by susieR.

# Set up the list carried through the fit. ld_R is the p x p LD matrix; a, c, d
# are diag(XtX), diag(XtZ), diag(ZtZ).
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
  # Debiased, as in susieR.
  frob_db = (R_finite * frob - p^2) / (R_finite + 1)
  eff_rank = p^2 / max(frob_db,1)
  list(R = ld_R, sa = sqrt(a), sc = sqrt(c), sd = sqrt(d), B = R_finite,
       effective_rank = eff_rank, r_over_B = eff_rank / R_finite)
}

# Per-SNP 2 x 2 matrices S_j (three p-vectors gg, ge, ee).
# b is the 2p-vector of effects; eta = K'K b.
mismatch_cov_gxe = function (mm, b, eta) {
  p = length(mm$sa)
  if (all(b == 0))
    return(list(gg = rep(0,p), ge = rep(0,p), ee = rep(0,p)))
  bG = b[1:p]; bE = b[p + (1:p)]
  etaG = eta[1:p]; etaE = eta[p + (1:p)]
  sa = mm$sa; sc = mm$sc; sd = mm$sd
  U = cbind(sa*bG, sc*bE, sc*bG, sd*bE) # u, w, v, x
  Q = as.matrix(crossprod(U, mm$R %*% U))
  gg = etaG^2 + sa^2*Q[1,1] + 2*sa*sc*Q[1,2] + sc^2*Q[2,2]
  ee = etaE^2 + sc^2*Q[3,3] + 2*sc*sd*Q[3,4] + sd^2*Q[4,4]
  ge = etaG*etaE + sa*sc*Q[1,3] + sa*sd*Q[1,4] + sc^2*Q[2,3] + sc*sd*Q[2,4]
  gg = pmax(gg,0); ee = pmax(ee,0)
  # Keep each S_j positive semidefinite when R is not exactly so.
  lim = sqrt(gg*ee)
  ge = pmin(pmax(ge,-lim),lim)
  list(gg = gg, ge = ge, ee = ee)
}

# Sampling covariance of betahat_j = Sigma_j * XtR_j when R is estimated from a finite panel:
#   sigma2 * Sigma_j + kappa * Sigma_j S_j Sigma_j.
# Sig is the list (dXtX, dXtZ, dZtZ) holding Sigma_j. Returns list(a, b, c).
inflate_shat2_gxe = function (Sig, S, kappa, sigma2 = 1) {
  s11 = Sig$dXtX; s12 = Sig$dXtZ; s22 = Sig$dZtZ
  t11 = s11*S$gg + s12*S$ge; t12 = s11*S$ge + s12*S$ee # Sigma S
  t21 = s12*S$gg + s22*S$ge; t22 = s12*S$ge + s22*S$ee
  list(a = sigma2*s11 + kappa*(t11*s11 + t12*s12),
       b = sigma2*s12 + kappa*(t11*s12 + t12*s22),
       c = sigma2*s22 + kappa*(t21*s12 + t22*s22))
}

# Convergence check used with R_finite, following susieR 2.0
# (check_alpha_pip_cycle_convergence). The state is (alpha, PIP). Converged
# when it changed by less than tol since the last iteration, or since 2 to
# `window` iterations ago (a cycle); for a cycle, alpha is replaced by its
# average over the cycle.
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

# Summary of the BF attenuation (log BF without the correction minus log BF
# with it, per effect and SNP), as in susieR 2.0. A credible set whose largest
# attenuation is >= threshold sets R_sensitivity_flag.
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
