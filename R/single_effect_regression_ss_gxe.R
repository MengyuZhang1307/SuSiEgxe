# Parts of this file are adapted from susieR
# (https://github.com/stephenslab/susieR), BSD 3-clause license,
# Copyright (c) 2017-2022 Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang,
# Matthew Stephens. See inst/COPYRIGHTS.

#' @title Single effect regression
#'
#' @param Xty A 2p-vector.
#'
#' @param XtX_inv a return object of function S_inverse_crossprod
#'
#' @importFrom Matrix Diagonal
#' @importFrom stats uniroot
#' @importFrom stats optim
#' @importFrom mvtnorm dmvnorm
#'
#' @keywords internal
#'
single_effect_regression_ss_gxe =
  function (Xty, XtX_inv, V = matrix(c(1, 0.5, 0.5, 1), ncol = 2), residual_variance = 1, prior_weights = NULL,
            optimize_V = c("none", "optim", "uniroot", "EM", "simple"),
            check_null_threshold = 0, shat2 = NULL) {
  optimize_V = match.arg(optimize_V)
  p = length(XtX_inv$dXtX)
  x1 = Xty[1:p]; x2 = Xty[p+(1:p)]

  # Effect estimates of each SNP.
  b1 = XtX_inv$dXtX * x1 + XtX_inv$dXtZ * x2
  b2 = XtX_inv$dXtZ * x1 + XtX_inv$dZtZ * x2
  betahat = c(b1, b2)

  # Sampling covariance of each SNP (given by shat2 under R_finite).
  inflated = !is.null(shat2)
  if (is.null(shat2))
    shat2 = list(a = residual_variance*XtX_inv$dXtX,
                 b = residual_variance*XtX_inv$dXtZ,
                 c = residual_variance*XtX_inv$dZtZ)

  if (is.null(prior_weights))
    prior_weights = rep(1/p,p)

  if (optimize_V %in% c("optim", "uniroot", "simple"))
    V = optimize_prior_variance(optimize_V,betahat,shat2,prior_weights,
                                alpha = NULL,post_mean2 = NULL,V_init = V,
                                check_null_threshold = check_null_threshold)

  # log(po) = log(BF * prior) for each SNP
  lbf = lbf_2df(betahat, shat2$a, shat2$b, shat2$c, V)
  lpo = lbf + log(prior_weights + sqrt(.Machine$double.eps))

  # Deal with special case of infinite shat2 (e.g., happens if X does
  # not vary).
  infinite_ind = which(is.infinite(shat2$a) | is.infinite(shat2$b) |
                       is.infinite(shat2$c))
  if (length(infinite_ind) > 0) {
    lbf[infinite_ind] = 0
    lpo[infinite_ind] = 0
  }
  maxlpo = max(lpo)

  # w is proportional to
  #
  #   posterior odds = BF * prior,
  #
  # but subtract max for numerical stability.
  w_weighted = exp(lpo - maxlpo)
  weighted_sum_w = sum(w_weighted)
  alpha = w_weighted / weighted_sum_w

  # Posterior mean and covariance of each SNP.
  ta = shat2$a + V[1,1]; tb = shat2$b + V[1,2]; tc = shat2$c + V[2,2]
  detT = ta*tc - tb^2
  w11 = (V[1,1]*tc - V[1,2]*tb)/detT; w12 = (V[1,2]*ta - V[1,1]*tb)/detT
  w21 = (V[1,2]*tc - V[2,2]*tb)/detT; w22 = (V[2,2]*ta - V[1,2]*tb)/detT
  m1 = w11*b1 + w12*b2
  m2 = w21*b1 + w22*b2
  pv11 = w11*shat2$a + w12*shat2$b
  pv12 = w11*shat2$b + w12*shat2$c
  pv22 = w21*shat2$b + w22*shat2$c
  post_mean = c(m1, m2)
  post_mean_2 = rbind(cbind(Diagonal(x = m1^2 + pv11), Diagonal(x = m1*m2 + pv12)),
                      cbind(Diagonal(x = m1*m2 + pv12), Diagonal(x = m2^2 + pv22)))
  lbf_model = maxlpo + log(weighted_sum_w) # Analogue of loglik in the
                                           # non-summary case.

  # Log BF without the correction (diagnostic).
  lbf_nominal = NULL
  if (inflated)
    lbf_nominal = lbf_2df(betahat, residual_variance*XtX_inv$dXtX,
                          residual_variance*XtX_inv$dXtZ,
                          residual_variance*XtX_inv$dZtZ, V)

  # EM update of the 2 x 2 prior covariance (as susieR's "EM" option, which
  # sets V = sum(alpha * post_mean2)): with b = gamma * beta and
  # beta ~ N(0, V), the complete-data MLE of V is E[beta beta'], i.e. the
  # posterior second moment averaged over SNPs with weights alpha. Done
  # after the posterior, so the posterior above uses the current V and
  # the new V is used at the next iteration. Under R_finite pv** already
  # use the inflated shat2. The result is a sum of PSD matrices, so it is
  # PSD. Null check as in susieR: V = 0 if it does not improve the SER
  # log-likelihood by more than check_null_threshold.
  if (optimize_V == "EM") {
    v11 = sum(alpha*(m1^2 + pv11))
    v12 = sum(alpha*(m1*m2 + pv12))
    v22 = sum(alpha*(m2^2 + pv22))
    V = matrix(c(v11, v12, v12, v22), ncol = 2)
    if (ser_loglik_V(matrix(0, 2, 2), betahat, shat2, prior_weights) +
        check_null_threshold >= ser_loglik_V(V, betahat, shat2, prior_weights))
      V = matrix(0, 2, 2)
  }

  return(list(alpha = alpha,mu = post_mean,mu2 = post_mean_2,lbf = lbf,
              V = V,lbf_model = lbf_model,lbf_nominal = lbf_nominal))
}
