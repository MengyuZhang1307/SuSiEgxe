# Parts of this file are adapted from susieR
# (https://github.com/stephenslab/susieR), BSD 3-clause license,
# Copyright (c) 2017-2022 Gao Wang, Peter Carbonetto, Yuxin Zou, Kaiqian Zhang,
# Matthew Stephens. See inst/COPYRIGHTS.

optimize_prior_variance = function (optimize_V, betahat, shat2, prior_weights,
                                    alpha = NULL, post_mean2 = NULL,
                                    V_init = NULL, check_null_threshold = 0) { # V_init is a matrix
  V = unlist(V_init)
  lV_repara = if (V[1] <= 0 || V[4] <= 0) c(-Inf, -Inf, 0) else
    c(log(V[1]), log(V[4]), V[2]/sqrt(V[1]*V[4]))
  p = length(betahat)/2
  if (optimize_V != "simple") {
    if(optimize_V == "optim") {
      # Starting values (2026-12-14). Was a fixed start at V = (2, 4),
      # rho ~ 0, which on the per-allele scale (true V ~ 0.01) let L-BFGS-B
      # run to the lower bound (V -> 0) for weaker effects. Now, as in
      # susieR (start at max(betahat^2 - shat2)), a moment estimate per
      # component, and the current V; the better optimum is kept. No floor
      # of 1 as in susieR: effects here are not on a standardized scale.
      # rho is kept inside (-0.99, 0.99) so V stays non-singular.
      sv = shat2_blocks(shat2, p)
      starts = list(c(log(max(max(betahat[1:p]^2 - sv$a), 1e-8)),
                      log(max(max(betahat[p + (1:p)]^2 - sv$c), 1e-8)), 0))
      if (is.finite(lV_repara[1]) && is.finite(lV_repara[2]))
        starts[[2]] = c(lV_repara[1:2], max(min(lV_repara[3], 0.99), -0.99))
      best = NULL
      for (st in starts) {
        o = tryCatch(optim(par = st, fn = neg.loglik.logscale, betahat = betahat,
                           shat2 = shat2, prior_weights = prior_weights,
                           method = "L-BFGS-B", lower = c(-30, -30, -0.99),
                           upper = c(15, 15, 0.99)),
                     error = function (e) NULL)
        if (!is.null(o) && is.finite(o$value) && (is.null(best) || o$value < best$value))
          best = o
      }
      lV = if (is.null(best)) lV_repara else best$par
      ## if the estimated one is worse than current one, don't change it.
      if(neg.loglik.logscale(lV, betahat = betahat,shat2 = shat2,prior_weights = prior_weights) >
         neg.loglik.logscale(lV_repara, betahat = betahat,
                             shat2 = shat2, prior_weights = prior_weights)){
        lV = lV_repara
      }
      log_a = lV[1]
      log_c = lV[2]
      rho = lV[3]

      a = exp(log_a)
      c = exp(log_c)
      b = rho * sqrt(a * c)
      V = matrix(c(a, b, b, c), ncol = 2)
    } else if (optimize_V == "uniroot")
      stop("Current version does not support uniroot")
      #V = est_V_uniroot(betahat,shat2,prior_weights)
    else if (optimize_V == "EM")
      stop("Current version does not support EM")
      #V = sum(alpha * post_mean2)
    else
     stop("Invalid option for optimize_V method")
  }

  # Set V exactly 0 if that beats the numerical value by
  # check_null_threshold in loglik. check_null_threshold = 0.1 is
  # exp(0.1) = 1.1 on likelihood scale; it means that for parsimony
  # reasons we set estiate of V to zero, if its numerical estimate is
  # only "negligibly" different from zero. We use a likelihood ratio
  # of exp(check_null_threshold) to define "negligible" in this
  # context. This is fairly modest condition compared to, say, a
  # formal LRT with p-value 0.05. But the idea is to be lenient to
  # non-zeros estimates unless they are indeed small enough to be
  # neglible. See more intuition at
  # https://stephens999.github.io/fiveMinuteStats/LR_and_BF.html
  if (loglik(c(-Inf, -Inf, 0),betahat,shat2,prior_weights) +
      check_null_threshold >= loglik(lV,betahat,shat2,prior_weights))
    V = matrix(rep(0, 4), ncol = 2)
  return(V)
}

# In these functions, s2 represents residual_variance, and shat2 is an
# estimate of it.

# The log likelihood function for SER model (based on summary data
# betahat, shat2) as a function of prior variance V.
#
#' @importFrom Matrix colSums
#' @importFrom stats dnorm
#' @importFrom mvtnorm dmvnorm
loglik = function (lV, betahat, shat2, prior_weights) { # V is a vector
   p = length(betahat)/2
   log_a = lV[1]
   log_c = lV[2]
   rho = lV[3]

   a = exp(log_a)
   c = exp(log_c)
   b = rho * sqrt(a * c)
   V = matrix(c(a, b, b, c), ncol = 2)
   #V = as.matrix(rbind(V[1:2], V[2:3]))
  #log(bf) for each SNP
  #lbf = dnorm(betahat,0,sqrt(V + shat2),log = TRUE) -
  #      dnorm(betahat,0,sqrt(shat2),log = TRUE)
  # lbf = mapply(function(i) {
  #           mvtnorm::dmvnorm(betahat[c(i, i+p)], mean = rep(0,2), sigma = as.matrix((V+shat2[c(i, i+p), c(i, i+p)])), log = TRUE) -
  #   	    mvtnorm::dmvnorm(betahat[c(i, i+p)], mean = rep(0,2), sigma = as.matrix((shat2[c(i, i+p), c(i, i+p)])), log = TRUE)
  #  	  }, 1:p)
  # lpo = lbf + log(prior_weights + sqrt(.Machine$double.eps))

  # # Deal with special case of infinite shat2 (e.g., happens if X does
  # # not vary).
  # infinite_ind = unique(c(is.infinite(diag(shat2[1:p, 1:p])),
	# 		  is.infinite(diag(shat2[1:p, (p+1):(2*p)])),
	# 		  is.infinite(diag(shat2[(p+1):(2*p), (p+1):(2*p)]))))
  # lbf[c(infinite_ind, infinite_ind+p)] = 0
  # lpo[c(infinite_ind, infinite_ind+p)] = 0
  
  sv = shat2_blocks(shat2, p)
  lbf = lbf_2df(betahat, sv$a, sv$b, sv$c, V)
  lpo = lbf + log(prior_weights + sqrt(.Machine$double.eps))

  # Deal with special case of infinite shat2 (e.g., happens if X does
  # not vary).
  inf_ind = which(is.infinite(sv$a) | is.infinite(sv$b) | is.infinite(sv$c))
  if (length(inf_ind) > 0) { lbf[inf_ind] = 0; lpo[inf_ind] = 0 }

  maxlpo = max(lpo)
  w_weighted = exp(lpo - maxlpo)
  weighted_sum_w = sum(w_weighted)
  return(log(weighted_sum_w) + maxlpo)
}

neg.loglik.logscale = function(lV,betahat,shat2,prior_weights) { #lV is a vector
  return(-loglik(lV,betahat,shat2,prior_weights))
}


#' @importFrom Matrix colSums
#' @importFrom stats dnorm
loglik.grad = function(V, betahat, shat2, prior_weights) {

  # log(bf) for each SNP.
  lbf = dnorm(betahat,0,sqrt(V + shat2),log = TRUE) -
        dnorm(betahat,0,sqrt(shat2),log = TRUE)
  lpo = lbf + log(prior_weights + sqrt(.Machine$double.eps))

  # Deal with special case of infinite shat2 (e.g., happens if X does
  # not vary).
  lbf[is.infinite(shat2)] = 0
  lpo[is.infinite(shat2)] = 0

  maxlpo = max(lpo)
  w_weighted = exp(lpo - maxlpo)
  weighted_sum_w = sum(w_weighted)
  alpha = w_weighted / weighted_sum_w
  return(sum(alpha * lbf.grad(V,shat2,betahat^2/shat2)))
}

# Define loglikelihood and gradient as function of lV:=log(V)
# to improve numerical optimization
negloglik.grad.logscale = function (lV, betahat, shat2, prior_weights)
  -exp(lV) * loglik.grad(exp(lV),betahat,shat2,prior_weights)

# Vector of gradients of logBF_j for each j, with respect to prior
# variance V.
lbf.grad = function (V, shat2, T2) {
  l = 0.5*(1/(V + shat2)) * ((shat2/(V + shat2))*T2 - 1)
  l[is.nan(l)] = 0
  return(l)
}

lbf = function (V, shat2, T2) {
  l = 0.5*log(shat2/(V + shat2)) + 0.5*T2*(V/(V + shat2))
  l[is.nan(l)] = 0
  return(l)
}


# Per-SNP 2x2 blocks of shat2 as three p-vectors (a = var(bG), b = cov, c = var(bGxE)).
# Accepts either a list(a, b, c) or the 2p x 2p block-diagonal matrix.
shat2_blocks = function (shat2, p) {
  if (is.list(shat2)) return(shat2)
  d = Matrix::diag(shat2)
  list(a = d[1:p], b = as.vector(shat2[cbind(1:p, p + (1:p))]), c = d[p + (1:p)])
}

# Vectorised log Bayes factor of the 2-df SER for all p SNPs at once:
#   log N2(bhat_j; 0, S_j + V) - log N2(bhat_j; 0, S_j),  S_j = [[a_j, b_j], [b_j, c_j]]
# SER log-likelihood (log of the prior-weighted average BF) for a 2 x 2
# prior covariance V given as a matrix; V = 0 gives the null (BF = 1).
ser_loglik_V = function (V, betahat, shat2, prior_weights) {
  p = length(betahat)/2
  sv = shat2_blocks(shat2, p)
  lbf = lbf_2df(betahat, sv$a, sv$b, sv$c, V)
  inf_ind = which(is.infinite(sv$a) | is.infinite(sv$b) | is.infinite(sv$c))
  if (length(inf_ind) > 0) lbf[inf_ind] = 0
  lbf[is.nan(lbf)] = 0
  lpo = lbf + log(prior_weights + sqrt(.Machine$double.eps))
  m = max(lpo)
  m + log(sum(exp(lpo - m)))
}

lbf_2df = function (betahat, a, b, c, V) {
  p  = length(a)
  b1 = betahat[1:p]; b2 = betahat[p + (1:p)]
  detS = a*c - b^2
  qS   = (c*b1^2 - 2*b*b1*b2 + a*b2^2) / detS
  ta = a + V[1,1]; tb = b + V[1,2]; tc = c + V[2,2]
  detT = ta*tc - tb^2
  qT   = (tc*b1^2 - 2*tb*b1*b2 + ta*b2^2) / detT
  0.5*(log(detS) - log(detT)) + 0.5*(qS - qT)
}