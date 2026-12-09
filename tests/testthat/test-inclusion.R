test_that("an effect is kept if either prior variance is above the tolerance", {
  # Effects: main only, GxE only, both zero (switched off).
  alpha = rbind(c(0.98,0.01,0.01),c(0.01,0.98,0.01),c(0.01,0.01,0.98))
  V = list(diag(c(1e-3,1e-13)),diag(c(1e-13,1e-3)),matrix(0,2,2))
  s = structure(list(alpha = alpha,V = V),class = "susie")
  expect_equal(susie_get_pip(s),1 - (1 - alpha[1,])*(1 - alpha[2,]))
  expect_equal(unname(susie_get_cs(s)$cs),list(1L,2L))
})

test_that("the intercept uses the posterior mean of each coefficient", {
  set.seed(1)
  p = 5
  X = matrix(rnorm(500*p),500,p)
  XtX = crossprod(X); cm = runif(2*p)
  f = suppressMessages(susie_suff_stat_gxe(XtX = XtX,XtZ = 0.4*XtX,ZtZ = 0.4*XtX,
    Xty = c(XtX[,2],0.4*XtX[,2]) + rnorm(2*p),yty = 1000,n = 500,
    X_colmeans = cm,y_mean = 3,L = 2,residual_variance = 1,
    estimate_residual_variance = FALSE,standardize = FALSE,
    convergence_method = "pip"))
  bbar = colSums(cbind(f$alpha,f$alpha) * f$mu)
  expect_equal(f$intercept,3 - sum(cm*bbar))
})
