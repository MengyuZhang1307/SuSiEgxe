# Small simulated region: AR(1) LD, binary exposure, 2-df summary statistics.
sim_region = function (seed, n = 4000, p = 60, rho = 0.8, causal = c(20,45),
                       B = 300) {
  set.seed(seed)
  maf = runif(p,0.1,0.5)
  geno = function (m) {
    hap = function () {
      z = matrix(rnorm(m*p),m,p)
      for (j in 2:p) z[,j] = rho*z[,j-1] + sqrt(1 - rho^2)*z[,j]
      sweep(z,2,qnorm(1 - maf),">")*1
    }
    hap() + hap()
  }
  G = geno(n); E = rbinom(n,1,0.4)
  y = drop(G[,causal] %*% c(0.3,0.1) + (G[,causal]*E) %*% c(0.1,0.25)) + rnorm(n)
  ss = t(sapply(1:p,function (j) {
    X = cbind(1,E,G[,j],G[,j]*E)
    A = solve(crossprod(X)); b = A %*% crossprod(X,y)
    V = sum((y - X %*% b)^2)/(n - 4) * A
    c(b[3],b[4],sqrt(V[3,3]),sqrt(V[4,4]),V[3,4])
  }))
  list(bhat = ss[,1],bhat_gxe = ss[,2],shat = ss[,3],shat_gxe = ss[,4],
       covhat = ss[,5],R = cor(geno(B)),B = B)
}
fit = function (d, ...)
  suppressMessages(susie_rss_gxe(bhat = d$bhat,bhat_gxe = d$bhat_gxe,
    shat = d$shat,shat_gxe = d$shat_gxe,covhat = d$covhat,R = d$R,L = 4,...))

test_that("mismatch covariance is zero without other effects and PSD otherwise", {
  d = sim_region(1)
  p = length(d$bhat)
  a = runif(p,1,2); cc = runif(p,0.2,0.8); dd = runif(p,1,2)
  mm = mismatch_setup_gxe(d$R,a,cc,dd,d$B)
  S0 = mismatch_cov_gxe(mm,rep(0,2*p),rep(0,2*p))
  expect_true(all(unlist(S0) == 0))
  b = rnorm(2*p)
  KtK = rbind(cbind(sqrt(tcrossprod(a))*d$R,sqrt(tcrossprod(cc))*d$R),
              cbind(sqrt(tcrossprod(cc))*d$R,sqrt(tcrossprod(dd))*d$R))
  S = mismatch_cov_gxe(mm,b,drop(KtK %*% b))
  expect_true(all(S$gg >= 0 & S$ee >= 0 & S$gg*S$ee - S$ge^2 >= -1e-8))

  # Monte Carlo check of the Wishart formula: R drawn from B samples.
  set.seed(2)
  Rt = d$R[1:8,1:8]; ix = c(1:8,p + (1:8)); b8 = rnorm(16)
  a8 = a[1:8]; c8 = cc[1:8]; d8 = dd[1:8]
  K = function (R) rbind(cbind(sqrt(tcrossprod(a8))*R,sqrt(tcrossprod(c8))*R),
                         cbind(sqrt(tcrossprod(c8))*R,sqrt(tcrossprod(d8))*R))
  Bn = 400
  e = t(replicate(4000,{
    X = matrix(rnorm(Bn*8),Bn,8) %*% chol(Rt)
    drop((K(crossprod(X)/Bn) - K(Rt)) %*% b8)}))
  mm8 = mismatch_setup_gxe(Rt,a8,c8,d8,Bn)
  S8 = mismatch_cov_gxe(mm8,b8,drop(K(Rt) %*% b8))
  expect_equal(apply(e[,1:8],2,var),S8$gg/Bn,tolerance = 0.15)
  expect_equal(apply(e[,9:16],2,var),S8$ee/Bn,tolerance = 0.15)
  expect_equal(sapply(1:8,function (j) cov(e[,j],e[,8 + j])),S8$ge/Bn,
               tolerance = 0.15)
})

test_that("a very large panel gives the fit without the correction", {
  d = sim_region(3)
  f0 = fit(d,convergence_method = "pip")
  f0 = fit(d,convergence_method = "pip",tol = 1e-8)
  f1 = fit(d,R_finite = 1e12,tol = 1e-8)
  expect_equal(f1$alpha,f0$alpha,tolerance = 1e-5)
  expect_equal(f1$mu,f0$mu,tolerance = 1e-5)
})

test_that("R_finite runs and returns diagnostics", {
  d = sim_region(4)
  f0 = fit(d,convergence_method = "pip")
  f1 = fit(d,R_finite = d$B)
  expect_true(f1$converged)
  expect_true(all(f1$lbf <= f0$lbf + 1e-6))
  dg = f1$R_finite_diagnostics
  expect_equal(dg$B,d$B)
  expect_true(all(is.na(f1$elbo)))

  # R_mismatch is not supported: "none" is harmless, "eb" must not be ignored.
  expect_equal(fit(d,R_finite = d$B,R_mismatch = "none")$pip,f1$pip)
  expect_error(fit(d,R_finite = d$B,R_mismatch = "eb"),"not supported")
  expect_equal(f1$convergence_reason,"alpha_pip_fixed_point")
  expect_equal(dg$p,length(d$bhat))
  expect_equal(length(dg$Rhat_diag_deviation),length(d$bhat))
  at = f1$R_finite_diagnostics$bf_attenuation
  expect_equal(length(at$cs_max),length(f1$sets$cs))
  expect_true(all(at$variant_max >= 0,na.rm = TRUE))
  expect_true(is.logical(f1$R_finite_diagnostics$R_sensitivity_flag))
})

test_that("cycle detection finds a period-2 cycle and averages alpha", {
  a1 = matrix(c(0.9,0.1),1); a2 = matrix(c(0.1,0.9),1)
  s = list(alpha = a1)
  out = check_alpha_pip_cycle_gxe(s,a1[1,],list(a1,a2),list(a1[1,],a2[1,]),
                                  tol = 1e-4)
  expect_equal(out$reason,"alpha_pip_cycle_2")
  expect_equal(out$alpha,(a1 + a2)/2)
  out = check_alpha_pip_cycle_gxe(s,a1[1,],list(a2,a1),list(a2[1,],a1[1,]),
                                  tol = 1e-4)
  expect_equal(out$reason,"alpha_pip_fixed_point")
})

test_that("the diagnostics have the penalty and the flag, without Q_art", {
  d = sim_region(4)
  dg = fit(d,R_finite = d$B)$R_finite_diagnostics
  expect_identical(dg$R_reliability_flag,dg$R_sensitivity_flag)
  expect_null(dg$Q_art)
  expect_error(fit(d,R_finite = d$B,Q_art = TRUE),"not computed")
  expect_equal(length(dg$per_variable_penalty),length(d$bhat))
  expect_true(all(dg$per_variable_penalty >= 0))
})

test_that("with one degree of freedom the covariance is the susieR formula", {
  d = sim_region(6)
  p = length(d$bhat)
  a = runif(p,1,2); b = c(rnorm(p),rep(0,p))
  mm = mismatch_setup_gxe(d$R,a,rep(0,p),rep(0,p),d$B)
  u = sqrt(a)*b[1:p]
  Ru = drop(d$R %*% u)
  S = mismatch_cov_gxe(mm,b,c(sqrt(a)*Ru,rep(0,p)))
  expect_equal(S$gg,a*(Ru^2 + sum(u*Ru)))
  expect_true(all(S$ee == 0 & S$ge == 0))
})

test_that("R_finite = FALSE is off, Inf is allowed", {
  d = sim_region(4)
  f0 = fit(d,convergence_method = "pip")
  expect_null(fit(d,R_finite = FALSE,convergence_method = "pip")$R_finite_diagnostics)
  fi = fit(d,R_finite = Inf,tol = 1e-3)
  expect_equal(fi$pip,f0$pip,tolerance = 1e-3)
})
