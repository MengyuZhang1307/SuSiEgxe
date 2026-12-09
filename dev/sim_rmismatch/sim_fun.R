# Simulated data only. Genotypes with AR(1)-type LD, binary exposure, 2-df GWIS summary stats.
fcor = function(G) { Z = scale(G); crossprod(Z)/(nrow(G)-1) }
sim_geno = function(n, p, rho, maf = NULL) {
  if (is.null(maf)) maf = runif(p, 0.1, 0.5)
  hap = function() {
    z = matrix(rnorm(n*p), n, p)
    for (j in 2:p) z[,j] = rho*z[,j-1] + sqrt(1-rho^2)*z[,j]
    sweep(z, 2, qnorm(1-maf), ">")*1
  }
  hap() + hap()
}
gwis = function(G, E, y) {
  p = ncol(G); out = matrix(NA, p, 5)
  for (j in 1:p) {
    X = cbind(1, E, G[,j], G[,j]*E)
    XtXi = solve(crossprod(X)); b = XtXi %*% crossprod(X, y)
    s2 = sum((y - X %*% b)^2)/(nrow(X)-4); V = s2*XtXi
    out[j,] = c(b[3], b[4], sqrt(V[3,3]), sqrt(V[4,4]), V[3,4])
  }
  colnames(out) = c("bhat","bhat_gxe","shat","shat_gxe","covhat"); as.data.frame(out)
}
sim_data = function(seed, n = 20000, p = 200, rho = 0.9, causal = c(60, 140),
                    bG = c(0.15, 0.05), bE = c(0.05, 0.10), B = 500, rho_ref = rho) {
  set.seed(seed)
  maf = runif(p, 0.1, 0.5)
  G = sim_geno(n, p, rho, maf); E = rbinom(n, 1, 0.4)
  y = drop(G[,causal,drop=FALSE] %*% bG + (G[,causal,drop=FALSE]*E) %*% bE) + 0.3*E + rnorm(n)
  ss = gwis(G, E, y)
  list(ss = ss, R_in = fcor(G), R_ref = fcor(sim_geno(B, p, rho_ref, maf)), B = B, causal = causal)
}
fit_gxe = function(d, R, ...) with(d$ss, susie_rss_gxe(bhat = bhat, bhat_gxe = bhat_gxe, shat = shat,
    shat_gxe = shat_gxe, covhat = covhat, R = R, ...))
