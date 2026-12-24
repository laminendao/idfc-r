# Orthogonal quartimax rotation by the gradient projection algorithm
# (Bernaards & Jennrich, 2005). Same routine as the Python implementation.

quartimax_obj <- function(L) {
  list(grad = -(L^3), crit = -sum(diag(crossprod(L^2))) / 4)
}

quartimax <- function(loadings, max_iter = 500, tol = 1e-5) {
  A <- as.matrix(loadings)
  Tm <- diag(ncol(A))
  alpha <- 1
  obj <- quartimax_obj(A %*% Tm)
  G <- crossprod(A, obj$grad)
  crit <- obj$crit
  for (it in 0:max_iter) {
    M <- crossprod(Tm, G)
    S <- (M + t(M)) / 2
    Gp <- G - Tm %*% S
    s <- sqrt(sum(diag(crossprod(Gp))))
    if (s < tol) break
    alpha <- 2 * alpha
    for (j in 0:10) {
      Xr <- Tm - alpha * Gp
      sv <- svd(Xr)
      Tnew <- sv$u %*% t(sv$v)
      objt <- quartimax_obj(A %*% Tnew)
      if (objt$crit < crit - 0.5 * s^2 * alpha) break
      alpha <- alpha / 2
    }
    Tm <- Tnew
    crit <- objt$crit
    G <- crossprod(A, objt$grad)
  }
  A %*% Tm
}
