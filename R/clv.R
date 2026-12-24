clv_comp <- function(method, Xk) {
  n <- nrow(Xk)
  if (method == "directional") {
    s <- svd(Xk, nu = 1, nv = 0)
    comp <- s$u[, 1] * s$d[1]
    crit <- s$d[1]^2 / (n - 1)
    veccor <- as.vector(stats::cor(comp, Xk))
    jj <- which.max(abs(veccor))
    comp <- sign(veccor[jj]) * comp
  } else {
    comp <- rowMeans(Xk)
    crit <- ncol(Xk) * stats::sd(comp)
  }
  list(comp = comp, crit = crit)
}

clv_affect <- function(method, X, comp, rho) {
  n <- nrow(X)
  sds <- apply(comp, 2, stats::sd)
  compn <- sweep(sweep(comp, 2, colMeans(comp)), 2, sds, "/")
  cova <- crossprod(compn, X) / (n - 1)  # K x p
  if (method == "directional") {
    scores <- cova^2
    noise <- if (!is.null(rho)) rho^2 * apply(X, 2, stats::var) else NULL
  } else {
    scores <- cova
    noise <- if (!is.null(rho)) rho * apply(X, 2, stats::sd) else NULL
  }
  scores[is.na(scores)] <- -Inf
  if (!is.null(noise)) scores <- rbind(scores, noise)
  apply(scores, 2, which.max)
}

#' CLV partitioning of variables with the K+1 strategy
#'
#' Refinement step of IDFC. This is a port of `CLV_kmeans(..., strategy =
#' "kplusone")` from the package ClustVarLV (Vigneau & Qannari 2003; Vigneau &
#' Chen 2016), for complete data without external information. One extension:
#' the initial partition may already contain atypical variables (label 0).
#'
#' @param X numeric matrix or data frame.
#' @param init_labels initial partition: positive integers for clusters, 0 for
#'   variables initially set aside.
#' @param method `"local"` (latent component = centroid, proximity =
#'   covariance) or `"directional"` (first principal component, squared
#'   covariance).
#' @param rho threshold of the K+1 strategy. `NULL` or `0` disables the
#'   additional cluster.
#' @param standardize scale the variables to unit variance.
#' @param iter_max maximum number of iterations.
#' @return A list with `labels` (0 = atypical), `init_labels`, `components`,
#'   `criterion`, `criterion_pct` and `n_iter`.
#' @export
clv_kmeans <- function(X, init_labels, method = c("local", "directional"),
                       rho = 0.5, standardize = TRUE, iter_max = 20) {
  method <- match.arg(method)
  X <- scale(as.matrix(X), center = TRUE, scale = standardize)
  n <- nrow(X)
  p <- ncol(X)
  init <- as.integer(init_labels)
  if (length(init) != p) stop("init_labels must have one entry per column of X")
  levs <- sort(unique(init[init != 0]))
  K <- length(levs)
  if (K == 0) stop("the initial partition has no cluster")
  groups <- ifelse(init == 0, K + 1L, match(init, levs))
  use_noise <- !is.null(rho) && rho != 0
  if (!use_noise && any(groups == K + 1)) stop("atypical variables (label 0) require rho > 0")

  sbegin <- if (method == "directional") sum(apply(X, 2, stats::var)) else sum(apply(X, 2, stats::sd))
  history <- list(groups)
  pcrit_prev <- 0
  n_iter <- 0
  for (it in seq_len(iter_max)) {
    n_iter <- it
    g <- history[[length(history)]]
    comp <- matrix(0, n, K)
    crit <- numeric(K + 1)
    for (k in seq_len(K)) {
      ind <- which(g == k)
      if (length(ind)) {
        cc <- clv_comp(method, X[, ind, drop = FALSE])
        comp[, k] <- cc$comp
        crit[k] <- cc$crit
      }
    }
    ind <- which(g == K + 1)
    if (length(ind)) {
      crit[K + 1] <- if (method == "local") sum(rho * apply(X[, ind, drop = FALSE], 2, stats::sd))
                     else sum(rho^2 * apply(X[, ind, drop = FALSE], 2, stats::var))
    }
    pcrit <- sum(crit) / sbegin
    new_g <- clv_affect(method, X, comp, if (use_noise) rho else NULL)
    if (all(new_g == g)) break
    if (pcrit - pcrit_prev < 1e-5) break
    history[[length(history) + 1]] <- new_g
    pcrit_prev <- pcrit
  }
  labels <- history[[length(history)]]
  labels[labels == K + 1] <- 0L
  init_out <- history[[1]]
  init_out[init_out == K + 1] <- 0L
  names(labels) <- names(init_out) <- colnames(X)
  list(labels = as.integer(labels), init_labels = as.integer(init_out), components = comp,
       criterion = sum(crit), criterion_pct = 100 * sum(crit) / sbegin, n_iter = n_iter)
}
