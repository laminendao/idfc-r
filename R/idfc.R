split_by_sign <- function(X, labels) {
  out <- labels
  nxt <- max(labels) + 1L
  for (k in sort(unique(labels))) {
    idx <- which(labels == k)
    if (length(idx) < 2) next
    e <- eigen(stats::cor(X[, idx, drop = FALSE]), symmetric = TRUE)
    v <- e$vectors[, 1]
    v <- v * sign(v[which.max(abs(v))])
    neg <- idx[v < 0]
    if (length(neg) > 0 && length(neg) < length(idx)) {
      out[neg] <- nxt
      nxt <- nxt + 1L
    }
  }
  out
}

#' Interpretable Divisive Feature Clustering
#'
#' Unsupervised feature selection in three steps (Ndao et al., 2026):
#' \enumerate{
#'   \item initialisation by divisive VARCLUS-type clustering ([varclus()]);
#'     clusters smaller than `min_cluster_size` start in a group of atypical features;
#'   \item refinement by the CLV algorithm with the K+1 strategy ([clv_kmeans()]):
#'     features too weakly related to every cluster are set aside;
#'   \item selection of one prototype per cluster: the feature most correlated with
#'     the cluster's latent component.
#' }
#'
#' @param X numeric data frame or matrix (observations in rows, features in columns).
#'   No missing values and no constant columns.
#' @param method `"local"` (default) groups positively correlated features around their
#'   centroid; `"directional"` ignores the sign of correlations (first principal component).
#' @param rho threshold of the K+1 strategy, in \[0, 1\]. Higher values set more features
#'   aside; `0` disables the atypical group.
#' @param maxeigval2 VARCLUS stopping rule (split while the second eigenvalue exceeds it).
#' @param maxclus optional cap on the number of VARCLUS clusters.
#' @param split_signs with `method = "local"`, split each VARCLUS cluster into its
#'   positively and negatively loaded features before CLV.
#' @param min_cluster_size initialisation only: VARCLUS clusters with fewer features
#'   start in the atypical group (`1` keeps every cluster).
#' @param prototype `"r2"` (largest squared correlation) or `"cor"` (largest signed
#'   correlation, `method = "local"` only).
#' @param include_atypical keep the atypical features in the selection
#'   (IDFC\eqn{_{K+1}}) or only the prototypes (IDFC\eqn{_K}).
#' @param standardize scale features to unit variance before CLV.
#' @param init_labels optional initial partition replacing the VARCLUS step
#'   (positive integers = clusters, 0 = atypical).
#' @param iter_max maximum number of CLV iterations.
#'
#' @return An object of class `"idfc"`: a list with
#' \describe{
#'   \item{clusters}{named list of feature names, one element per cluster}
#'   \item{prototypes}{one selected feature per cluster}
#'   \item{atypical}{features set aside}
#'   \item{selected}{features kept by [predict.idfc()]}
#'   \item{labels}{final cluster of each feature (0 = atypical)}
#'   \item{init_labels}{partition after the initialisation step}
#'   \item{loadings}{data frame of correlations with the latent components}
#'   \item{components}{matrix of latent components (n x K)}
#'   \item{varclus}{VARCLUS output, or `NULL` when `init_labels` is supplied}
#'   \item{criterion, n_iter}{final CLV criterion and number of iterations}
#'   \item{call, params}{the call and the parameters used}
#' }
#'
#' @references Ndao, M. L., Youness, G., Niang, N. and Saporta, G. (2026).
#'   Explainable Remaining Useful Life Prediction Using Interpretable Divisive Feature
#'   Clustering. \emph{Applied Stochastic Models in Business and Industry}, 42, e70084.
#'   \doi{10.1002/asmb.70084}
#'
#'   Vigneau, E. and Chen, M. (2016). Dimensionality reduction by clustering of variables
#'   while setting aside atypical variables. \emph{Electronic Journal of Applied
#'   Statistical Analysis}, 9(1), 134-153.
#'
#' @examples
#' set.seed(42)
#' n <- 300
#' f <- matrix(rnorm(3 * n), n)
#' X <- data.frame(
#'   a1 = f[, 1] + rnorm(n, sd = .3), a2 = f[, 1] + rnorm(n, sd = .3), a3 = f[, 1] + rnorm(n, sd = .3),
#'   b1 = f[, 2] + rnorm(n, sd = .3), b2 = f[, 2] + rnorm(n, sd = .3), b3 = f[, 2] + rnorm(n, sd = .3),
#'   noise = rnorm(n)
#' )
#' fit <- idfc(X, rho = 0.5)
#' fit
#' summary(fit)
#' head(predict(fit, X))
#' @export
idfc <- function(X, method = c("local", "directional"), rho = 0.5, maxeigval2 = 1,
                 maxclus = NULL, split_signs = TRUE, min_cluster_size = 2,
                 prototype = c("r2", "cor"), include_atypical = TRUE,
                 standardize = TRUE, init_labels = NULL, iter_max = 20) {
  cl <- match.call()
  method <- match.arg(method)
  prototype <- match.arg(prototype)
  if (method == "directional" && prototype == "cor")
    stop("prototype = 'cor' is only meaningful with method = 'local'")
  if (!is.numeric(rho) || rho < 0 || rho > 1) stop("rho must lie in [0, 1]")
  if (min_cluster_size < 1 || min_cluster_size != round(min_cluster_size))
    stop("min_cluster_size must be a positive integer")

  X <- as.data.frame(X)
  if (is.null(colnames(X)) || any(colnames(X) == ""))
    colnames(X) <- paste0("x", seq_len(ncol(X)))
  if (!all(vapply(X, is.numeric, TRUE))) stop("all columns of X must be numeric")
  M <- as.matrix(X)
  if (anyNA(M)) stop("idfc does not handle missing values")
  const <- apply(M, 2, stats::sd) == 0
  if (any(const)) stop("constant features: ", paste(colnames(M)[const], collapse = ", "))
  nm <- colnames(M)

  # Step 1: initial partition
  vc <- NULL
  if (!is.null(init_labels)) {
    init <- as.integer(init_labels)
  } else {
    vc <- varclus(M, maxeigval2 = maxeigval2, maxclus = maxclus)
    raw <- unname(vc$labels)
    if (method == "local" && split_signs) raw <- split_by_sign(M, raw)
    init <- raw
    if (min_cluster_size > 1) {
      sizes <- tabulate(raw)
      init[sizes[raw] < min_cluster_size] <- 0L
    }
  }
  if (rho == 0 && any(init == 0)) init[init == 0] <- max(init) + 1L

  # Step 2: CLV refinement
  res <- clv_kmeans(M, init, method = method, rho = if (rho > 0) rho else NULL,
                    standardize = standardize, iter_max = iter_max)

  kept <- Filter(function(k) any(res$labels == k), seq_len(ncol(res$components)))
  labels <- integer(length(nm))
  for (j in seq_along(kept)) labels[res$labels == kept[j]] <- j
  names(labels) <- nm
  comp <- res$components[, kept, drop = FALSE]
  K <- length(kept)
  if (K > 0) colnames(comp) <- paste0("C", seq_len(K))

  # Step 3: prototypes
  clusters <- stats::setNames(lapply(seq_len(K), function(k) nm[labels == k]),
                              if (K > 0) paste0("C", seq_len(K)) else character(0))
  rows <- list()
  prototypes <- character(K)
  for (k in seq_len(K)) {
    idx <- which(labels == k)
    r <- as.vector(stats::cor(comp[, k], M[, idx, drop = FALSE]))
    score <- if (prototype == "r2") r^2 else r
    best <- idx[which.max(score)]
    prototypes[k] <- nm[best]
    rows[[k]] <- data.frame(cluster = paste0("C", k), feature = nm[idx], corr = r, r2 = r^2,
                            prototype = idx == best, stringsAsFactors = FALSE)
  }
  loadings <- if (K > 0) do.call(rbind, rows) else
    data.frame(cluster = character(0), feature = character(0), corr = numeric(0),
               r2 = numeric(0), prototype = logical(0))
  rownames(loadings) <- NULL
  atypical <- nm[labels == 0]
  init_out <- res$init_labels
  names(init_out) <- nm

  structure(list(
    clusters = clusters, prototypes = prototypes, atypical = atypical,
    selected = if (include_atypical) c(prototypes, atypical) else prototypes,
    labels = labels, init_labels = init_out, loadings = loadings, components = comp,
    varclus = vc, criterion = res$criterion, n_iter = res$n_iter, call = cl,
    params = list(method = method, rho = rho, maxeigval2 = maxeigval2,
                  split_signs = split_signs, min_cluster_size = min_cluster_size,
                  prototype = prototype, include_atypical = include_atypical)
  ), class = "idfc")
}

#' @export
print.idfc <- function(x, ...) {
  cat("IDFC (method = ", x$params$method, ", rho = ", x$params$rho, ")\n", sep = "")
  cat(length(x$clusters), " clusters, ", length(x$atypical), " atypical feature(s), ",
      x$n_iter, " CLV iteration(s)\n\n", sep = "")
  for (k in names(x$clusters)) {
    f <- x$clusters[[k]]
    p <- x$prototypes[match(k, names(x$clusters))]
    f[f == p] <- paste0("[", p, "]")
    cat("  ", k, ": ", paste(f, collapse = ", "), "\n", sep = "")
  }
  cat("  Atypical: ", if (length(x$atypical)) paste(x$atypical, collapse = ", ") else "-", "\n", sep = "")
  cat("\nSelected features: ", paste(x$selected, collapse = ", "), "\n", sep = "")
  cat("([ ] = cluster prototype)\n")
  invisible(x)
}

#' Summary of an IDFC fit
#'
#' @param object an `"idfc"` object.
#' @param ... unused.
#' @return A data frame with one row per feature: cluster (or `"Atypical"`),
#'   correlation and squared correlation with the cluster's latent component,
#'   and whether the feature is the cluster's prototype.
#' @export
summary.idfc <- function(object, ...) {
  atyp <- data.frame(cluster = rep("Atypical", length(object$atypical)),
                     feature = object$atypical, corr = rep(NA_real_, length(object$atypical)),
                     r2 = rep(NA_real_, length(object$atypical)),
                     prototype = rep(FALSE, length(object$atypical)), stringsAsFactors = FALSE)
  out <- rbind(object$loadings, atyp)
  rownames(out) <- NULL
  out
}

#' Keep the features selected by IDFC
#'
#' @param object an `"idfc"` object.
#' @param newdata data frame or matrix with (at least) the original feature names.
#' @param ... unused.
#' @return `newdata` restricted to `object$selected`, in that order.
#' @export
predict.idfc <- function(object, newdata, ...) {
  missing_cols <- setdiff(object$selected, colnames(newdata))
  if (length(missing_cols)) stop("newdata lacks: ", paste(missing_cols, collapse = ", "))
  newdata[, object$selected, drop = FALSE]
}
