correig <- function(R, idx, n_pcs = 2) {
  if (length(idx) <= 1) {
    return(list(values = c(length(idx), rep(0, n_pcs - 1)), vectors = NULL))
  }
  e <- eigen(R[idx, idx, drop = FALSE], symmetric = TRUE)
  list(values = e$values[1:n_pcs], vectors = e$vectors[, 1:n_pcs, drop = FALSE])
}

tot_var <- function(R, ...) {
  cl <- list(...)
  sum(vapply(cl, function(c) if (length(c)) correig(R, c)$values[1] else 0, 0))
}

reassign <- function(R, c1, c2, order = c(c1, c2)) {
  f1 <- c1
  f2 <- c2
  check_var <- max_var <- tot_var(R, c1, c2)
  repeat {
    for (f in order) {
      n1 <- f1
      n2 <- f2
      if (f %in% n1) {
        n1 <- n1[n1 != f]
        n2 <- c(n2, f)
      } else if (f %in% n2) {
        n2 <- n2[n2 != f]
        n1 <- c(n1, f)
      } else {
        next
      }
      new_var <- tot_var(R, n1, n2)
      if (new_var > check_var) {
        check_var <- new_var
        f1 <- n1
        f2 <- n2
      }
    }
    if (max_var == check_var) break
    max_var <- check_var
  }
  list(c1 = f1, c2 = f2, var = max_var)
}

#' Divisive VARCLUS-type clustering of variables
#'
#' Initialisation step of IDFC. The cluster with the largest second eigenvalue
#' is split while that eigenvalue exceeds `maxeigval2`. The first two
#' eigenvectors are quartimax-rotated, each variable goes to the rotated
#' component it is most correlated with (in absolute value), and variables are
#' then moved between the two new clusters as long as this increases the
#' variance explained by the clusters' first components. The splitting logic
#' follows SAS PROC VARCLUS and the Python package `varclushi`.
#'
#' @param X numeric matrix or data frame (observations in rows).
#' @param maxeigval2 a cluster is split while its second eigenvalue exceeds this value.
#' @param maxclus optional maximum number of clusters.
#' @return A list with `labels` (integer cluster of each column, in column
#'   order, starting at 1) and `info` (a data frame with the size and first
#'   two eigenvalues of each cluster).
#' @examples
#' set.seed(1)
#' f <- matrix(rnorm(600), 200)
#' X <- cbind(f[, 1] + 0.3 * matrix(rnorm(600), 200), f[, 2] + 0.3 * matrix(rnorm(600), 200))
#' varclus(X)$labels
#' @export
varclus <- function(X, maxeigval2 = 1, maxclus = NULL) {
  X <- as.matrix(X)
  p <- ncol(X)
  R <- stats::cor(X)
  clusters <- list(seq_len(p))
  eig2 <- correig(R, clusters[[1]])$values[2]

  repeat {
    if (!is.null(maxclus) && length(clusters) >= maxclus) break
    idx <- which.max(eig2)
    if (eig2[idx] <= maxeigval2) break
    split <- clusters[[idx]]
    e <- correig(R, split)
    if (e$values[2] <= maxeigval2) break

    r <- quartimax(e$vectors)
    sub <- R[split, split, drop = FALSE]
    sig1 <- sqrt(drop(t(r[, 1]) %*% sub %*% r[, 1]))
    sig2 <- sqrt(drop(t(r[, 2]) %*% sub %*% r[, 2]))
    cor1 <- drop(t(r[, 1]) %*% sub) / sig1
    cor2 <- drop(t(r[, 2]) %*% sub) / sig2
    to1 <- abs(cor1) > abs(cor2)
    rs <- reassign(R, split[to1], split[!to1])

    clusters[[idx]] <- rs$c1
    eig2[idx] <- correig(R, rs$c1)$values[2]
    clusters[[length(clusters) + 1]] <- rs$c2
    eig2 <- c(eig2, correig(R, rs$c2)$values[2])
  }

  labels <- integer(p)
  for (k in seq_along(clusters)) labels[clusters[[k]]] <- k
  names(labels) <- colnames(X)
  info <- do.call(rbind, lapply(seq_along(clusters), function(k) {
    v <- correig(R, clusters[[k]])$values
    data.frame(cluster = k, size = length(clusters[[k]]), eigval1 = v[1], eigval2 = v[2])
  }))
  list(labels = labels, info = info)
}
