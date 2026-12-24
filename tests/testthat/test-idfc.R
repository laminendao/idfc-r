blocks <- function() read.csv(test_path("fixtures", "blocks.csv"))

groups_of <- function(fit) sort(vapply(fit$clusters, function(f) paste(sort(f), collapse = ","), ""))

test_that("local IDFC recovers the blocks and the atypical feature", {
  fit <- idfc(blocks(), method = "local", rho = 0.5)
  expect_equal(unname(groups_of(fit)),
               c("a0,a1,a2,a3", "b0,b1,b2", "c0,c1,c2", "d0,d1,d2"))
  expect_equal(fit$atypical, "noise")
  expect_length(fit$prototypes, 4)
})

test_that("directional IDFC merges negatively correlated blocks", {
  fit <- idfc(blocks(), method = "directional", rho = 0.5)
  expect_true("a0,a1,a2,a3,c0,c1,c2" %in% groups_of(fit))
  expect_true("noise" %in% fit$atypical)
})

test_that("results are identical to the Python implementation", {
  X <- blocks()
  ref <- read.csv(test_path("fixtures", "blocks_expected_python.csv"))
  for (m in unique(ref$method)) for (r in unique(ref$rho)) {
    sub <- ref[ref$method == m & ref$rho == r, ]
    fit <- idfc(X, method = m, rho = r)
    expect_equal(unname(fit$labels[sub$feature]), sub$label, info = paste(m, r))
    expect_setequal(fit$selected, sub$feature[as.character(sub$selected) %in% c("True", "TRUE")])
  }
})

test_that("the CLV port matches ClustVarLV::CLV_kmeans (K+1 strategy)", {
  skip_if_not_installed("ClustVarLV")
  X <- blocks()
  init <- varclus(X)$labels
  for (m in c("local", "directional")) for (r in c(0.3, 0.5)) {
    ref <- ClustVarLV::CLV_kmeans(X, method = m, clust = unname(init),
                                  strategy = "kplusone", rho = r)
    mine <- clv_kmeans(X, init, method = m, rho = r)
    expect_equal(unname(ref$clusters[2, ]), mine$labels, info = paste(m, r))
  }
})

test_that("varclus labels follow the column order", {
  X <- blocks()
  lab <- varclus(X)$labels
  for (k in unique(lab)) {
    pre <- unique(substr(setdiff(names(lab)[lab == k], "noise"), 1, 1))
    expect_true(all(pre %in% c("a", "c")) || length(pre) == 1)
  }
})

test_that("predict keeps prototypes and, optionally, atypical features", {
  X <- blocks()
  fit <- idfc(X, rho = 0.5)
  expect_equal(colnames(predict(fit, X)), c(fit$prototypes, "noise"))
  fit_k <- idfc(X, rho = 0.5, include_atypical = FALSE)
  expect_equal(colnames(predict(fit_k, X)), fit_k$prototypes)
  expect_error(predict(fit, X[, 1:2]))
})

test_that("summary returns one row per feature", {
  fit <- idfc(blocks(), rho = 0.5)
  s <- summary(fit)
  expect_equal(nrow(s), ncol(blocks()))
  expect_equal(sum(s$prototype), length(fit$prototypes))
  expect_output(print(fit), "clusters")
})

test_that("rho = 0 disables the atypical group", {
  expect_length(idfc(blocks(), rho = 0)$atypical, 0)
})

test_that("min_cluster_size only affects the initialisation", {
  X <- blocks()
  fit <- idfc(X, rho = 0.5, min_cluster_size = 4)
  sizes <- table(fit$init_labels[fit$init_labels != 0])
  expect_true(all(sizes >= 4))
  expect_error(idfc(X, min_cluster_size = 0))
})

test_that("a user-supplied initial partition replaces VARCLUS", {
  X <- blocks()
  init <- ifelse(substr(colnames(X), 1, 1) %in% c("a", "b"), 1L, 2L)
  fit <- idfc(X, rho = 0.5, init_labels = init)
  expect_null(fit$varclus)
  expect_gte(length(fit$clusters), 2)
})

test_that("invalid inputs are rejected", {
  X <- blocks()
  expect_error(idfc(X, method = "foo"))
  expect_error(idfc(X, method = "directional", prototype = "cor"))
  expect_error(idfc(X, rho = 1.5))
  X$const <- 1
  expect_error(idfc(X), "constant")
  X$const <- NULL
  X[1, 1] <- NA
  expect_error(idfc(X), "missing")
})
