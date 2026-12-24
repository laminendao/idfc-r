# IDFC on the C-MAPSS FD001 subset (Ndao et al., ASMBI 2026, Table 3).
# Usage: Rscript cmapss_fd001.R path/to/X_cleaned001.csv
# X_cleaned001.csv is the preprocessed FD001 training set (non-constant sensors,
# min-max scaling, exponential smoothing).

library(idfc)

args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "X_cleaned001.csv"
X <- read.csv(path, row.names = 1)

fit <- idfc(X, method = "local", rho = 0.5)
print(fit)
s <- summary(fit)
s[, c("corr", "r2")] <- round(s[, c("corr", "r2")], 3)
print(s, row.names = FALSE)
