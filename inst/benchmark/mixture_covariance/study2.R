suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
count <- round(exp(as.matrix(iris[, 1:4])))
dat <- suppressWarnings(prepare_data(count, data.frame(Species = iris$Species)))
truth <- iris$Species
grid <- expand.grid(offset = c("TSS", "none"), covariance = c("spherical", "diagonal", "full"), start = c("default", "truth"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) {
  f <- if (grid$offset[g] == "TSS") Abundance ~ 1 + offset(log(Offset)) else Abundance ~ 1
  ctrl <- PLNmixture_param(covariance = grid$covariance[g], trace = 0, smoothing = if (grid$start[g] == "truth") "none" else "both",
                           init_cl = if (grid$start[g] == "truth") list(as.integer(truth)) else c("kmeans", "chain"))
  set.seed(1)
  m <- eval(bquote(PLNmixture(.(f), data = dat, clusters = 3, control = ctrl)))$models[[1]]
  data.frame(grid[g, ], loglik = m$loglik, BIC = m$BIC, ARI = aricode::ARI(m$memberships, truth),
             tab = paste(apply(table(m$memberships, truth), 1, paste, collapse = "/"), collapse = " | "))
}, mc.cores = 4)
r <- do.call(rbind, res); r$loglik <- round(r$loglik, 1); r$BIC <- round(r$BIC); r$ARI <- round(r$ARI, 2)
print(r[order(r$offset, r$covariance, r$start), ], row.names = FALSE)

library(mclust)
b <- mclustBIC(iris[, 1:4], G = 1:6, verbose = FALSE)
cat("\nmclust on iris (continuous): best BIC per model and selected G\n")
print(apply(b, 2, function(x) c(G = which.max(x), BIC = round(max(x, na.rm = TRUE)))))
cat("ARI at G = 3: ", sapply(c("EII","VII","VVI","EEE","VEV","VVV"), function(mn) round(aricode::ARI(Mclust(iris[,1:4], G = 3, modelNames = mn, verbose = FALSE)$classification, truth), 2)), "\n")
