suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
library(mclust)
count <- round(exp(as.matrix(iris[, 1:4])))
dat <- suppressWarnings(prepare_data(count, data.frame(Species = iris$Species)))
truth <- iris$Species

grid <- expand.grid(offset = c("TSS", "none"), covariance = c("spherical", "diagonal", "full"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) tryCatch({
  f <- if (grid$offset[g] == "TSS") Abundance ~ 1 + offset(log(Offset)) else Abundance ~ 1
  set.seed(1)
  t0 <- proc.time()[3]
  fam <- eval(bquote(PLNmixture(.(f), data = dat, clusters = 1:6, control = PLNmixture_param(covariance = grid$covariance[g], trace = 0))))
  data.frame(grid[g, ], k = fam$clusters,
             loglik = sapply(fam$models, `[[`, "loglik"), BIC = sapply(fam$models, `[[`, "BIC"),
             ICL = sapply(fam$models, `[[`, "ICL"),
             ARI = sapply(fam$models, function(m) aricode::ARI(m$memberships, truth)),
             time = proc.time()[3] - t0)
}, error = function(e) conditionMessage(e)), mc.cores = 4)
print(res[sapply(res, is.character)])
pln <- do.call(rbind, res)

## Gaussian mixtures on the log-counts (log(count) ~ latent if Poisson noise neglected)
L <- log(count)
mcl <- do.call(rbind, lapply(c("EII", "VII", "VVI", "VVV"), function(mn) {
  b <- mclustBIC(L, G = 1:6, modelNames = mn, verbose = FALSE)
  ic <- mclustICL(L, G = 1:6, modelNames = mn, verbose = FALSE)
  data.frame(model = mn, k = 1:6, BIC = as.numeric(b[, 1]), ICL = as.numeric(ic[, 1]),
             ARI = sapply(1:6, function(G) { m <- Mclust(L, G = G, modelNames = mn, verbose = FALSE); if (is.null(m)) NA else aricode::ARI(m$classification, truth) }))
}))
saveRDS(list(pln = pln, mclust = mcl), "study1.rds")
