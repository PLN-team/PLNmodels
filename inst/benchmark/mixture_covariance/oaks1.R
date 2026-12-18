suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
data(oaks)
truth <- oaks$tree
grid <- expand.grid(covariance = c("spherical", "diagonal"), covariate = c("none", "distTOground"), start = c("default", "tree"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) {
  f <- if (grid$covariate[g] == "none") Abundance ~ 1 + offset(log(Offset)) else Abundance ~ 1 + distTOground + offset(log(Offset))
  tree_start <- grid$start[g] == "tree"
  ctrl <- PLNmixture_param(covariance = grid$covariance[g], trace = 0, smoothing = if (tree_start) "none" else "both",
                           init_cl = if (tree_start) list(as.integer(truth)) else c("kmeans", "chain"))
  set.seed(1); t0 <- proc.time()[3]
  fam <- eval(bquote(PLNmixture(.(f), data = oaks, clusters = .(if (tree_start) 3 else 1:8), control = ctrl)))
  data.frame(grid[g, ], k = fam$clusters,
             loglik = sapply(fam$models, `[[`, "loglik"), BIC = sapply(fam$models, `[[`, "BIC"), ICL = sapply(fam$models, `[[`, "ICL"),
             ARI = sapply(fam$models, function(m) aricode::ARI(m$memberships, truth)),
             tab = sapply(fam$models, function(m) paste(apply(table(m$memberships, truth), 1, paste, collapse = "/"), collapse = " | ")),
             time = proc.time()[3] - t0)
}, mc.cores = 4)
saveRDS(do.call(rbind, res), "oaks1.rds")
