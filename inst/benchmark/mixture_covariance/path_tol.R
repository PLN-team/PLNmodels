suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
data(trichoptera); data(barents); data(oaks)
tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
count <- round(exp(as.matrix(iris[, 1:4])))
iri <- suppressWarnings(prepare_data(count, data.frame(Species = iris$Species), offset = "none"))
cases <- list(trichoptera = tri, barents = barents, oaks = oaks, iris = iri)
grid <- expand.grid(case = names(cases), covariance = c("diagonal_shared", "diagonal_proportional", "full_shared"),
                    ftol_out = c(1e-3, 1e-4, 1e-5), seed = 1:2, stringsAsFactors = FALSE)
grid <- grid[!(grid$case == "oaks" & grid$covariance == "full_shared"), ]
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) tryCatch({
  f <- if (grid$case[g] == "iris") Abundance ~ 1 else Abundance ~ 1 + offset(log(Offset))
  set.seed(grid$seed[g]); t0 <- proc.time()[3]
  fam <- eval(bquote(PLNmixture(.(f), data = cases[[grid$case[g]]], clusters = 1:6,
                                control = PLNmixture_param(covariance = grid$covariance[g], trace = 0, config_optim = list(ftol_out = grid$ftol_out[g])))))
  data.frame(grid[g, ], k = fam$clusters, loglik = sapply(fam$models, `[[`, "loglik"), BIC = sapply(fam$models, `[[`, "BIC"), time = proc.time()[3] - t0)
}, error = function(e) { message(paste(grid[g, ], collapse = " "), ": ", conditionMessage(e)); NULL }), mc.cores = 4)
saveRDS(do.call(rbind, res), "path_tol.rds")
