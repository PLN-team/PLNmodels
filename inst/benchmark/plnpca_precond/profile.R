args <- commandArgs(TRUE); lib <- args[1]; ds <- args[2]; q <- as.integer(args[3])
suppressMessages(library(PLNmodels, lib.loc = lib)); RhpcBLASctl::blas_set_num_threads(1)
data(list = ds, package = "PLNmodels", lib.loc = lib); d <- get(ds)
if (ds == "mollusk") d <- suppressMessages(suppressWarnings(prepare_data(d$Abundance, d$Covariate)))
for (pc in c("jacobi", "block")) {
  tm <- system.time(fam <- suppressWarnings(suppressMessages(PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = d, ranks = q,
          control = PLNPCA_param(backend = "builtin", trace = 0, config_optim = list(precond = pc))))))[["elapsed"]]
  m <- getModel(fam, q)$optim_par
  cat(ds, q, "precond", pc, "loglik", round(getModel(fam, q)$loglik, 1), "time", tm, "outer", m$iterations, "cg", m$cg_iterations, "ve_it", m$ve_iterations, "\n")
}
