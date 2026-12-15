args <- commandArgs(TRUE); lib <- args[1]; ds <- args[2]; out <- args[3]
suppressMessages(library(PLNmodels, lib.loc = lib)); RhpcBLASctl::blas_set_num_threads(1)
data(list = ds, package = "PLNmodels", lib.loc = lib)
d <- get(ds)
form <- switch(ds,
  trichoptera = Abundance ~ 1,
  oaks        = Abundance ~ 1 + offset(log(Offset)),
  barents     = Abundance ~ Depth + Temperature + offset(log(Offset)),
  mollusk     = Abundance ~ 1 + offset(log(Offset)),
  microcosm   = Abundance ~ 1 + offset(log(Offset)),
  scRNA       = counts ~ 1 + offset(log(total_counts)))
if (ds == "trichoptera") d <- prepare_data(d$Abundance, d$Covariate)
if (ds == "mollusk") d <- prepare_data(d$Abundance, d$Covariate)
ranks <- if (ds %in% c("microcosm", "scRNA")) 1:4 else 1:5
cfgs <- list(nlopt = list(backend = "nlopt", co = list()),
             jacobi = list(backend = "builtin", co = list(precond = "jacobi")),
             block  = list(backend = "builtin", co = list(precond = "block")))
res <- list()
for (nm in names(cfgs)) {
  cf <- cfgs[[nm]]
  tm <- system.time(fam <- suppressWarnings(PLNPCA(form, data = d, ranks = ranks,
          control = PLNPCA_param(backend = cf$backend, trace = 0, config_optim = cf$co))))[["elapsed"]]
  for (q in ranks) {
    m <- getModel(fam, q); mon <- m$optim_par
    res[[length(res) + 1]] <- data.frame(ds = ds, cfg = nm, q = q, loglik = m$loglik,
      it = if (is.null(mon$iterations)) NA else mon$iterations,
      cg = if (is.null(mon$cg_iterations)) NA else mon$cg_iterations,
      exits = if (is.null(mon$cg_exits)) "" else paste(mon$cg_exits, collapse = "/"),
      status = if (is.null(mon$status)) NA else mon$status, time_total = tm)
  }
  cat(ds, nm, tm, "\n")
}
res <- do.call(rbind, res); saveRDS(res, out); print(res)
