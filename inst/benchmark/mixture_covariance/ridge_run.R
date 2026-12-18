suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
source("ridge_proto.R")
data(trichoptera); data(barents); data(oaks); data(mollusk)
tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
mol <- suppressWarnings(prepare_data(mollusk$Abundance, mollusk$Covariate))
cases <- list(trichoptera = tri, barents = barents, mollusk = mol, oaks = oaks)
variants <- list(none = list(kappa = 0, random = FALSE), k0.01 = list(kappa = .01, random = FALSE),
                 k0.1 = list(kappa = .1, random = FALSE), k1 = list(kappa = 1, random = FALSE),
                 random = list(kappa = 1, random = TRUE))
res <- parallel::mclapply(names(cases), function(cs) {
  d <- cases[[cs]]
  set.seed(1)
  fam <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = d, clusters = 1:6, control = PLNmixture_param(trace = 0))
  k <- fam$clusters[which.max(fam$criteria$BIC)]; m <- getModel(fam, k)
  Y <- fam$responses; O <- fam$offsets; absent <- t(sapply(seq_len(k), function(k_) colSums(Y[m$memberships == k_, , drop = FALSE]) == 0)); if (k == 1) absent <- matrix(absent, 1)
  do.call(rbind, lapply(names(variants), function(v) {
    r <- ridge_vem(m, Y, O, kappa = variants[[v]]$kappa, random = variants[[v]]$random)
    inc <- diff(r$objective)
    data.frame(case = cs, k = k, variant = v, it = r$iterations, min_inc = signif(min(inc), 2), last_inc = signif(tail(inc, 1), 2),
               bound_gain = round(r$bound - m$loglik, 1), min_mu_absent = if (any(absent)) round(min(r$mu[absent]), 1) else NA,
               max_mu_absent = if (any(absent)) round(max(r$mu[absent]), 1) else NA, min_mu_present = round(min(r$mu[!absent]), 1),
               ARI_start = round(aricode::ARI(r$memberships, m$memberships), 2),
               kappa_med = if (variants[[v]]$random) signif(median(r$kappa), 2) else NA,
               kappa_absent = if (variants[[v]]$random && any(absent)) signif(median(r$kappa[colSums(absent) > 0]), 2) else NA,
               time = round(r$time, 1))
  }))
}, mc.cores = 4)
out <- do.call(rbind, res); saveRDS(out, "ridge_run.rds"); print(out, row.names = FALSE)
