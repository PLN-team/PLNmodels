## Oaks (~ 0 + tree): scale of the penalty fixed at the inception (see inception_proto.R),
## against the defaults and #208 alone, for both models. Run from this directory.
## Results in inception_oaks.rds.
suppressMessages(devtools::load_all(Sys.getenv("PLNMODELS_PATH", "../../.."), quiet = TRUE))
RhpcBLASctl::blas_set_num_threads(1)
source("inception_proto.R")
data(oaks)
fml <- Abundance ~ 0 + tree + offset(log(Offset))
known <- c("b_OTU_235","b_OTU_59","b_OTU_329","b_OTU_1431","f_OTU_1090")
excess <- function(bic) { v <- bic[is.finite(bic)]; sum(abs(diff(v))) - (2 * max(v) - v[1] - v[length(v)]) }
out <- list()
for (model in c("PLNnetwork", "ZIPLNnetwork")) for (v in names(proto_variants)) {
  pv <- proto_variants[[v]]; proto_reset(pv$mode)
  co <- list(scale_ratchet = pv$ratchet, scale_refit = pv$refit)
  tt <- system.time(fam <- suppressMessages(suppressWarnings(
    if (model == "PLNnetwork") PLNnetwork(fml, data = oaks, control = PLNnetwork_param(min_ratio = 0.1, trace = 0, config_optim = co))
    else ZIPLNnetwork(fml, zi = "single", data = oaks, control = ZIPLNnetwork_param(min_ratio = 0.1, trace = 0, config_optim = co)))))[3]
  ms <- fam$models; b <- which.max(fam$criteria$BIC)
  D <- sapply(ms, function(m) { A <- as.matrix(m$model_par$Omega) != 0; diag(A) <- FALSE; colSums(A) })
  V <- sapply(ms, function(m) diag(as.matrix(m$model_par$Sigma)))
  hub <- names(which.max(D[, b]))
  out[[paste(model, v)]] <- data.frame(model = model, variant = v, excess = round(excess(fam$criteria$BIC)),
    unconv = sum(sapply(ms, function(m) isFALSE(m$optim_par$converged))),
    refits = sum(sapply(ms, function(m) if (is.null(m$optim_par$refits)) 0 else m$optim_par$refits)),
    edges_BIC = fam$criteria$nb_param[b] - 0, deg_max_BIC = max(D[, b]), hub_BIC = hub, var_hub_BIC = round(V[hub, b], 1),
    known_degmax_path = max(D[intersect(known, rownames(D)), ]), known_varmax_path = round(max(V[intersect(known, rownames(V)), ]), 1),
    BIC = round(max(fam$criteria$BIC)), time = round(tt, 1))
  print(out[[paste(model, v)]])
}
saveRDS(do.call(rbind, out), "inception_oaks.rds")
