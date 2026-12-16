## Oaks (~ 0 + tree): latent variances of the species in the inception (diagonal and full,
## PLN and ZIPLN) against their variance and degree along the paths with the defaults.
## Run from this directory. Results in inception_oaks_diag.rds.
suppressMessages(devtools::load_all(Sys.getenv("PLNMODELS_PATH", "../../.."), quiet = TRUE))
RhpcBLASctl::blas_set_num_threads(1)
data(oaks)
fml <- Abundance ~ 0 + tree + offset(log(Offset))
q <- function(x) quiet <- suppressMessages(suppressWarnings(x))
summ <- function(fam) {
  ms <- fam$models
  V  <- sapply(ms, function(m) diag(as.matrix(m$model_par$Sigma)))
  D  <- sapply(ms, function(m) { A <- as.matrix(m$model_par$Omega) != 0; diag(A) <- FALSE; colSums(A) })
  b  <- which.max(fam$criteria$BIC)
  data.frame(var_max = apply(V, 1, max), var_BIC = V[, b], deg_max = apply(D, 1, max), deg_BIC = D[, b])
}
t1 <- system.time(pn <- q(PLNnetwork(fml, data = oaks, control = PLNnetwork_param(min_ratio = 0.1, trace = 0))))[3]
t2 <- system.time(zn <- q(ZIPLNnetwork(fml, zi = "single", data = oaks, control = ZIPLNnetwork_param(min_ratio = 0.1, trace = 0))))[3]
cat("times:", t1, t2, "\n")
pd <- q(PLN(fml, data = oaks, control = PLN_param(covariance = "diagonal", trace = 0)))
pf <- q(PLN(fml, data = oaks, control = PLN_param(trace = 0)))
zd <- q(ZIPLN(fml, zi = "single", data = oaks, control = ZIPLN_param(covariance = "diagonal", trace = 0)))
zf <- q(ZIPLN(fml, zi = "single", data = oaks, control = ZIPLN_param(trace = 0)))
res <- list(pn = summ(pn), zn = summ(zn),
            inc = data.frame(pln_diag = diag(as.matrix(pd$model_par$Sigma)), pln_full = diag(as.matrix(pf$model_par$Sigma)),
                             zi_diag = diag(as.matrix(zd$model_par$Sigma)), zi_full = diag(as.matrix(zf$model_par$Sigma))),
            pn_scale1 = pn$models[[1]]$optim_par$scale, zn_scale1 = zn$models[[1]]$optim_par$scale,
            zero_frac = colMeans(oaks$Abundance == 0))
saveRDS(res, "inception_oaks_diag.rds")
