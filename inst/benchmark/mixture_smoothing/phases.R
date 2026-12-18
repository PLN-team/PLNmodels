## time of each phase of PLNmixture(), and number of component fits
args <- commandArgs(TRUE); kmax <- as.integer(args[2]); dataset <- args[3]
suppressMessages(library(PLNmodels, lib.loc = args[1]))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
ns <- asNamespace("PLNmodels")
PROF <- new.env(); PROF$t <- c(); PROF$n <- c()
prof_add <- function(nm, dt, n = 1) { PROF$t[nm] <- sum(PROF$t[nm], dt, na.rm = TRUE); PROF$n[nm] <- sum(PROF$n[nm], n, na.rm = TRUE) }
gen <- ns$PLNmixturefamily; fitgen <- ns$PLNmixturefit; plngen <- ns$PLNfit
## component fits: count and time, by phase
PROF$phase <- "init"
for (cl in c("PLNfit", "PLNfit_spherical")) {
  g <- ns[[cl]]; f0 <- g$public_methods$optimize
  if (!is.null(f0)) {
    g$set("public", "optimize_orig", f0, overwrite = TRUE)
    g$set("public", "optimize", overwrite = TRUE, function(...) {
      t0 <- proc.time()[[3]]; out <- self$optimize_orig(...); prof_add(paste0("comp_", PROF$phase), proc.time()[[3]] - t0); invisible(out)
    })
  }
}
bc <- gen$private_methods$best_candidate
gen$set("private", "best_candidate", overwrite = TRUE, function(candidates, control) {
  config_fast <- control$config_optim; config_fast$maxit_out <- 2
  old <- PROF$phase; PROF$phase <- paste0(old, "_trial")
  t0 <- proc.time()[[3]]
  trials <- lapply(candidates, function(model) { model$optimize(self$responses, self$covariates, self$offsets, config_fast); model })
  prof_add(paste0(old, "_trial_mix"), proc.time()[[3]] - t0, length(candidates))
  best_one <- trials[[which.max(purrr::map_dbl(trials, "loglik"))]]
  PROF$phase <- paste0(old, "_full"); t0 <- proc.time()[[3]]
  best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
  prof_add(paste0(old, "_full_mix"), proc.time()[[3]] - t0)
  prof_add(paste0(old, "_full_iter"), 0, best_one$optim_par$outer_iterations)
  PROF$phase <- old
  best_one$prune()
})
for (nm in c("split_chain", "smooth_forward", "smooth_backward")) {
  f0 <- gen$private_methods[[nm]]
  gen$set("private", paste0(nm, "_orig"), f0, overwrite = TRUE)
  gen$set("private", nm, overwrite = TRUE, eval(substitute(function(control) {
    old <- PROF$phase; PROF$phase <- NM; t0 <- proc.time()[[3]]; out <- private[[ORIG]](control); prof_add(paste0("phase_", NM), proc.time()[[3]] - t0); PROF$phase <- old; out
  }, list(ORIG = paste0(nm, "_orig"), NM = nm))))
}
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
set.seed(1)
t <- system.time(fit <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = dat, clusters = seq_len(kmax),
                                   control = PLNmixture_param(trace = 0)))[[3]]
cat(dataset, "clusters 1:", kmax, " total", t, "s\n")
o <- data.frame(time = round(PROF$t, 2), n = PROF$n); o <- o[order(rownames(o)), ]; print(o)
