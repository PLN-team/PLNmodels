## Cost and gain of the smoothing of PLNmixture: init + optimize, then each smoothing pass
args <- commandArgs(TRUE); lib <- args[1]; dataset <- args[2]; seed <- as.integer(args[3]); npass <- as.integer(args[4])
suppressMessages(library(PLNmodels, lib.loc = lib))
RhpcBLASctl::blas_set_num_threads(1); options(mc.cores = 1)
ns <- asNamespace("PLNmodels")
data(list = dataset, package = "PLNmodels"); dat <- get(dataset)
if (dataset == "trichoptera") dat <- prepare_data(dat$Abundance, dat$Covariate)
clusters <- 1:6
ctrl <- PLNmixture_param(trace = 0)
args_ <- ns$extract_model(call("PLNmixture", formula = Abundance ~ 0 + offset(log(Offset)), data = quote(dat)), environment())
set.seed(seed)
t0 <- proc.time()[[3]]
fam <- ns$PLNmixturefamily$new(clusters, args_$Y, args_$X, args_$O, args_$formula, ctrl)
fam$optimize(ctrl$config_optim)
t_fit <- proc.time()[[3]] - t0
ll0 <- sapply(fam$models, function(m) m$loglik)
out <- data.frame(k = clusters, fit = ll0)
times <- c(fit = t_fit)
for (pass in seq_len(npass)) {
  ll_before <- sapply(fam$models, function(m) m$loglik)
  t0 <- proc.time()[[3]]; fam$smooth(ctrl); times[paste0("pass", pass)] <- proc.time()[[3]] - t0
  out[[paste0("pass", pass)]] <- sapply(fam$models, function(m) m$loglik)
}
cat("DATASET", dataset, "n =", nrow(args_$Y), "p =", ncol(args_$Y), "\n")
cat("TIMES", paste(names(times), round(times, 1), sep = "=", collapse = " "), "\n")
print(round(out, 1))
saveRDS(list(loglik = out, times = times), sprintf("res_%s_%s_%d.rds", basename(lib), dataset, seed))
