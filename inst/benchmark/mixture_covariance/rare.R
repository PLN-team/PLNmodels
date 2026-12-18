suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
data(trichoptera); data(barents); data(oaks); data(mollusk)
tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
mol <- suppressWarnings(prepare_data(mollusk$Abundance, mollusk$Covariate))
cases <- list(trichoptera = tri, barents = barents, oaks = oaks, mollusk = mol)
## rare species: present in fewer than max(3, 5% of the samples)
rare_species <- function(Y) colSums(Y > 0) < max(3, 0.05 * nrow(Y))
grid <- expand.grid(case = names(cases), species = c("all", "filtered"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) {
  d <- cases[[grid$case[g]]]
  if (grid$species[g] == "filtered") { keep <- !rare_species(d$Abundance); d$Abundance <- d$Abundance[, keep]; if (is.matrix(d$Offset)) d$Offset <- d$Offset[, keep] }
  set.seed(1); t0 <- proc.time()[3]
  fam <- PLNmixture(Abundance ~ 1 + offset(log(Offset)), data = d, clusters = 1:8, control = PLNmixture_param(trace = 0))
  list(fam = fam, time = proc.time()[3] - t0, species = colnames(d$Abundance))
}, mc.cores = 4)
names(res) <- paste(grid$case, grid$species)
for (cs in names(cases)) {
  a <- res[[paste(cs, "all")]]; b <- res[[paste(cs, "filtered")]]
  kA <- a$fam$clusters[which.max(a$fam$criteria$BIC)]; kB <- b$fam$clusters[which.max(b$fam$criteria$BIC)]
  mA <- getModel(a$fam, kA); mB <- getModel(b$fam, kB)
  Y <- cases[[cs]]$Abundance
  cat(sprintf("\n== %s: %d species, %d rare | k by BIC: all %d, filtered %d | ARI(all, filtered) at the BIC choices %.2f, at k = %d: %.2f | time %.0f -> %.0f s | polish it. %s -> %s\n",
      cs, ncol(Y), sum(rare_species(Y)), kA, kB, aricode::ARI(mA$memberships, mB$memberships), kA,
      aricode::ARI(mA$memberships, getModel(b$fam, kA)$memberships), a$time, b$time,
      paste(sapply(a$fam$models, function(m) m$optim_par$outer_iterations), collapse = "/"),
      paste(sapply(b$fam$models, function(m) m$optim_par$outer_iterations), collapse = "/")))
  ## separation of the groups along each species, in units of its latent variance
  mu <- as.matrix(mA$group_means); pi_ <- mA$mixtureParam
  D <- diag(as.matrix(mA$model_par$Sigma[[1]])) / (as.matrix(mA$model_par$Sigma[[1]])[1, 1] / as.matrix(mA$model_par$Sigma[[1]])[1, 1])
  lambda <- sapply(mA$model_par$Sigma, function(S) as.matrix(S)[1, 1] / as.matrix(mA$model_par$Sigma[[1]])[1, 1])
  D <- D * sum(pi_ * lambda)
  sep <- rowSums(sweep((mu - drop(mu %*% pi_))^2, 2, pi_, "*")) / D
  cl <- mA$memberships
  absent <- rowSums(sapply(seq_len(kA), function(k) colSums(Y[cl == k, , drop = FALSE]) == 0))
  o <- order(-sep)[1:8]
  print(data.frame(species = colnames(Y)[o], separation = signif(sep[o], 3), latent_var = signif(D[o], 2),
                   prevalence = colSums(Y > 0)[o], total = colSums(Y)[o], clusters_absent = absent[o], rare = rare_species(Y)[o]), row.names = FALSE)
  cat("share of the separation due to rare species:", round(sum(sep[rare_species(Y)]) / sum(sep), 2),
      "| due to species absent from a cluster:", round(sum(sep[absent > 0]) / sum(sep), 2), "\n")
}
