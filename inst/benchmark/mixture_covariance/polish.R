suppressMessages(library(PLNmodels, lib.loc = commandArgs(TRUE)[1]))
RhpcBLASctl::blas_set_num_threads(1)
## polish tolerance and iteration cap read from options (study only)
sm <- PLNmodels:::PLNmixturefamily$public_methods$smooth
txt <- paste(deparse(sm), collapse = "\n")
txt <- sub("min(config$ftol_out, 1e-06)", "min(config$ftol_out, getOption(\"polish_tol\", 1e-6))", txt, fixed = TRUE)
txt <- sub("max(config$maxit_out, 200)", "getOption(\"polish_maxit\", 200)", txt, fixed = TRUE)
stopifnot(grepl("polish_tol", txt), grepl("polish_maxit", txt))
PLNmodels:::PLNmixturefamily$set("public", "smooth", eval(parse(text = txt)), overwrite = TRUE)
data(trichoptera); data(barents); data(oaks)
tri <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
count <- round(exp(as.matrix(iris[, 1:4])))
iri <- suppressWarnings(prepare_data(count, data.frame(Species = iris$Species), offset = "none"))
cases <- list(trichoptera = tri, barents = barents, oaks = oaks, iris = iri)
polish <- list(none = c(tol = 1, maxit = 0), tol5 = c(tol = 1e-5, maxit = 200), tol6 = c(tol = 1e-6, maxit = 200))
grid <- expand.grid(case = names(cases), covariance = c("spherical", "diagonal", "diagonal_shared", "diagonal_proportional", "full_shared"),
                    polish = names(polish), stringsAsFactors = FALSE)
grid <- grid[!(grid$case == "oaks" & grid$covariance == "full_shared"), ]
res <- parallel::mclapply(seq_len(nrow(grid)), function(g) tryCatch({
  options(polish_tol = polish[[grid$polish[g]]][["tol"]], polish_maxit = polish[[grid$polish[g]]][["maxit"]])
  f <- if (grid$case[g] == "iris") Abundance ~ 1 else Abundance ~ 1 + offset(log(Offset))
  set.seed(1); t0 <- proc.time()[3]
  fam <- eval(bquote(PLNmixture(.(f), data = cases[[grid$case[g]]], clusters = 1:6, control = PLNmixture_param(covariance = grid$covariance[g], trace = 0))))
  data.frame(grid[g, ], k = fam$clusters, loglik = sapply(fam$models, `[[`, "loglik"), BIC = sapply(fam$models, `[[`, "BIC"),
             it = sapply(fam$models, function(m) m$optim_par$outer_iterations), time = proc.time()[3] - t0)
}, error = function(e) { message(paste(grid[g, ], collapse = " "), ": ", conditionMessage(e)); NULL }), mc.cores = 4)
saveRDS(do.call(rbind, res), "polish.rds")
