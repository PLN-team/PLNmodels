## scale_refit against the defaults of PR #213 and the former defaults: Rscript summarize_refit.R
suppressMessages(library(dplyr)); options(width = 250, dplyr.summarise.inform = FALSE)
show <- function(file, keys, by = NULL) {
  r <- readRDS(file); r <- r[is.na(r$error), ]
  if ("scale" %in% names(r)) r$variant <- r$scale
  base <- r %>% filter(variant == "default") %>% select(all_of(keys), F1s0 = F1_size, F1b0 = F1_BIC, F1e0 = F1_EBIC, A0 = AUPR)
  d <- inner_join(r, base, by = keys)
  out <- d %>% group_by(across(all_of(c(by, "variant")))) %>%
    summarise(fits = n(), lose = mean(F1_size < F1s0 - 1e-12), win = mean(F1_size > F1s0 + 1e-12),
              F1_size = mean(F1_size), dF1_size = mean(F1_size - F1s0), dF1_BIC = mean(F1_BIC - F1b0), dF1_EBIC = mean(F1_EBIC - F1e0),
              dAUPR = mean(AUPR - A0), excess = mean(BIC_excess), unconv = mean(unconverged),
              maxdeg_BIC = if ("spor_degree_BIC" %in% names(d)) mean(spor_degree_BIC) else NA,
              share_BIC = if ("spor_share_BIC" %in% names(d)) mean(spor_share_BIC, na.rm = TRUE) else if ("cont_share_BIC" %in% names(d)) mean(cont_share_BIC, na.rm = TRUE) else NA,
              F1_StARS = if ("F1_StARS" %in% names(d)) mean(F1_StARS, na.rm = TRUE) else NA,
              time = mean(time))
  cat("\n=====", file, "(differences against `default`)\n"); print(as.data.frame(out), digits = 3, row.names = FALSE)
}
k1 <- c("model", "graph", "n", "p", "variance", "abundance", "contamination", "covariate", "zero_inflation", "seed")
k2 <- c("graph", "q", "shift", "n", "p", "seed")
for (b in c("clean", "contaminated", "covariate", "zi", "stars"))
  show(paste0("sim_", b, "_ref-default-refit.rds"), k1, by = switch(b, contaminated = "contamination", zi = "model", NULL))
for (m in c("PLNnetwork", "ZIPLNnetwork")) {
  show(paste0("sim_oakslike_", m, "_ref-default-refit.rds"), k2)
  show(paste0("sim_oakslike_", m, "_ref-default-refit.rds"), k2, by = c("q", "shift"))
}
