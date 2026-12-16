## Targeted ratchet (ratchet_threshold): Rscript summarize_targeted.R
suppressMessages(library(dplyr)); options(width = 250, dplyr.summarise.inform = FALSE)
show <- function(file, keys, by = NULL, filter_model = NULL) {
  r <- readRDS(file); r <- r[is.na(r$error), ]
  if ("scale" %in% names(r)) r$variant <- r$scale
  if (!is.null(filter_model)) r <- r[r$model == filter_model, ]
  ref <- r %>% filter(variant == "ref") %>% select(all_of(keys), F1s0 = F1_size, F1b0 = F1_BIC, F1e0 = F1_EBIC, A0 = AUPR)
  d <- inner_join(r, ref, by = keys)
  out <- d %>% group_by(across(all_of(c(by, "variant")))) %>%
    summarise(fits = n(), lose_size = mean(F1_size < F1s0 - 1e-12), win_size = mean(F1_size > F1s0 + 1e-12),
              F1_size = mean(F1_size), dF1_size = mean(F1_size - F1s0), dF1_BIC = mean(F1_BIC - F1b0), dF1_EBIC = mean(F1_EBIC - F1e0),
              dAUPR = mean(AUPR - A0),
              excess = mean(BIC_excess), unconv = mean(unconverged), turns = mean(turns), time = mean(time),
              spor_deg_BIC = if ("spor_degree_BIC" %in% names(d)) mean(spor_degree_BIC) else NA)
  cat("\n=====", file, if (!is.null(filter_model)) filter_model, "\n"); print(as.data.frame(out), digits = 3, row.names = FALSE)
}
k1 <- c("model", "graph", "n", "p", "variance", "abundance", "contamination", "covariate", "zero_inflation", "seed")
k2 <- c("graph", "q", "shift", "n", "p", "seed")
show("sim_zi_ref-long-ratchet-ratchet_t5-ratchet_t10.rds", k1, filter_model = "ZIPLNnetwork")
show("sim_zi_ref-long-ratchet-ratchet_t5-ratchet_t10.rds", k1, filter_model = "PLNnetwork")
show("sim_contaminated_ref-ratchet_thr30-ratchet_thr30_t5-ratchet_thr30_t10.rds", k1, by = "contamination")
show("sim_oakslike_ZIPLNnetwork_ref-long-ratchet-ratchet_t5-ratchet_t10.rds", k2)
show("sim_oakslike_ZIPLNnetwork_ref-long-ratchet-ratchet_t5-ratchet_t10.rds", k2, by = c("q", "shift"))
show("sim_oakslike_PLNnetwork_ref-ratchet_thr30-ratchet_thr30_t5-ratchet_thr30_t10.rds", k2)
show("sim_oakslike_PLNnetwork_ref-ratchet_thr30-ratchet_thr30_t5-ratchet_thr30_t10.rds", k2, by = c("q", "shift"))
