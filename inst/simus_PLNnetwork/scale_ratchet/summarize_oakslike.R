## Summary of sim_oakslike.R: Rscript summarize_oakslike.R
suppressMessages(library(dplyr)); options(width = 250, dplyr.summarise.inform = FALSE)
keys <- c("graph", "q", "shift", "n", "p", "seed")
for (model in c("PLNnetwork", "ZIPLNnetwork")) {
  file <- paste0("sim_oakslike_", model, ".rds"); if (!file.exists(file)) next
  r <- readRDS(file); r <- r[is.na(r$error), ]
  ref <- r %>% filter(variant == "ref") %>% select(all_of(keys), F1s0 = F1_size, F1b0 = F1_BIC, F1e0 = F1_EBIC, A0 = AUPR)
  d <- inner_join(r, ref, by = keys)
  summ <- function(x) x %>% summarise(F1_size = mean(F1_size), dF1_size = mean(F1_size - F1s0), F1_BIC = mean(F1_BIC), dF1_BIC = mean(F1_BIC - F1b0),
      dF1_EBIC = mean(F1_EBIC - F1e0), dAUPR = mean(AUPR - A0), edges_BIC = mean(edges_BIC), spor_share_BIC = mean(spor_share_BIC, na.rm = TRUE),
      spor_deg_BIC = mean(spor_degree_BIC), spor_var_max = median(spor_var_max), excess_q90 = quantile(BIC_excess, 0.9), excess_med = median(BIC_excess), excess_mean = mean(BIC_excess),
      edge_drops = mean(edge_drops), unconv = mean(unconverged), floored = mean(floored), turns = mean(turns), time = mean(time))
  cat("\n=====", model, ": all configurations\n")
  print(as.data.frame(summ(d %>% group_by(variant))), digits = 3, row.names = FALSE)
  cat("\n----- by q x shift\n")
  print(as.data.frame(summ(d %>% group_by(q, shift, variant))), digits = 3, row.names = FALSE)
  cat("\n----- configurations (graph, q, shift, n) where a variant loses more than 0.02 of F1 at BIC / at true size\n")
  print(as.data.frame(d %>% group_by(variant, graph, q, shift, n) %>% summarise(dB = mean(F1_BIC - F1b0), dS = mean(F1_size - F1s0)) %>%
    group_by(variant) %>% summarise(lose_BIC = sum(dB < -0.02), win_BIC = sum(dB > 0.02), lose_size = sum(dS < -0.02), win_size = sum(dS > 0.02), worst_BIC = min(dB))), digits = 3, row.names = FALSE)
}
