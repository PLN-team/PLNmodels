## Summary of sim_oakslike_inception.R: means by variant, paired differences with the
## defaults, BIC excess and degree of the sporadic species at the BIC by (q, shift).
suppressMessages(library(dplyr))
for (model in c("PLNnetwork", "ZIPLNnetwork")) {
  f <- paste0("sim_oakslike_inception_", model, ".rds"); if (!file.exists(f)) next
  r <- readRDS(f) %>% filter(is.na(error))
  cat("\n=====", model, ":", n_distinct(paste(r$graph, r$q, r$shift, r$n, r$seed)), "data sets =====\n")
  print(r %>% group_by(variant) %>% summarise(excess = mean(BIC_excess), drops = mean(edge_drops), unconv = mean(unconverged),
        spor_deg_BIC = mean(spor_degree_BIC), spor_share = mean(spor_share_BIC, na.rm = TRUE), spor_var_max = median(spor_var_max),
        F1_size = mean(F1_size), F1_BIC = mean(F1_BIC), F1_EBIC = mean(F1_EBIC), AUPR = mean(AUPR), time = mean(time)) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))) %>% as.data.frame())
  ref <- r %>% filter(variant == "default") %>% select(graph, q, shift, n, seed, F1_size0 = F1_size, F1_BIC0 = F1_BIC, AUPR0 = AUPR)
  cat("paired vs default (mean diff; losses/wins on F1_size):\n")
  print(r %>% inner_join(ref, by = c("graph","q","shift","n","seed")) %>% group_by(variant) %>%
        summarise(dF1_size = mean(F1_size - F1_size0), dF1_BIC = mean(F1_BIC - F1_BIC0), dAUPR = mean(AUPR - AUPR0),
                  lose = sum(F1_size < F1_size0 - 1e-9), win = sum(F1_size > F1_size0 + 1e-9)) %>%
        mutate(across(where(is.double), ~ round(.x, 4))) %>% as.data.frame())
  cat("BIC excess by (q, shift):\n")
  print(r %>% group_by(q, shift, variant) %>% summarise(e = round(mean(BIC_excess)), .groups = "drop") %>%
        tidyr::pivot_wider(names_from = variant, values_from = e) %>% as.data.frame())
  cat("max degree of a sporadic species at BIC, by (q, shift):\n")
  print(r %>% group_by(q, shift, variant) %>% summarise(d = round(mean(spor_degree_BIC), 1), .groups = "drop") %>%
        tidyr::pivot_wider(names_from = variant, values_from = d) %>% as.data.frame())
}
