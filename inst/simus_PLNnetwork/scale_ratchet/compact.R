## Compact paired comparison of the variants with ref, per block: Rscript compact.R
suppressMessages(library(dplyr)); options(width = 250, dplyr.summarise.inform = FALSE)
keys <- c("model", "graph", "n", "p", "variance", "abundance", "contamination", "covariate", "zero_inflation", "seed")
for (b in c("clean", "contaminated", "covariate", "zi", "stars")) {
  r <- readRDS(paste0("sim_", b, ".rds"))
  ref <- r %>% filter(scale == "ref") %>% select(all_of(keys), F1s0 = F1_size, F1b0 = F1_BIC, F1e0 = F1_EBIC)
  d <- inner_join(r, ref, by = keys)
  cat("\n=====", b, "\n")
  out <- d %>% group_by(scale) %>% summarise(F1_size = mean(F1_size), dF1_size = mean(F1_size - F1s0),
      F1_BIC = mean(F1_BIC), dF1_BIC = mean(F1_BIC - F1b0), dF1_EBIC = mean(F1_EBIC - F1e0), AUPR = mean(AUPR),
      edges_BIC = mean(edges_BIC), maxdeg_BIC = mean(max_degree_BIC),
      cont_BIC = if (b == "contaminated") mean(cont_share_BIC, na.rm = TRUE) else NA,
      cont_size = if (b == "contaminated") mean(cont_share_size, na.rm = TRUE) else NA,
      BIC_excess = median(BIC_excess), BIC_turns = mean(BIC_turns), unconv = mean(unconverged),
      floored = mean(floored), turns = mean(turns), time = mean(time))
  if ("F1_StARS" %in% names(r)) out$F1_StARS <- (r %>% group_by(scale) %>% summarise(x = mean(F1_StARS, na.rm = TRUE)))$x
  print(as.data.frame(out), digits = 3, row.names = FALSE)
  worse <- d %>% group_by(scale, model, graph, n, p, variance, abundance, contamination) %>%
    summarise(diff = mean(F1_size - F1s0), diffB = mean(F1_BIC - F1b0)) %>% group_by(scale) %>%
    summarise(n_cfg = n(), lose_size = sum(diff < -0.02), lose_BIC = sum(diffB < -0.02), win_BIC = sum(diffB > 0.02), worst_BIC = min(diffB))
  print(as.data.frame(worse), digits = 3, row.names = FALSE)
}
r <- readRDS("sim_contaminated.rds")
cat("\n===== contaminated by type and n: F1_size / F1_BIC / cont_share_BIC\n")
print(as.data.frame(r %>% group_by(contamination, n, scale) %>% summarise(F1_size = mean(F1_size), F1_BIC = mean(F1_BIC), cont_BIC = mean(cont_share_BIC, na.rm = TRUE), maxdeg = mean(max_degree_BIC)) %>%
  tidyr::pivot_wider(names_from = scale, values_from = c(F1_size, F1_BIC, cont_BIC))), digits = 3)
