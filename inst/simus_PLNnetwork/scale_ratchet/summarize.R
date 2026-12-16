## Paired comparison of the variants with the package (ref),
## from the results of sim_scale_ratchet.R: Rscript summarize.R [block ...]
suppressMessages(library(dplyr))
blocks <- commandArgs(TRUE)
if (!length(blocks)) blocks <- c("clean", "contaminated", "covariate", "zi", "stars")
options(width = 230, dplyr.summarise.inform = FALSE)
keys <- c("model", "graph", "n", "p", "variance", "abundance", "contamination", "covariate", "zero_inflation", "seed")

## one row per (configuration, seed): variant against ref
paired <- function(res, metrics, variant) {
  a <- res[res$scale == "ref", c(keys, metrics)]
  b <- res[res$scale == variant, c(keys, metrics)]
  inner_join(a, b, by = keys, suffix = c(".ref", ".new"))
}
stat <- function(d, m) {
  a <- d[[paste0(m, ".ref")]]; b <- d[[paste0(m, ".new")]]; ok <- is.finite(a) & is.finite(b)
  a <- a[ok]; b <- b[ok]
  data.frame(metric = m, ref = mean(a), variant = mean(b), diff = mean(b - a),
             wins = sum(b > a + 1e-12), losses = sum(a > b + 1e-12), ties = sum(abs(a - b) <= 1e-12),
             p_value = if (all(b == a)) 1 else suppressWarnings(wilcox.test(b, a, paired = TRUE)$p.value))
}
fmt <- function(x) x %>% mutate(across(c(ref, variant, diff), ~ round(.x, 3)), p_value = signif(p_value, 2))

for (block in blocks) {
  file <- paste0("sim_", block, ".rds")
  if (!file.exists(file)) next
  res <- readRDS(file)
  cat("\n\n================ block:", block, "-", nrow(res) / 5, "fits per variant;", sum(!is.na(res$error)), "errors\n")
  res <- res[is.na(res$error), ]
  metrics <- c("maxF1", "AUPR", "F1_size", "F1_BIC", "F1_EBIC", "edges_BIC", "max_degree_BIC", "BIC_excess", "BIC_turns", "unconverged", "time", "turns")
  if (block == "contaminated") metrics <- c(metrics, "cont_share_size", "cont_share_BIC")
  if (block == "stars") metrics <- c(metrics, "F1_StARS")
  factors <- switch(block,
    clean = list("graph", c("n", "p"), c("variance", "abundance")),
    contaminated = list(c("contamination", "n")),
    covariate = list(c("variance", "n")),
    zi = list(c("model", "n")),
    stars = list(c("graph", "variance")))

  for (variant in c("long", "long_thr30", "ratchet", "ratchet_thr30")) {
    d <- paired(res, metrics, variant)
    cat("\n-----", variant, "against ref (wins = replicates where", variant, "is higher)\n")
    print(fmt(do.call(rbind, lapply(metrics, function(m) stat(d, m)))), row.names = FALSE)
    for (f in factors) {
      out <- d %>% group_by(across(all_of(f))) %>% group_modify(~ stat(.x, "F1_size")) %>% ungroup()
      cat("\n  F1_size by", paste(f, collapse = " x "), "\n"); print(as.data.frame(fmt(out)), row.names = FALSE)
    }
    worse <- d %>% group_by(model, graph, n, p, variance, abundance, contamination) %>%
      summarise(ref = mean(F1_size.ref), variant = mean(F1_size.new), diff = mean(F1_size.new - F1_size.ref)) %>%
      ungroup() %>% filter(diff < -0.02) %>% arrange(diff)
    cat("\n  configurations where", variant, "is worse on F1_size (mean difference < -0.02):", nrow(worse), "\n")
    if (nrow(worse)) print(as.data.frame(worse %>% mutate(across(c(ref, variant, diff), ~ round(.x, 3)))), row.names = FALSE)
  }
  cat("\n-- by variant: share of paths reaching the true size, floored species, edges at BIC / EBIC (true:",
      round(mean(res$edges_true)), ")\n")
  print(res %>% group_by(scale) %>% summarise(reached = mean(reached), floored = mean(floored), degenerate = mean(degenerate),
                                             edges_BIC = mean(edges_BIC), edges_EBIC = mean(edges_EBIC),
                                             BIC_excess = mean(BIC_excess), BIC_turns = mean(BIC_turns), unconverged = mean(unconverged),
                                             turns = mean(turns), time = mean(time)) %>% as.data.frame(), digits = 3)
}
