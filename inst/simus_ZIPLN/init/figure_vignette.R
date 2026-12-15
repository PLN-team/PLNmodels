## Figure of the optimization article (vignettes/articles/optimization.qmd, #205):
## error on the zero-inflation probabilities pi from the starting point of ZIPLN(),
## from the simulations of benchmark.R (benchmark_sim.rds, 12 configurations x 10 replicates).
## "best" keeps, per replicate, the fit with the best bound among "current" (init = "lm")
## and "positive", as ZIPLN(init = "best") does. Run from the package root.
library(ggplot2)
x <- readRDS("inst/simus_ZIPLN/init/benchmark_sim.rds")
two  <- subset(x, init %in% c("current", "positive"))
best <- do.call(rbind, lapply(split(two, interaction(two$rho, two$zi, two$abundance, two$rep, drop = TRUE)),
                              function(d) transform(d[which.max(d$loglik), ], init = "best")))
y <- rbind(subset(x, init %in% c("current", "truth")), best)
y$start <- factor(y$init, c("current", "best", "truth"),
                  c('init = "lm" (former default)', 'init = "best" (default)', "true parameters"))
y$abundance <- factor(y$abundance, c("low", "high"), c("low abundance", "high abundance"))
y$zi <- factor(y$zi, c("low", "high"), c("zero inflation 5-20%", "zero inflation 30-60%"))

p <- ggplot(y, aes(abundance, err_pi, fill = start)) +
  geom_boxplot(width = 0.7, outlier.size = 0.8, colour = "#191919", linewidth = 0.3,
               position = position_dodge(0.8)) +
  facet_wrap(~ zi) +
  scale_fill_manual(values = c("#257de0", "#f47230", "#c8c8c8"), name = "Starting point:") +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = NULL, y = expression("RMSE of " * pi)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())
ggsave("vignettes/articles/figures/zipln_init_pi.png", p, width = 7, height = 3.6, dpi = 150, bg = "white")
