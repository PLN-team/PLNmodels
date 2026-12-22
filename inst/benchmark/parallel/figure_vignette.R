## Figure of the optimization article (vignettes/articles/optimization.qmd, section
## "Parallel computing"): elapsed time of the functions that dispatch independent fits
## with parallel::mclapply, against the number of workers (mc.cores), for several
## numbers of BLAS threads, with BLAS threads x workers <= 20 (the logical cores).
## Data: results.csv (run.sh). Run from the package root.
library(ggplot2)
x <- read.csv("inst/benchmark/parallel/results.csv")
x <- subset(x, task %in% c("PLNPCA", "PLNmixture", "jackknife", "stability") & !is.na(times) & times != "NA")
x$time <- vapply(strsplit(x$times, ";"), function(t) median(as.numeric(t)), numeric(1))
x$task <- factor(x$task, c("PLNPCA", "PLNmixture", "stability", "jackknife"),
                 c("PLNPCA(), ranks 1 to 20", "PLNmixture(), 1 to 8 clusters",
                   "stability_selection(), 20 subsamples", 'standard_error(type = "jackknife")'))
x$blas <- factor(x$blas, c(1, 2, 5, 20))

## ordinal blue ramp (validated: monotone lightness, visible steps), darkest = 1 thread
pal <- c(`1` = "#0e3d7e", `2` = "#1757ac", `5` = "#2370cd", `20` = "#6aabf1")
p <- ggplot(x, aes(cores, time, colour = blas, shape = blas, group = blas)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.4) +
  facet_wrap(~ task, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = pal, name = "BLAS threads:") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "BLAS threads:") +
  scale_x_log10(breaks = c(1, 2, 4, 10, 14, 20), minor_breaks = NULL) +
  scale_y_log10(breaks = c(3, 4, 5, 8, 10, 15, 20, 30, 50, 70, 100, 150, 200)) +
  labs(x = "workers (mc.cores, log scale)", y = "elapsed time (s, log scale)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), strip.text = element_text(size = 9))
ggsave("vignettes/articles/figures/parallel_blas.png", p, width = 8, height = 5.6, dpi = 150, bg = "white")
