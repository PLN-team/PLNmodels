## Figure of the optimization article (vignettes/articles/optimization.qmd, section
## "Parallel computing"): elapsed time of the functions that dispatch independent fits
## with parallel::mclapply, against the number of workers (mc.cores), for several
## numbers of BLAS threads. Data: results.csv (run.sh). Run from the package root.
library(ggplot2)
x <- read.csv("inst/benchmark/parallel/results.csv")
x <- subset(x, task %in% c("PLNPCA", "jackknife", "stability") & !grepl("stopped", times))
## PLNPCA: median of the repetitions; jackknife and stability: first one only (the next
## ones reuse results stored in the object)
x$time <- mapply(function(task, s) {
  t <- as.numeric(strsplit(s, ";")[[1]])
  if (task == "PLNPCA") median(t) else t[1]
}, x$task, x$times)
x$task <- factor(x$task, c("PLNPCA", "stability", "jackknife"),
                 c("PLNPCA(), ranks 1 to 14", "stability_selection(), 14 subsamples",
                   'standard_error(type = "jackknife")'))
x$blas <- factor(x$blas, c(1, 4, 5, 20))
x$cores <- factor(x$cores, c(1, 4, 14))

stopped <- data.frame(task = factor('standard_error(type = "jackknife")', levels(x$task)),
                      cores = factor(4, levels(x$cores)), time = 70,
                      label = "20 BLAS x 4 workers:\nstopped after 1 hour")

## ordinal blue ramp (validated: monotone lightness, visible steps), darkest = 1 thread
pal <- c(`1` = "#0e3d7e", `4` = "#1757ac", `5` = "#2370cd", `20` = "#6aabf1")
p <- ggplot(x, aes(cores, time, colour = blas, shape = blas, group = blas)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2.4) +
  geom_text(data = stopped, aes(cores, time, label = label), inherit.aes = FALSE,
            size = 2.8, colour = "#6b6b6b", lineheight = 0.9) +
  facet_wrap(~ task, scales = "free_y") +
  scale_colour_manual(values = pal, name = "BLAS threads:") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "BLAS threads:") +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "workers (mc.cores)", y = "elapsed time (s)") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), strip.text = element_text(size = 9))
ggsave("vignettes/articles/figures/parallel_blas.png", p, width = 8, height = 3.4, dpi = 150, bg = "white")
