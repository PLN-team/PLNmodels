#' An R6 Class to represent a collection of PLNmixturefit
#'
#' @description The function [PLNmixture()] produces an instance of this class.
#'
#' This class comes with a set of methods, some of them being useful for the user:
#' See the documentation for [getBestModel()], [getModel()] and [`plot()`][plot.PLNmixturefamily()].
#'
#' @param responses the matrix of responses common to every models
#' @param covariates the matrix of covariates common to every models
#' @param offsets the matrix of offsets common to every models
#' @param control a list for controlling the optimization. See details.
#' @param clusters the dimensions of the successively fitted models
#' @param formula model formula used for fitting, extracted from the formula in the upper-level call
#' @param control a list for controlling the optimization. See details.
#' @include PLNfamily-class.R
#' @importFrom R6 R6Class
#' @importFrom purrr map map_dbl map_int
#' @import ggplot2
#' @seealso The function \code{\link{PLNmixture}}, the class \code{\link[=PLNmixturefit]{PLNmixturefit}}
PLNmixturefamily <-
  R6Class(classname = "PLNmixturefamily",
    inherit = PLNfamily,
    active = list(
      #' @field clusters vector indicating the number of clusters considered is the successively fitted models
      clusters = function() private$params
    ),
    private = list(
      formula  = NULL,
      control  = NULL,
      ## the models of each start (one list of models per initialization), until the smoothing
      starts   = NULL,
      ## for each slot and direction (rows forward and backward), whether its model changed since
      ## it last was a source of candidates in this direction
      todo     = NULL,
      ## the models of each start (the current collection when there is none left)
      get_starts = function() if (is.null(private$starts)) list(self$models) else private$starts,
      ## a candidate replaces a model if its bound (penalized by the ridge on the group means) is larger by
      ## more than 1e-4 (relative): smaller gains are the noise of the refits, and would trigger smoothing
      ## passes that bring nothing
      better = function(candidate, model) candidate$pen_loglik > model$pen_loglik + 1e-4 * abs(model$pen_loglik),
      ## for each number of clusters, the model with the best bound among the starts
      best_per_slot = function(starts) {
        lapply(seq_along(self$clusters), function(i) {
          models <- lapply(starts, `[[`, i)
          models[[which.max(map_dbl(models, "pen_loglik"))]]
        })
      },
      ## Among candidate models (warm-started from the model they come from), the one with the best
      ## bound after one EM iteration, then optimized to convergence, without its empty components.
      ## The trials only rank the candidates: their components are fitted to a looser tolerance.
      best_candidate = function(candidates, control) {
        config_fast <- control$config_optim
        config_fast$maxit_out <- 2
        config_fast$ftol_em   <- max(config_fast$ftol_em, 1e-5)
        trials <- parallel::mclapply(candidates, function(model) {
          model$optimize(self$responses, self$covariates, self$offsets, config_fast)
          model
        }, mc.cores = getOption("mc.cores", 1L))
        best_one <- trials[[which.max(map_dbl(trials, "pen_loglik"))]]
        best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
        best_one$prune()
      },
      ## Score of a candidate, without fitting it: the change of the bound when the latent positions are kept,
      ## its Gaussian part (Ward criterion in the metric of the latent variances) and its proportions part,
      ## entropy term xlogx(n_a + n_b) - xlogx(n_a) - xlogx(n_b) gained by merging (lost by splitting)
      size_gain = function(n_a, n_b) .xlogx(n_a + n_b) - .xlogx(n_a) - .xlogx(n_b),
      ward = function(n_a, n_b, mean_a, mean_b, var) n_a * n_b / (n_a + n_b) * sum((mean_a - mean_b)^2 / var),
      ## forward smoothing: split a component in two, along a 2-means of its latent positions; the
      ## max_candidates splits with the best scores are tried
      add_one_cluster = function(model, control) {
        cl <- model$memberships
        latent <- model$latent_pos
        variances <- lapply(model$components, function(C) diag(as.matrix(C$model_par$Sigma)))
        splitable <- which(tabulate(cl, model$k) >= 3)
        splits <- lapply(splitable, function(k_) {
          members <- which(cl == k_)
          halves  <- tryCatch(kmeans(latent[members, , drop = FALSE], 2, nstart = 10)$cluster,
                              error = function(e) NULL)
          if (is.null(halves)) return(NULL)
          a <- members[halves == 1]; b <- members[halves == 2]
          score <- .5 * private$ward(length(a), length(b), colMeans(latent[a, , drop = FALSE]),
                                     colMeans(latent[b, , drop = FALSE]), rep_len(variances[[k_]], model$p)) -
                   private$size_gain(length(a), length(b))
          list(k = k_, moved = b, score = score)
        })
        splits <- Filter(Negate(is.null), splits)
        if (length(splits) == 0) return(NULL)
        splits <- splits[order(-map_dbl(splits, "score"))]
        splits <- head(splits, private$max_candidates(control))
        candidates <- lapply(splits, function(s) {
          moved <- logical(model$n); moved[s$moved] <- TRUE
          model$split(self$responses, self$offsets, s$k, moved, control)
        })
        private$best_candidate(candidates, control)
      },
      ## backward smoothing: merge two components; the max_candidates pairs with the best scores are tried
      remove_one_cluster = function(model, control) {
        pairs <- combn(model$k, 2, simplify = FALSE)
        n_k <- colSums(model$posteriorProb)
        mu  <- as.matrix(model$group_means)
        variances <- lapply(model$components, function(C) rep_len(diag(as.matrix(C$model_par$Sigma)), model$p))
        score <- map_dbl(pairs, function(ij) {
          i <- ij[1]; j <- ij[2]
          pooled <- (n_k[i] * variances[[i]] + n_k[j] * variances[[j]]) / (n_k[i] + n_k[j])
          private$size_gain(n_k[i], n_k[j]) - .5 * private$ward(n_k[i], n_k[j], mu[, i], mu[, j], pooled)
        })
        pairs <- pairs[order(-score)]
        pairs <- head(pairs, private$max_candidates(control))
        candidates <- lapply(pairs, function(ij) model$merge(self$responses, self$offsets, ij[1], ij[2], control))
        private$best_candidate(candidates, control)
      },
      max_candidates = function(control) {
        m <- control$config_optim$max_candidates
        if (is.null(m)) Inf else m
      },
      ## split (merge) a model until it reaches k clusters; NULL if it cannot (a split may bring
      ## nothing, and the full fit of a candidate may empty one of its components)
      split_to = function(model, k, control) {
        while (!is.null(model) && model$k < k) {
          k_before <- model$k
          model <- private$add_one_cluster(model, control)
          if (!is.null(model) && model$k <= k_before) model <- NULL
        }
        if (!is.null(model) && model$k == k) model else NULL
      },
      merge_to = function(model, k, control) {
        while (model$k > k) model <- private$remove_one_cluster(model, control)
        if (model$k == k) model else NULL
      },
      ## chain of splits from the model of the first slot, proposed to each slot it reaches
      split_chain = function(control) {
        chain <- self$models[[1]]$prune()
        for (model_index in seq_along(self$clusters)[-1]) {
          chain <- private$split_to(chain, self$clusters[model_index], control)
          if (is.null(chain)) break
          if (private$better(chain, self$models[[model_index]])) self$models[[model_index]] <- chain
        }
      },
      ## A smoothing step proposes the model of each slot, split (forward) or merged (backward), to
      ## the next slot, and replaces the model there if the candidate has a better bound. A slot is
      ## a source of candidates only if its model changed since it last was one in this direction.
      ## Returns whether a model was replaced.
      smooth_step = function(direction, control) {
        trace <- control$trace > 0
        if (trace) cat("   Going", direction, "")
        forward <- direction == "forward"
        slots   <- seq_along(self$clusters)
        sources <- if (forward) head(slots, -1) else rev(slots[-1])
        improved <- FALSE
        for (from in sources) {
          if (!private$todo[direction, from]) next
          private$todo[direction, from] <- FALSE
          if (trace) cat("+")
          to <- if (forward) from + 1 else from - 1
          to_k <- if (forward) private$split_to else private$merge_to
          candidate <- to_k(self$models[[from]]$prune(), self$clusters[to], control)
          if (!is.null(candidate) && private$better(candidate, self$models[[to]])) {
            self$models[[to]] <- candidate
            private$todo[, to] <- TRUE
            improved <- TRUE
          }
        }
        if (trace) cat("\r                                                                                                    \r")
        improved
      }
    ),
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
  ## PUBLIC MEMBERS ----
  ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    public = list(
    ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    ## Creation -----------------------
    #' @description Initialize all models in the collection, for each start.
      initialize = function(clusters, responses, covariates, offsets, formula, control) {

        ## initialize the required fields
        super$initialize(responses, covariates, offsets, rep(1, nrow(responses)), control)
        private$params  <- clusters
        private$formula <- formula
        private$control <- control

        if (is.list(control$init_cl) || is.numeric(control$init_cl)) {
          ## user-defined clusterings: one per number of clusters
          clusterings <- if (is.list(control$init_cl)) control$init_cl else list(control$init_cl)
          stopifnot("init_cl must give one clustering per number of clusters" = length(clusterings) == length(clusters),
                    "each clustering in init_cl must have one label per sample" =
                      all(lengths(clusterings) == nrow(responses)))
          starts <- list(user = clusterings)
        } else if (is.character(control$init_cl)) {
          stopifnot("init_cl must be among 'kmeans', 'ward.D2' and 'chain'" =
                      length(control$init_cl) > 0 && all(control$init_cl %in% c("kmeans", "ward.D2", "chain")))
          ## clusterings of the latent positions of a fully parametrized PLN: kmeans or CAH on the
          ## distances between their variational distributions, or kmeans on their means
          w <- rep(1, nrow(responses))
          myPLN <- PLNfit$new(responses, covariates, offsets, w, formula, control)
          myPLN$optimize(responses, covariates, offsets, w, control$config_optim)
          Sbar <- rowSums(myPLN$var_par$S2)
          D <- sqrt(as.matrix(dist(myPLN$latent_pos)^2) + outer(Sbar, Sbar, "+"))
          starts <- lapply(setNames(nm = unique(control$init_cl)), function(start) switch(start,
            "kmeans"  = lapply(clusters, function(k) kmeans(D, centers = k, nstart = 30)$cl),
            "ward.D2" = D %>% as.dist() %>% hclust(method = "ward.D2") %>% cutree(clusters) %>% as.data.frame() %>% as.list(),
            ## completed by a chain of splits in optimize()
            "chain"   = lapply(clusters, function(k) kmeans(myPLN$latent_pos, centers = k, nstart = 30)$cl)
          ))
        }
        private$starts <- lapply(starts, function(clusterings) {
          clusterings %>%
            map(as_indicator) %>%
            map(.check_boundaries) %>%
            map(function(Z) {
              PLNmixturefit$new(responses, covariates, offsets, Z, formula, control)}
            )
        })
        self$models <- private$starts[[1]]
      },
      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Optimization ----------------------
      #' @description Call to the optimizer on all models of the collection, for each start; the
      #' collection then holds, for each number of clusters, the model with the best bound
      #' @param config a list for controlling the optimization
      optimize = function(config) {
        starts <- private$get_starts()
        ## the models of all starts at once
        models <- parallel::mclapply(unlist(starts, recursive = FALSE, use.names = FALSE), function(model) {
          if (config$trace == 1) {
            cat("\tnumber of cluster =", model$k, "\r")
            flush.console()
          }
          model$optimize(self$responses, self$covariates, self$offsets, config)
          if (config$trace > 1) {
            cat("\r                                                                                    \r")
            flush.console()
          }
          model
        }, mc.cores = getOption("mc.cores", 1L))
        starts <- setNames(split(models, rep(seq_along(starts), lengths(starts))), names(starts))
        ## the start "chain" proposes a chain of splits from its first model to each of its slots
        ## (the steps of the smoothing work on self$models)
        if ("chain" %in% names(starts)) {
          control <- private$control
          control$config_optim <- config
          self$models <- starts$chain
          private$split_chain(control)
          starts$chain <- self$models
        }
        private$starts <- starts
        self$models <- private$best_per_slot(starts)
      },
      #' @description Smoothing of the collection along the number of clusters, to escape local
      #' optima: the model of each number of clusters is proposed to the next one after a split
      #' (forward) and to the previous one after a merge (backward). Each start is smoothed on its
      #' own; the collection then holds, for each number of clusters, the model with the best bound,
      #' polished (tight tolerance of the EM loop of the mixture).
      #' @param control a list to control the smoothing process
      smooth = function(control) {
        starts <- private$get_starts()
        private$starts <- NULL
        directions <- switch(control$smoothing, both = c("backward", "forward"), none = character(0), control$smoothing)
        if (length(directions) > 0) {
          starts <- lapply(starts, function(models) {
            self$models <- models
            private$todo <- matrix(TRUE, 2, length(models), dimnames = list(c("forward", "backward"), NULL))
            ## passes until none of them replaces a model, at most it_smooth of them
            for (i in seq_len(control$config_optim$it_smooth)) {
              improved <- FALSE
              for (direction in directions) improved <- private$smooth_step(direction, control) || improved
              if (!improved) break
            }
            self$models
          })
        }
        self$models <- private$best_per_slot(starts)
        ## the EM loop of the mixture stops early (ftol_out): the models kept are polished
        config <- control$config_optim
        config$ftol_out  <- min(config$ftol_out, 1e-6)
        config$maxit_out <- max(config$maxit_out, 200)
        self$models <- parallel::mclapply(self$models, function(model) {
          model$optimize(self$responses, self$covariates, self$offsets, config)
          model
        }, mc.cores = getOption("mc.cores", 1L))
      },
      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Graphical methods -------------
      #' @description
      #' Lineplot of selected criteria for all models in the collection
      #' @param criteria A valid model selection criteria for the collection of models. Any of "loglik", "BIC" or "ICL" (all).
      #' @param reverse A logical indicating whether to plot the value of the criteria in the "natural" direction
      #' (loglik - 0.5 penalty) or in the "reverse" direction (-2 loglik + penalty). Default to FALSE, i.e use the
      #' natural direction, on the same scale as the log-likelihood..
      #' @return A [`ggplot2::ggplot`] object
      plot = function(criteria = c("loglik", "BIC", "ICL"), reverse = FALSE) {
        vlines <- map_int(intersect(criteria, c("BIC", "ICL")), function(crit) self$getBestModel(crit)$k)
        p <- super$plot(criteria, reverse) + xlab("# of clusters") + geom_vline(xintercept = vlines, linetype = "dashed", alpha = 0.25)
        p
       },
      #' @description Plot objective value of the optimization problem along the penalty path
      #' @return a [`ggplot2::ggplot`] graph
      plot_objective = function() {
        objective <- self$models %>% map('optim_par') %>% map('objective') %>% unlist
        changes   <- self$models %>% map('optim_par') %>% map('outer_iterations') %>% unlist %>% cumsum
        dplot <- data.frame(iteration = 1:length(objective), objective = objective)
        p <- ggplot(dplot, aes(x = iteration, y = objective)) + geom_line() +
          geom_vline(xintercept = changes, linetype="dashed", alpha = 0.25) +
          ggtitle("Objective along the alternate algorithm") + xlab("iteration (+ changes of model)") + theme_bw()
        p
      },

      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Extractors   -------------------
      #' @description Extract best model in the collection
      #' @param crit a character for the criterion used to performed the selection. Either
      #' "BIC", "ICL" or "loglik". Default is `BIC`
      #' @return a [`PLNmixturefit`] object
      getBestModel = function(crit = c("BIC", "ICL", "loglik")){
        crit <- match.arg(crit)
        stopifnot(!anyNA(self$criteria[[crit]]))
        id <- 1
        if (length(self$criteria[[crit]]) > 1) {
          id <- which.max(self$criteria[[crit]])
        }
        model <- self$models[[id]]$clone()
        model
      },
      ## %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
      ## Print methods ---------------------
      #' @description User friendly print method
      show = function() {
        super$show()
        cat(" Task: Mixture Model \n")
        cat("========================================================\n")
        cat(" - Number of clusters considered: from", min(self$clusters), "to", max(self$clusters),"\n")
        cat(" - Best model (regarding BIC): cluster =", self$getBestModel("BIC")$k, "\n")
        cat(" - Best model (regarding ICL): cluster =", self$getBestModel("ICL")$k, "\n")
      },
      #' @description User friendly print method
      print = function() self$show()
    )
)

