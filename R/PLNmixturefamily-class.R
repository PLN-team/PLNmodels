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
      ## slots whose model changed since it was last a source of candidates (forward, backward)
      todo_fwd = NULL,
      todo_bwd = NULL,
      ## a candidate replaces a model if its bound is larger by more than 1e-4 (relative): smaller
      ## gains are the noise of the refits, and would trigger smoothing passes that bring nothing
      better = function(candidate, model) candidate$loglik > model$loglik + 1e-4 * abs(model$loglik),
      ## for each number of clusters, the model with the best bound among the starts
      best_per_slot = function(starts) {
        lapply(seq_along(self$clusters), function(i) {
          models <- lapply(starts, `[[`, i)
          models[[which.max(map_dbl(models, "loglik"))]]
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
        best_one <- trials[[which.max(map_dbl(trials, "loglik"))]]
        best_one$optimize(self$responses, self$covariates, self$offsets, control$config_optim)
        best_one$prune()
      },
      ## forward smoothing: split a component in two, along a 2-means of its latent positions
      add_one_cluster = function(model, control) {
        cl <- model$memberships
        latent <- model$latent_pos
        splitable <- which(tabulate(cl, model$k) >= 3)
        candidates <- lapply(splitable, function(k_) {
          members <- which(cl == k_)
          halves  <- tryCatch(kmeans(latent[members, , drop = FALSE], 2, nstart = 10)$cluster,
                              error = function(e) NULL)
          if (is.null(halves)) return(NULL)
          moved <- logical(model$n); moved[members[halves == 2]] <- TRUE
          model$split(self$responses, self$offsets, k_, moved, control)
        })
        candidates <- Filter(Negate(is.null), candidates)
        if (length(candidates) == 0) return(NULL)
        private$best_candidate(candidates, control)
      },
      ## backward smoothing: merge two components, among the max_merge pairs whose means are the closest
      remove_one_cluster = function(model, control, max_merge = 30) {
        pairs <- combn(model$k, 2, simplify = FALSE)
        if (length(pairs) > max_merge) {
          mu <- as.matrix(model$group_means)
          distance <- map_dbl(pairs, function(ij) sum((mu[, ij[1]] - mu[, ij[2]])^2))
          pairs <- pairs[order(distance)[seq_len(max_merge)]]
        }
        candidates <- lapply(pairs, function(ij) model$merge(self$responses, self$offsets, ij[1], ij[2], control))
        private$best_candidate(candidates, control)
      },
      ## split a model until it reaches k clusters, unless a split brings nothing (the full fit
      ## of a candidate may empty one of its components): NULL then
      split_to = function(model, k, control) {
        while (!is.null(model) && model$k < k) {
          k_before <- model$k
          model <- private$add_one_cluster(model, control)
          if (!is.null(model) && model$k <= k_before) model <- NULL
        }
        if (!is.null(model) && model$k == k) model else NULL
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
      ## Each smoothing step replaces a model by the candidate reaching the number of clusters of
      ## its slot, if the candidate has a better bound; it returns whether a model was replaced.
      ## A slot is a source of candidates only if its model changed since it last was one.
      smooth_forward  = function(control) {
        trace <- control$trace > 0
        if (trace) cat("   Going forward ")
        improved <- FALSE
        for (model_index in head(seq_along(self$clusters), -1)) {
          if (!private$todo_fwd[model_index]) next
          private$todo_fwd[model_index] <- FALSE
          if (trace) cat("+")
          candidate <- private$split_to(self$models[[model_index]]$prune(), self$clusters[model_index + 1], control)
          if (is.null(candidate)) next
          if (private$better(candidate, self$models[[model_index + 1]])) {
            self$models[[model_index + 1]] <- candidate
            private$todo_fwd[model_index + 1] <- private$todo_bwd[model_index + 1] <- TRUE
            improved <- TRUE
          }
        }
        if (trace) cat("\r                                                                                                    \r")
        improved
      },
      smooth_backward = function(control) {
        trace <- control$trace > 0
        if (trace) cat("   Going backward ")
        improved <- FALSE
        for (model_index in rev(seq_along(self$clusters)[-1])) {
          if (!private$todo_bwd[model_index]) next
          private$todo_bwd[model_index] <- FALSE
          if (trace) cat("+")
          target_k  <- self$clusters[model_index - 1]
          candidate <- self$models[[model_index]]$prune()
          ## merging removes one component, pruning possibly more
          while (candidate$k > target_k) candidate <- private$remove_one_cluster(candidate, control)
          if (candidate$k != target_k) next
          if (private$better(candidate, self$models[[model_index - 1]])) {
            self$models[[model_index - 1]] <- candidate
            private$todo_fwd[model_index - 1] <- private$todo_bwd[model_index - 1] <- TRUE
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
          myPLN <- PLNfit$new(responses, covariates, offsets, rep(1, nrow(responses)), formula, control)
          myPLN$optimize(responses, covariates, offsets, rep(1, nrow(responses)), control$config_optim)
          Sbar <- rowSums(myPLN$var_par$S2)
          D <- sqrt(as.matrix(dist(myPLN$latent_pos)^2) + outer(Sbar,rep(1,myPLN$n)) + outer(rep(1, myPLN$n), Sbar))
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
        starts <- if (is.null(private$starts)) list(self$models) else private$starts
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
      #' @description
      #' function to restart clustering to avoid local minima by smoothing the loglikelihood values as a function of the number of clusters.
      #' Each start is smoothed on its own; the collection then holds, for each number of clusters,
      #' the model with the best bound, polished (tight tolerance of the EM loop of the mixture)
      #' @param control a list to control the smoothing process
      smooth = function(control) {
        if (control$trace > 0) control$trace <- TRUE else control$trace <- FALSE
        starts <- if (is.null(private$starts)) list(self$models) else private$starts
        private$starts <- NULL
        if (control$smoothing != "none") {
          starts <- lapply(starts, function(models) {
            self$models <- models
            private$todo_fwd <- private$todo_bwd <- rep(TRUE, length(models))
            ## passes until none of them replaces a model, at most it_smooth of them
            for (i in seq_len(control$config_optim$it_smooth)) {
              improved <- FALSE
              if (control$smoothing %in% c('backward', 'both')) improved <- private$smooth_backward(control) || improved
              if (control$smoothing %in% c('forward' , 'both')) improved <- private$smooth_forward(control)  || improved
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
      #' "BIC", "ICL" or "loglik". Default is `ICL`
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

