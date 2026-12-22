## =========================================================================================
##
## PUBLIC S3 METHODS FOR PLNfamily
##
## =========================================================================================

## Auxiliary functions to check the given class of an objet
isPLNfamily <- function(Robject) {inherits(Robject, 'PLNfamily'       )}

## S3 methods declared generic for children of PLNfamily

#' Best model extraction from a collection of models
#'
#' @param Robject an R6 object with class [`PLNPCAfamily`], [`PLNmixturefamily`], [`PLNnetworkfamily`] or
#'   [`ZIPLNnetworkfamily`]
#' @param crit a character for the criterion used to perform the selection:
#'   * `"ICL"` (default) or `"BIC"` for `PLNPCA`;
#'   * `"ICL"` (default), `"BIC"` or `"loglik"` for `PLNmixture`;
#'   * `"BIC"` (default), `"EBIC"` or `"StARS"` for `PLNnetwork` and `ZIPLNnetwork`. If StARS (Stability Approach
#'     to Regularization Selection) is chosen and stability selection was not yet performed, the function calls
#'     [stability_selection()] with its default arguments.
#' @param ... additional parameters for the StARS criterion (only for the networks): `stability`, a scalar
#'   indicating the target stability (= 1 - 2 beta) at which the network is selected. Default is \code{0.9}.
#' @return an R6 object with class [`PLNPCAfit`], [`PLNmixturefit`], [`PLNnetworkfit`] or [`ZIPLNfit_sparse`]
#'
#' @examples
#' \donttest{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPCA <- PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, ranks = 1:4)
#' myModel <- getBestModel(myPCA)
#' }
#' @export
getBestModel <- function(Robject, crit, ...) {UseMethod("getBestModel", Robject)}

#' Model extraction from a collection of models
#'
#' @param Robject an R6 object with class [`PLNPCAfamily`], [`PLNmixturefamily`], [`PLNnetworkfamily`] or
#'   [`ZIPLNnetworkfamily`]
#' @param var value of the parameter that identifies the model to be extracted from the collection: the rank for
#'   `PLNPCA`, the number of clusters for `PLNmixture`, the penalty for the networks. If no exact match is found,
#'   the model with closest parameter value is returned with a warning.
#' @param index Integer index of the model to be returned. Only the first value is taken into account.
#'
#' @return an R6 object with class [`PLNPCAfit`], [`PLNmixturefit`], [`PLNnetworkfit`] or [`ZIPLNfit_sparse`]
#' @examples
#' \donttest{
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPCA <- PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, ranks = 1:5)
#' myModel <- getModel(myPCA, 2)
#' }
#' @export
getModel <- function(Robject, var , index) {UseMethod("getModel"    , Robject)}

#' Display the criteria associated with a collection of PLN fits (a PLNfamily)
#'
#' @name plot.PLNfamily
#'
#' @param x an R6 object with class [`PLNfamily`]
#' @param criteria vector of characters. The criteria to plot in c("loglik", "BIC", "ICL").
#' Default is  c("loglik", "BIC", "ICL").
#' @param reverse A logical indicating whether to plot the value of the criteria in the "natural" direction
#' (loglik - 0.5 penalty) or in the "reverse" direction (-2 loglik + penalty). Default to FALSE, i.e use the
#' natural direction, on the same scale as the log-likelihood.
#' @param ... additional parameters for S3 compatibility. Not used
#'
#' @seealso [plot.PLNPCAfamily()] and [plot.PLNnetworkfamily()]
#'
#' @return Produces a plot  representing the evolution of the criteria of the different models considered,
#' highlighting the best model in terms of BIC and ICL (see details).
#'
#' @details The BIC and ICL criteria have the form 'loglik - 1/2 * penalty'
#' so that they are on the same scale as the model log-likelihood. You can change this direction and use the alternate form '-2*loglik + penalty', as some authors do, by setting \code{reverse = TRUE}.
#' @examples
#' data(trichoptera)
#' trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
#' myPCAs <- PLNPCA(Abundance ~ 1 + offset(log(Offset)), data = trichoptera, ranks = 1:5)
#' \donttest{
#' plot(myPCAs)
#' }
#' @export
plot.PLNfamily <- function(x, criteria = c("loglik", "BIC", "ICL"), reverse = FALSE, ...) {
  stopifnot(isPLNfamily(x))
  x$plot(criteria, reverse)
}
