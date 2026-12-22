# Extract edge selection frequency in bootstrap subsamples

Extracts edge selection frequency in networks reconstructed from
bootstrap subsamples during the stars stability selection procedure, as
either a matrix or a named vector. In the latter case, edge names follow
igraph naming convention.

## Usage

``` r
extract_probs(
  Robject,
  penalty = NULL,
  index = NULL,
  crit = c("StARS", "BIC", "EBIC"),
  format = c("matrix", "vector"),
  tol = 1e-05
)
```

## Arguments

- Robject:

  an object with class
  [`PLNnetworkfamily`](https://pln-team.github.io/PLNmodels/reference/PLNnetworkfamily.md),
  i.e. an output from
  [`PLNnetwork()`](https://pln-team.github.io/PLNmodels/reference/PLNnetwork.md)

- penalty:

  penalty used for the bootstrap subsamples

- index:

  Integer index of the model to be returned. Only the first value is
  taken into account.

- crit:

  a character for the criterion used to perform the selection:

  - `"ICL"` (default) or `"BIC"` for `PLNPCA`;

  - `"ICL"` (default), `"BIC"` or `"loglik"` for `PLNmixture`;

  - `"BIC"` (default), `"EBIC"` or `"StARS"` for `PLNnetwork` and
    `ZIPLNnetwork`. If StARS (Stability Approach to Regularization
    Selection) is chosen and stability selection was not yet performed,
    the function calls
    [`stability_selection()`](https://pln-team.github.io/PLNmodels/reference/stability_selection.md)
    with its default arguments.

- format:

  output format. Either a matrix (default) or a named vector.

- tol:

  tolerance for rounding error when comparing penalties.

## Value

Either a matrix or named vector of edge-wise probabilities. In the
latter case, edge names follow igraph convention.

## Examples

``` r
data(trichoptera)
trichoptera <- prepare_data(trichoptera$Abundance, trichoptera$Covariate)
nets <- PLNnetwork(Abundance ~ 1 + offset(log(Offset)), data = trichoptera)
#> 
#>  Initialization...
#>  Adjusting 30 PLN with sparse inverse covariance estimation
#>  Joint optimization alternating gradient descent and graphical-lasso
#>  sparsifying penalty = 0.3942411 
    sparsifying penalty = 0.364149 
    sparsifying penalty = 0.3363538 
    sparsifying penalty = 0.3106802 
    sparsifying penalty = 0.2869663 
    sparsifying penalty = 0.2650624 
    sparsifying penalty = 0.2448304 
    sparsifying penalty = 0.2261427 
    sparsifying penalty = 0.2088814 
    sparsifying penalty = 0.1929377 
    sparsifying penalty = 0.1782109 
    sparsifying penalty = 0.1646082 
    sparsifying penalty = 0.1520438 
    sparsifying penalty = 0.1404384 
    sparsifying penalty = 0.1297189 
    sparsifying penalty = 0.1198176 
    sparsifying penalty = 0.110672 
    sparsifying penalty = 0.1022245 
    sparsifying penalty = 0.09442179 
    sparsifying penalty = 0.08721465 
    sparsifying penalty = 0.08055763 
    sparsifying penalty = 0.07440874 
    sparsifying penalty = 0.06872918 
    sparsifying penalty = 0.06348314 
    sparsifying penalty = 0.05863753 
    sparsifying penalty = 0.05416178 
    sparsifying penalty = 0.05002765 
    sparsifying penalty = 0.04620909 
    sparsifying penalty = 0.04268199 
    sparsifying penalty = 0.03942411 

#>  Post-treatments
#>  DONE!
# \donttest{
stability_selection(nets)
#> 
#> Stability Selection for PLNnetwork: 
#> subsampling: ++++++++++++++++++++
probs <- extract_probs(nets, crit = "StARS", format = "vector")
probs
#> Che|Hyc Che|Hym Hyc|Hym Che|Hys Hyc|Hys Hym|Hys Che|Psy Hyc|Psy Hym|Psy Hys|Psy 
#>    0.00    0.00    0.00    0.00    0.00    0.45    0.00    0.00    1.00    0.00 
#> Che|Aga Hyc|Aga Hym|Aga Hys|Aga Psy|Aga Che|Glo Hyc|Glo Hym|Glo Hys|Glo Psy|Glo 
#>    0.00    0.00    0.95    0.00    0.00    0.00    0.00    0.00    0.00    0.00 
#> Aga|Glo Che|Ath Hyc|Ath Hym|Ath Hys|Ath Psy|Ath Aga|Ath Glo|Ath Che|Cea Hyc|Cea 
#>    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00 
#> Hym|Cea Hys|Cea Psy|Cea Aga|Cea Glo|Cea Ath|Cea Che|Ced Hyc|Ced Hym|Ced Hys|Ced 
#>    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00    1.00    0.00 
#> Psy|Ced Aga|Ced Glo|Ced Ath|Ced Cea|Ced Che|Set Hyc|Set Hym|Set Hys|Set Psy|Set 
#>    0.75    0.00    0.00    0.25    0.00    0.00    0.00    0.00    0.00    0.10 
#> Aga|Set Glo|Set Ath|Set Cea|Set Ced|Set Che|All Hyc|All Hym|All Hys|All Psy|All 
#>    0.00    0.00    0.00    0.00    0.00    0.00    0.00    1.00    0.00    0.00 
#> Aga|All Glo|All Ath|All Cea|All Ced|All Set|All Che|Han Hyc|Han Hym|Han Hys|Han 
#>    0.95    0.00    0.00    0.00    0.00    1.00    0.00    0.00    0.00    0.00 
#> Psy|Han Aga|Han Glo|Han Ath|Han Cea|Han Ced|Han Set|Han All|Han Che|Hfo Hyc|Hfo 
#>    1.00    0.00    0.00    0.00    0.00    0.00    0.05    0.00    0.00    0.00 
#> Hym|Hfo Hys|Hfo Psy|Hfo Aga|Hfo Glo|Hfo Ath|Hfo Cea|Hfo Ced|Hfo Set|Hfo All|Hfo 
#>    0.45    0.00    0.10    1.00    0.00    0.00    0.00    0.20    0.35    0.10 
#> Han|Hfo Che|Hsp Hyc|Hsp Hym|Hsp Hys|Hsp Psy|Hsp Aga|Hsp Glo|Hsp Ath|Hsp Cea|Hsp 
#>    0.00    0.00    0.00    0.70    0.00    0.70    1.00    0.00    0.00    0.00 
#> Ced|Hsp Set|Hsp All|Hsp Han|Hsp Hfo|Hsp Che|Hve Hyc|Hve Hym|Hve Hys|Hve Psy|Hve 
#>    0.25    0.55    0.05    0.15    1.00    0.00    0.00    0.00    0.00    0.00 
#> Aga|Hve Glo|Hve Ath|Hve Cea|Hve Ced|Hve Set|Hve All|Hve Han|Hve Hfo|Hve Hsp|Hve 
#>    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00    0.00 
#> Che|Sta Hyc|Sta Hym|Sta Hys|Sta Psy|Sta Aga|Sta Glo|Sta Ath|Sta Cea|Sta Ced|Sta 
#>    0.00    0.00    0.90    0.05    1.00    0.90    0.00    0.00    0.00    0.85 
#> Set|Sta All|Sta Han|Sta Hfo|Sta Hsp|Sta Hve|Sta 
#>    0.00    0.00    0.30    0.10    0.00    0.00 
# }

# \donttest{
## Add edge attributes to graph using igraph
net_stars <- getBestModel(nets, "StARS")
g <- plot(net_stars, type = "partial_cor", plot = FALSE)
library(igraph)
#> 
#> Attaching package: ‘igraph’
#> The following objects are masked from ‘package:stats’:
#> 
#>     decompose, spectrum
#> The following object is masked from ‘package:base’:
#> 
#>     union
E(g)$prob <- probs[as_ids(E(g))]
g
#> IGRAPH 9281651 UNW- 17 18 -- 
#> + attr: name (v/c), label (v/c), label.cex (v/n), size (v/n),
#> | label.color (v/c), weight (e/n), width (e/n), color (e/c), prob (e/n)
#> + edges from 9281651 (vertex names):
#>  [1] Hym--Psy Hym--Aga Hym--Ced Hym--All Hym--Hsp Hym--Sta Psy--Ced Psy--Han
#>  [9] Psy--Hsp Psy--Sta Aga--All Aga--Hfo Aga--Hsp Aga--Sta Ced--Sta Set--All
#> [17] Set--Hsp Hfo--Hsp
# }
```
