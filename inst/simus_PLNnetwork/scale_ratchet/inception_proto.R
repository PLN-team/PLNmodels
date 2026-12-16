## Prototype: scale of the penalty fixed at the inception (all species, or the species
## detected as semi-degenerate in the inception: variance > thr), by patching
## penalty_scale_of() in the namespace. The first call of a path is the start of fit 1,
## on the residual covariance of the inception.
proto <- new.env()
proto$mode <- "none"; proto$thr <- 5; proto$s_inc <- NULL
proto_reset <- function(mode = "none", thr = 5) { proto$mode <- mode; proto$thr <- thr; proto$s_inc <- NULL }
local({
  ns <- asNamespace("PLNmodels")
  orig <- get("penalty_scale_of", ns)
  patched <- function(S, scale_min = NULL) {
    s <- orig(S, NULL)
    if (proto$mode != "none") {
      if (is.null(proto$s_inc)) proto$s_inc <- s
      if (proto$mode == "inception") s <- proto$s_inc
      if (proto$mode == "detect") { det <- proto$s_inc^2 > proto$thr; s[det] <- proto$s_inc[det] }
      if (proto$mode == "detect_floor") { det <- proto$s_inc^2 > proto$thr; s[det] <- pmax(s[det], proto$s_inc[det]) }
    }
    if (!is.null(scale_min)) s <- pmax(s, scale_min)
    s
  }
  environment(patched) <- environment()
  if (bindingIsLocked("penalty_scale_of", ns)) unlockBinding("penalty_scale_of", ns)
  assign("penalty_scale_of", patched, envir = ns)
})
## variants: list(mode, ratchet, refit)
proto_variants <- list(
  default      = list(mode = "none",      ratchet = TRUE,  refit = TRUE),
  none         = list(mode = "none",      ratchet = FALSE, refit = FALSE),  # #208 alone
  inception    = list(mode = "inception", ratchet = FALSE, refit = FALSE),
  detect       = list(mode = "detect",    ratchet = FALSE, refit = FALSE),
  detect_floor = list(mode = "detect_floor", ratchet = FALSE, refit = FALSE)
)
