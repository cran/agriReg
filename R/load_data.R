# ============================================================
# R/load_data.R
# Helper to load example datasets from inst/extdata
# (used when .rda files have not been pre-built)
# ============================================================

#' Load a bundled agriReg example dataset
#'
#' Reads one of the three example datasets shipped with the package from
#' `inst/extdata`. Under normal installation the datasets are available
#' directly via `data(wheat_trial)` etc; this function is a fallback that
#' works even when `.rda` files have not been compiled.
#'
#' @param name One of `"wheat_trial"`, `"maize_growth"`, or
#'   `"herbicide_trial"`.
#'
#' @return A `data.frame`.
#'
#' @examples
#' wheat <- load_example_data("wheat_trial")
#' head(wheat)
#'
#' @export
load_example_data <- function(name = c("wheat_trial", "maize_growth",
                                        "herbicide_trial")) {
  name  <- match.arg(name)
  fpath <- system.file("extdata", paste0(name, ".csv"), package = "agriReg")
  if (!nzchar(fpath))
    stop(sprintf("Dataset '%s' not found in package extdata.", name))
  utils::read.csv(fpath, stringsAsFactors = FALSE)
}
