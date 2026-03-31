# ============================================================
# R/datasets.R
# Simulated agricultural datasets bundled with the package
# ============================================================

#' Simulated wheat nitrogen-response trial
#'
#' A simulated dataset from a randomised complete block design (RCBD) testing
#' four nitrogen rates across three blocks and two phosphorus levels.
#'
#' @format A data frame with 72 rows and 6 variables:
#' \describe{
#'   \item{block}{Block identifier (`A`, `B`, `C`).}
#'   \item{nitrogen}{Nitrogen application rate (kg/ha).}
#'   \item{phosphorus}{Phosphorus level (`low`, `high`).}
#'   \item{variety}{Crop variety (`V1`, `V2`).}
#'   \item{yield}{Grain yield (t/ha).}
#'   \item{biomass}{Above-ground dry biomass (t/ha).}
#' }
#'
#' @source Simulated for package demonstration.
#' @name wheat_trial
#' @docType data
NULL


#' Simulated maize growth time-series
#'
#' Daily above-ground biomass measurements from 10 maize plants tracked
#' from emergence to physiological maturity under well-watered conditions.
#'
#' @format A data frame with 200 rows and 4 variables:
#' \describe{
#'   \item{plant_id}{Plant identifier (1–10).}
#'   \item{days}{Days after emergence.}
#'   \item{biomass_g}{Dry biomass (g/plant).}
#'   \item{treatment}{Water treatment (`WW` = well-watered, `DS` = drought-stressed).}
#' }
#'
#' @source Simulated for package demonstration.
#' @name maize_growth
#' @docType data
NULL


#' Simulated herbicide dose-response dataset
#'
#' Weed control percentage measured across seven herbicide doses for two
#' weed species.
#'
#' @format A data frame with 84 rows and 4 variables:
#' \describe{
#'   \item{species}{Weed species (`Amaranth`, `Ryegrass`).}
#'   \item{dose_g_ha}{Herbicide dose (g active ingredient per hectare).}
#'   \item{weed_control_pct}{Weed control percentage (0–100).}
#'   \item{rep}{Replicate number (1–6).}
#' }
#'
#' @source Simulated for package demonstration.
#' @name herbicide_trial
#' @docType data
NULL
