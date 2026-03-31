#' agriReg: Linear and Nonlinear Regression for Agricultural Data
#'
#' @description
#' `agriReg` provides a unified interface for fitting, comparing, and
#' visualising regression models commonly used in agricultural research:
#'
#' - **Linear & mixed-effects models** via [fit_linear()] (wraps `lm` / `lme4::lmer`)
#' - **Nonlinear growth curves** via [fit_nonlinear()] — logistic, Gompertz,
#'   asymptotic, linear-plateau, quadratic
#' - **Dose-response models** via [fit_dose_response()] — 4/5-parameter
#'   log-logistic and Weibull (wraps `drc`)
#' - **Model comparison** via [compare_models()] — AIC, BIC, RMSE side by side
#' - **Diagnostics** via [gof_stats()], [residual_check()], and S3 `plot()` methods
#'
#' @section Typical workflow:
#' ```r
#' library(agriReg)
#'
#' # 1. Clean field trial data
#' trial <- clean_agri_data(my_data, yield_col = "yield_tha")
#'
#' # 2. Linear mixed model (treatment + block structure)
#' lm_fit <- fit_linear(trial,
#'                      formula = "yield_tha ~ nitrogen + phosphorus",
#'                      random  = "(1|block)")
#' summary(lm_fit)
#' plot(lm_fit, type = "residuals")
#'
#' # 3. Nonlinear growth curve
#' nl_fit <- fit_nonlinear(trial, x_col = "days", y_col = "biomass",
#'                         model = "logistic")
#' plot(nl_fit)
#'
#' # 4. Dose-response
#' dr_fit <- fit_dose_response(herb_data,
#'                             dose_col = "dose_g_ha",
#'                             resp_col = "weed_control_pct")
#' ed_estimates(dr_fit, respLev = c(50, 90))
#'
#' # 5. Compare models
#' compare_models(linear = lm_fit, nonlinear = nl_fit)
#' ```
#'
#' @docType package
#' @name agriReg-package
#' @aliases agriReg
#' @importFrom stats nobs
#' @importFrom utils capture.output
"_PACKAGE"