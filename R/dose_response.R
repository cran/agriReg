# ============================================================
# R/dose_response.R
# Dose-response modelling via drc — class agriDRC
# ============================================================

#' Fit a log-logistic or Weibull dose-response model
#'
#' A wrapper around [drc::drm()] providing the four model families most
#' commonly used in herbicide/pesticide and nutrient-response studies.
#' Returns an `agriDRC` object with `print`, `summary`, and `plot` methods.
#'
#' @param data A data frame containing dose and response columns.
#' @param dose_col Character. Name of the dose/concentration column.
#' @param resp_col Character. Name of the response column (e.g. percentage
#'   inhibition, weed biomass reduction, germination rate).
#' @param fct Character. Model function:
#' \describe{
#'   \item{`"LL.4"`}{4-parameter log-logistic (default). Parameters: b, c, d, e.}
#'   \item{`"LL.5"`}{5-parameter log-logistic (asymmetry parameter f added).}
#'   \item{`"W1.4"`}{4-parameter Weibull type-1.}
#'   \item{`"W2.4"`}{4-parameter Weibull type-2.}
#' }
#' @param curveid Optional column name for grouping curves (e.g. `"species"`
#'   or `"treatment"`). Passed directly to `drc::drm()`.
#' @param ... Additional arguments forwarded to `drc::drm()`.
#'
#' @return An object of class `"agriDRC"` containing:
#' \describe{
#'   \item{fit}{The underlying `drc` object.}
#'   \item{fct}{The model function name.}
#'   \item{dose_col, resp_col}{Column names used.}
#'   \item{data}{The data used.}
#'   \item{call}{The matched call.}
#' }
#'
#' @examples
#' \donttest{
#' herbicide_trial <- load_example_data("herbicide_trial")
#' dr <- fit_dose_response(herbicide_trial,
#'                         dose_col = "dose_g_ha",
#'                         resp_col = "weed_control_pct")
#' summary(dr)
#' ed_estimates(dr, respLev = c(10, 50, 90))
#' plot(dr)
#' }
#'
#' @export
fit_dose_response <- function(data, dose_col, resp_col,
                               fct      = c("LL.4", "LL.5", "W1.4", "W2.4"),
                               curveid  = NULL,
                               ...) {
  fct <- match.arg(fct)
  stopifnot(is.data.frame(data),
            dose_col %in% names(data),
            resp_col %in% names(data))

  fct_fn <- switch(fct,
    LL.4 = drc::LL.4(),
    LL.5 = drc::LL.5(),
    W1.4 = drc::W1.4(),
    W2.4 = drc::W2.4()
  )

  frm <- as.formula(sprintf("%s ~ %s", resp_col, dose_col))

  drm_args <- list(formula = frm, data = data, fct = fct_fn, ...)

  if (!is.null(curveid)) {
    stopifnot(curveid %in% names(data))
    drm_args$curveid <- data[[curveid]]
  }

  fit <- tryCatch(
    do.call(drc::drm, drm_args),
    error = function(e) {
      stop(
        sprintf("drc::drm() failed for model '%s'.\n", fct),
        "Check that dose values are positive and response values are in range.\n",
        "Original error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )

  structure(
    list(
      fit      = fit,
      fct      = fct,
      dose_col = dose_col,
      resp_col = resp_col,
      curveid  = curveid,
      data     = data,
      call     = match.call()
    ),
    class = "agriDRC"
  )
}


# ---- Effective dose estimates -----------------------------------------

#' Compute effective dose (ED) estimates from a dose-response model
#'
#' Returns the dose required to achieve a specified percentage of the maximum
#' response, with confidence intervals via the delta method.
#'
#' @param drc_fit An `agriDRC` object.
#' @param respLev Numeric vector of response levels (default `c(10, 50, 90)`).
#'   E.g. `50` = ED50 (dose for 50% of maximum effect).
#' @param interval Type of confidence interval: `"delta"` (default) or `"none"`.
#' @param level Confidence level (default `0.95`).
#'
#' @return A matrix of ED estimates and confidence bounds (printed and
#'   returned invisibly).
#'
#' @export
ed_estimates <- function(drc_fit,
                          respLev  = c(10, 50, 90),
                          interval = "delta",
                          level    = 0.95) {
  stopifnot(inherits(drc_fit, "agriDRC"))
  ed <- drc::ED(drc_fit$fit, respLev = respLev,
                interval = interval, level = level)
  message(sprintf("Effective dose estimates [%s model]:", drc_fit$fct))
  print(ed)
  invisible(ed)
}


# ---- S3 methods -------------------------------------------------------

#' @export
print.agriDRC <- function(x, ...) {
  cat("==================================\n")
  cat(" agriReg: Dose-Response (agriDRC)\n")
  cat("==================================\n")
  cat("Model   :", x$fct, "\n")
  cat("Dose    :", x$dose_col, "\n")
  cat("Response:", x$resp_col, "\n\n")
  cat("Coefficients:\n"); print(coef(x$fit))
  invisible(x)
}


#' @export
summary.agriDRC <- function(object, ...) {
  cat("==================================\n")
  cat(" agriReg: Dose-Response Summary\n")
  cat("==================================\n")
  cat("Model   :", object$fct, "\n")
  cat("Dose    :", object$dose_col, "\n")
  cat("Response:", object$resp_col, "\n\n")
  print(summary(object$fit))
  cat("\nED10 / ED50 / ED90:\n")
  ed_estimates(object, respLev = c(10, 50, 90))
  invisible(object)
}


#' Plot a fitted dose-response curve
#'
#' @param x An `agriDRC` object.
#' @param log_dose Logical. Plot dose on a log10 scale (default `TRUE`).
#' @param n_points Integer. Points on the smooth curve (default 200).
#' @param ... Ignored.
#'
#' @return A `ggplot` object (printed invisibly).
#'
#' @export
plot.agriDRC <- function(x, log_dose = TRUE, n_points = 200, ...) {
  doses <- x$data[[x$dose_col]]
  resps <- x$data[[x$resp_col]]

  d_min <- max(min(doses[doses > 0], na.rm = TRUE) * 0.5, .Machine$double.eps)
  d_max <- max(doses, na.rm = TRUE) * 1.05
  dose_seq <- if (log_dose) {
    10^seq(log10(d_min), log10(d_max), length.out = n_points)
  } else {
    seq(d_min, d_max, length.out = n_points)
  }

  curve_df <- data.frame(dose = dose_seq)
  names(curve_df) <- x$dose_col
  curve_df$.pred  <- tryCatch(
    predict(x$fit, newdata = curve_df),
    error = function(e) rep(NA_real_, n_points)
  )

  obs_df <- data.frame(dose = doses, resp = resps)
  obs_df <- obs_df[obs_df$dose > 0, ]

  p <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = curve_df,
      ggplot2::aes(x = .data[[x$dose_col]], y = .pred),
      colour = "#D85A30", linewidth = 1.1
    ) +
    ggplot2::geom_point(
      data = obs_df,
      ggplot2::aes(x = dose, y = resp),
      colour = "#378ADD", size = 2.2, alpha = 0.8
    ) +
    ggplot2::labs(
      x     = x$dose_col,
      y     = x$resp_col,
      title = paste("Dose-response curve:", x$fct)
    ) +
    ggplot2::theme_minimal()

  if (log_dose) p <- p + ggplot2::scale_x_log10()

  print(p)
  invisible(p)
}
