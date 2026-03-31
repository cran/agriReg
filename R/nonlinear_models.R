# ============================================================
# R/nonlinear_models.R
# Nonlinear growth and response-curve fitting -- class agriNLS
# ============================================================

#' Fit a nonlinear growth or response curve to agricultural data
#'
#' Provides a unified interface for five model families commonly used in
#' agronomic research. Automatic starting-value heuristics are applied when
#' `start` is not supplied, making the function usable without prior
#' knowledge of parameter ranges.
#'
#' @param data A data frame (or `agriData`) with at least `x_col` and `y_col`.
#' @param x_col Character. Name of the independent variable column (e.g.
#'   `"days"`, `"dose"`, `"nitrogen_kg_ha"`).
#' @param y_col Character. Name of the response column (e.g. `"yield"`,
#'   `"biomass"`, `"plant_height"`).
#' @param model One of:
#' \describe{
#'   \item{`"logistic"`}{3-parameter logistic: \eqn{y = Asym / (1 + exp((xmid - x)/scal))}}
#'   \item{`"gompertz"`}{3-parameter Gompertz: \eqn{y = Asym \cdot \exp(-\exp(b2(b3-x)))}}
#'   \item{`"asymptotic"`}{Asymptotic / Mitscherlich: \eqn{y = Asym(1 - \exp(-rate \cdot x))}}
#'   \item{`"linear_plateau"`}{Linear-plateau (broken-stick): \eqn{y = a + b \cdot \min(x, cp)}}
#'   \item{`"quadratic"`}{Quadratic polynomial: \eqn{y = a + b \cdot x + c \cdot x^2}}
#' }
#' @param start Optional named list of starting parameter values. When
#'   `NULL` (default), heuristic starting values are derived from the data.
#' @param control A list passed to [stats::nls.control()]. Increase
#'   `maxiter` if convergence fails.
#'
#' @return An object of class `"agriNLS"`, a named list containing:
#' \describe{
#'   \item{fit}{The `nls` object.}
#'   \item{model}{Character: the model name.}
#'   \item{x_col, y_col}{Column names used.}
#'   \item{data}{The data used for fitting.}
#'   \item{call}{The matched call.}
#' }
#'
#' @examples
#' \donttest{
#' maize_growth <- load_example_data("maize_growth")
#' nl <- fit_nonlinear(maize_growth, x_col = "days", y_col = "biomass_g",
#'                     model = "logistic")
#' summary(nl)
#' plot(nl)
#' }
#'
#' @export
fit_nonlinear <- function(data, x_col, y_col,
                           model   = c("logistic", "gompertz", "asymptotic",
                                       "linear_plateau", "quadratic"),
                           start   = NULL,
                           control = nls.control(maxiter = 500, tol = 1e-6)) {
  model <- match.arg(model)
  stopifnot(is.data.frame(data), x_col %in% names(data), y_col %in% names(data))

  x <- data[[x_col]]
  y <- data[[y_col]]

  if (is.null(start)) {
    start <- .auto_starts(x, y, model)
    message(sprintf("Auto starting values for '%s': %s",
                    model,
                    paste(names(start), round(unlist(start), 3),
                          sep = "=", collapse = ", ")))
  }

  # Build the formula with x and y resolved to column references
  formula_str <- switch(model,
    logistic       = sprintf("%s ~ Asym / (1 + exp((xmid - %s) / scal))", y_col, x_col),
    gompertz       = sprintf("%s ~ Asym * exp(-exp(b2 * (b3 - %s)))", y_col, x_col),
    asymptotic     = sprintf("%s ~ Asym * (1 - exp(-rate * %s))", y_col, x_col),
    linear_plateau = sprintf("%s ~ ifelse(%s < cp, a + b * %s, a + b * cp)",
                             y_col, x_col, x_col),
    quadratic      = sprintf("%s ~ a + b * %s + c * I(%s^2)", y_col, x_col, x_col)
  )

  frm <- as.formula(formula_str)

  fit <- tryCatch(
    nls(frm, data = data, start = start, control = control),
    error = function(e) {
      stop(
        sprintf(
          "nls() failed for model '%s'.\n",
          model
        ),
        "Try supplying better starting values via `start =`.\n",
        "Heuristic start was: ",
        paste(names(start), round(unlist(start), 3), sep = "=", collapse = ", "),
        "\nOriginal error: ", conditionMessage(e),
        call. = FALSE
      )
    }
  )

  structure(
    list(
      fit    = fit,
      model  = model,
      x_col  = x_col,
      y_col  = y_col,
      data   = data,
      call   = match.call()
    ),
    class = "agriNLS"
  )
}


# ---- Heuristic starting values ----------------------------------------

.auto_starts <- function(x, y, model) {
  x <- x[!is.na(x) & !is.na(y)]
  y <- y[!is.na(x) & !is.na(y)]

  list(
    logistic = list(
      Asym = max(y) * 1.05,
      xmid = median(x),
      scal = diff(range(x)) / 6
    ),
    gompertz = list(
      Asym = max(y) * 1.05,
      b2   = -1,
      b3   = median(x)
    ),
    asymptotic = list(
      Asym = max(y) * 1.2,
      rate = 1 / (0.5 * max(x))
    ),
    linear_plateau = list(
      a  = min(y),
      b  = (max(y) - min(y)) / (diff(range(x)) / 2),
      cp = median(x)
    ),
    quadratic = list(
      a = min(y),
      b = (max(y) - min(y)) / (diff(range(x))),
      c = -(max(y) - min(y)) / (diff(range(x))^2)
    )
  )[[model]]
}


# ---- S3 methods -------------------------------------------------------

#' @export
print.agriNLS <- function(x, ...) {
  cat("==================================\n")
  cat(" agriReg: Nonlinear Model (agriNLS)\n")
  cat("==================================\n")
  cat("Model  :", x$model, "\n")
  cat(sprintf("Formula: %s ~ f(%s)\n\n", x$y_col, x$x_col))
  cf <- coef(x$fit)
  cat("Parameters:\n")
  for (nm in names(cf))
    cat(sprintf("  %-8s = %.4f\n", nm, cf[nm]))
  gf <- gof_stats(x)
  cat(sprintf("\nRMSE: %.4f  |  AIC: %.2f  |  R2: %.4f\n",
              gf$RMSE, gf$AIC, gf$R2))
  invisible(x)
}


#' @export
summary.agriNLS <- function(object, ...) {
  cat("==================================\n")
  cat(" agriReg: Nonlinear Model Summary\n")
  cat("==================================\n")
  cat("Model :", object$model, "\n\n")
  print(summary(object$fit))
  cat("\n--- Goodness-of-fit ---\n")
  gf <- gof_stats(object)
  cat(sprintf("R2   : %.4f\n", gf$R2))
  cat(sprintf("RMSE : %.4f\n", gf$RMSE))
  cat(sprintf("MAE  : %.4f\n", gf$MAE))
  cat(sprintf("AIC  : %.2f\n", gf$AIC))
  cat(sprintf("BIC  : %.2f\n", gf$BIC))
  invisible(object)
}


#' @export
coef.agriNLS <- function(object, ...) coef(object$fit)


#' @export
residuals.agriNLS <- function(object, ...) residuals(object$fit)


#' @export
fitted.agriNLS <- function(object, ...) fitted(object$fit)


#' @export
predict.agriNLS <- function(object, newdata = NULL, ...) {
  if (is.null(newdata)) return(fitted(object$fit))
  predict(object$fit, newdata = newdata, ...)
}


#' Plot a fitted nonlinear curve over observed data
#'
#' @param x An `agriNLS` object.
#' @param n_points Integer. Number of points on the fitted curve (default 300).
#' @param show_residuals Logical. When `TRUE`, adds vertical line segments
#'   from observed points to the curve. Default `FALSE`.
#' @param ... Ignored.
#'
#' @return A `ggplot` object (printed invisibly).
#'
#' @export
plot.agriNLS <- function(x, n_points = 300, show_residuals = FALSE, ...) {
  xr    <- range(x$data[[x$x_col]], na.rm = TRUE)
  xseq  <- seq(xr[1], xr[2], length.out = n_points)
  nd    <- setNames(data.frame(xseq), x$x_col)

  # Predict along the curve
  nd$.fitted <- tryCatch(
    predict(x$fit, newdata = nd),
    error = function(e) rep(NA_real_, n_points)
  )

  obs_df <- data.frame(
    xv = x$data[[x$x_col]],
    yv = x$data[[x$y_col]]
  )
  obs_df$.fitted <- fitted(x$fit)

  p <- ggplot2::ggplot() +
    ggplot2::geom_line(
      data = nd,
      ggplot2::aes(x = .data[[x$x_col]], y = .fitted),
      colour = "#D85A30", linewidth = 1.1
    ) +
    ggplot2::geom_point(
      data = obs_df,
      ggplot2::aes(x = xv, y = yv),
      colour = "#639922", size = 2.2, alpha = 0.75
    ) +
    ggplot2::labs(
      x     = x$x_col,
      y     = x$y_col,
      title = paste("Nonlinear fit:", x$model),
      subtitle = paste(
        "Params:",
        paste(names(coef(x$fit)),
              round(coef(x$fit), 3), sep = "=", collapse = "  ")
      )
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 9))

  if (show_residuals) {
    p <- p +
      ggplot2::geom_segment(
        data = obs_df,
        ggplot2::aes(x = xv, xend = xv, y = yv, yend = .fitted),
        colour = "#B4B2A9", linewidth = 0.4, alpha = 0.8
      )
  }

  print(p)
  invisible(p)
}


#' Find the optimal x value (e.g. economic optimum dose)
#'
#' For quadratic and linear-plateau models, computes the x value that
#' maximises the predicted response.
#'
#' @param nls_fit An `agriNLS` object fitted with `model = "quadratic"` or
#'   `"linear_plateau"`.
#'
#' @return A named numeric vector with `x_opt` (optimum x) and `y_max`
#'   (predicted maximum y).
#'
#' @export
optimum_dose <- function(nls_fit) {
  stopifnot(inherits(nls_fit, "agriNLS"))
  cf <- coef(nls_fit$fit)

  if (nls_fit$model == "quadratic") {
    if (!all(c("a", "b", "c") %in% names(cf)))
      stop("Quadratic model must have parameters a, b, c.")
    x_opt <- -cf["b"] / (2 * cf["c"])
    y_max <- cf["a"] + cf["b"] * x_opt + cf["c"] * x_opt^2
    return(c(x_opt = unname(x_opt), y_max = unname(y_max)))
  }

  if (nls_fit$model == "linear_plateau") {
    x_opt <- cf["cp"]
    y_max <- cf["a"] + cf["b"] * cf["cp"]
    return(c(x_opt = unname(x_opt), y_max = unname(y_max)))
  }

  stop("optimum_dose() only supports 'quadratic' and 'linear_plateau' models.")
}
