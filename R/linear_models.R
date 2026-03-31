# ============================================================
# R/linear_models.R
# Linear and mixed-effects model fitting with S3 class agriLM
# ============================================================

#' Fit a linear or mixed-effects model for agricultural trials
#'
#' A wrapper around [stats::lm()] and [lme4::lmer()] that returns an `agriLM`
#' object with consistent `print`, `summary`, `plot`, `coef`, `fitted`,
#' `residuals`, and `predict` S3 methods.
#'
#' @param data A data frame or `agriData` object.
#' @param formula A model formula as a character string or formula object.
#'   Example: `"yield ~ treatment + block"`.
#' @param random Optional character string specifying the random-effects term
#'   in `lme4` syntax, e.g. `"(1|block)"` or `"(1|block) + (1|location)"`.
#'   When supplied `lme4::lmer()` is used; otherwise `stats::lm()`.
#' @param weights Optional numeric vector of observation weights passed to
#'   `lm()` or `lmer()`.
#' @param ... Additional arguments forwarded to `lm()` or `lmer()`.
#'
#' @return An object of class `"agriLM"` (a named list) containing:
#' \describe{
#'   \item{fit}{The underlying `lm` or `lmerMod` object.}
#'   \item{engine}{Character: `"lm"` or `"lmer"`.}
#'   \item{formula}{The fixed-effects formula.}
#'   \item{random}{The random-effects term (or `NULL`).}
#'   \item{data}{The data used for fitting.}
#'   \item{call}{The matched call.}
#' }
#'
#' @examples
#' \donttest{
#' wheat_trial <- load_example_data("wheat_trial")
#' # Ordinary least squares
#' m1 <- fit_linear(wheat_trial, "yield ~ nitrogen + phosphorus")
#'
#' # Mixed model with block as random effect
#' m2 <- fit_linear(wheat_trial,
#'                  "yield ~ nitrogen + phosphorus",
#'                  random = "(1|block)")
#' summary(m2)
#' plot(m2, type = "residuals")
#' }
#'
#' @export
fit_linear <- function(data, formula, random = NULL, weights = NULL, ...) {
  formula <- if (is.character(formula)) as.formula(formula) else formula
  stopifnot(inherits(formula, "formula"))

  if (is.null(random)) {
    fit    <- lm(formula, data = data, weights = weights, ...)
    engine <- "lm"
  } else {
    fixed_str  <- deparse(formula)
    full_form  <- as.formula(paste(fixed_str, "+", random))
    fit    <- lme4::lmer(full_form, data = data, weights = weights, ...)
    engine <- "lmer"
  }

  structure(
    list(
      fit     = fit,
      engine  = engine,
      formula = formula,
      random  = random,
      data    = data,
      call    = match.call()
    ),
    class = "agriLM"
  )
}


# ---- S3 methods -------------------------------------------------------

#' @export
print.agriLM <- function(x, ...) {
  cat("==============================\n")
  cat(" agriReg: Linear Model (agriLM)\n")
  cat("==============================\n")
  cat("Engine  :", x$engine, "\n")
  cat("Formula :", deparse(x$formula), "\n")
  if (!is.null(x$random))
    cat("Random  :", x$random, "\n")
  cat("\nCoefficients:\n")
  cf <- coef(x)
  print(cf)
  gf <- gof_stats(x)
  cat(sprintf("\nR2: %.4f  |  Adj-R2: %.4f  |  RMSE: %.4f\n",
              gf$R2, gf$adj_R2, gf$RMSE))
  invisible(x)
}


#' @export
summary.agriLM <- function(object, ...) {
  cat("==============================\n")
  cat(" agriReg: Linear Model Summary\n")
  cat("==============================\n")
  cat("Engine :", object$engine, "\n\n")
  if (object$engine == "lmer") {
    # Avoid lme4's print.summary.merMod and print.VarCorr.merMod which both
    # call reformulas::format_sdvar -> rlang::%||%,  unavailable in the
    # isolated R CMD check subprocess.  Print components manually instead.
    cat("Formula:", deparse(object$formula), "\n")
    if (!is.null(object$random))
      cat("Random :", object$random, "\n")
    cat("\nFixed effects:\n")
    print(lme4::fixef(object$fit))
    cat("\nRandom effects (variance components):\n")
    # as.data.frame(VarCorr()) never calls reformulas
    vc_df <- as.data.frame(lme4::VarCorr(object$fit))
    if (nrow(vc_df) > 0) {
      vc_df$sdcor <- round(vc_df$sdcor, 4)
      vc_df$vcov  <- round(vc_df$vcov,  6)
      print(vc_df[, c("grp", "var1", "vcov", "sdcor")], row.names = FALSE)
    }
    grp_names <- unique(vc_df$grp)
    cat("\nNumber of obs:", nobs(object$fit),
        "| Groups:", paste(grp_names, collapse = ", "), "\n")
  } else {
    print(summary(object$fit))
  }
  cat("\n--- Goodness-of-fit ---\n")
  gf <- gof_stats(object)
  cat(sprintf("R2       : %.4f\n", gf$R2))
  cat(sprintf("Adj-R2   : %.4f\n", gf$adj_R2))
  cat(sprintf("RMSE     : %.4f\n", gf$RMSE))
  cat(sprintf("MAE      : %.4f\n", gf$MAE))
  cat(sprintf("AIC      : %.2f\n", gf$AIC))
  cat(sprintf("BIC      : %.2f\n", gf$BIC))
  invisible(object)
}


#' @export
coef.agriLM <- function(object, ...) {
  if (object$engine == "lmer") lme4::fixef(object$fit)
  else coef(object$fit)
}


#' @export
residuals.agriLM <- function(object, ...) residuals(object$fit, ...)


#' @export
fitted.agriLM <- function(object, ...) fitted(object$fit, ...)


#' @export
predict.agriLM <- function(object, newdata = NULL, ...) {
  predict(object$fit, newdata = newdata, ...)
}


#' Plot diagnostics for an agriLM model
#'
#' @param x An `agriLM` object.
#' @param type One of `"fit"` (observed vs fitted), `"residuals"` (residuals
#'   vs fitted), `"qq"` (normal Q-Q), or `"scale"` (sqrt(|residuals|) vs
#'   fitted). Default `"fit"`.
#' @param ... Ignored.
#'
#' @return A `ggplot` object (printed invisibly).
#'
#' @export
plot.agriLM <- function(x, type = c("fit", "residuals", "qq", "scale"), ...) {
  type <- match.arg(type)

  yname <- all.vars(x$formula)[1]
  obs   <- fitted(x) + residuals(x)
  fts   <- fitted(x)
  res   <- residuals(x)

  df_plot <- data.frame(obs = obs, fitted = fts, residual = res)

  p <- switch(type,
    fit = {
      lim <- range(c(obs, fts))
      ggplot2::ggplot(df_plot, ggplot2::aes(x = fitted, y = obs)) +
        ggplot2::geom_point(alpha = 0.65, colour = "#1D9E75", size = 2) +
        ggplot2::geom_abline(slope = 1, intercept = 0,
                             linetype = "dashed", colour = "#5F5E5A") +
        ggplot2::labs(x = "Fitted values", y = "Observed values",
                      title = "Observed vs Fitted",
                      subtitle = paste("Engine:", x$engine)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.subtitle = ggplot2::element_text(size = 10))
    },
    residuals = {
      ggplot2::ggplot(df_plot, ggplot2::aes(x = fitted, y = residual)) +
        ggplot2::geom_point(alpha = 0.65, colour = "#378ADD", size = 2) +
        ggplot2::geom_hline(yintercept = 0,
                            linetype = "dashed", colour = "#5F5E5A") +
        ggplot2::geom_smooth(method = "loess", se = FALSE,
                             colour = "#D85A30", linewidth = 0.8) +
        ggplot2::labs(x = "Fitted values", y = "Residuals",
                      title = "Residuals vs Fitted") +
        ggplot2::theme_minimal()
    },
    qq = {
      ggplot2::ggplot(df_plot, ggplot2::aes(sample = residual)) +
        ggplot2::stat_qq(colour = "#7F77DD", alpha = 0.75) +
        ggplot2::stat_qq_line(colour = "#5F5E5A", linetype = "dashed") +
        ggplot2::labs(title = "Normal Q-Q",
                      x = "Theoretical quantiles",
                      y = "Sample quantiles") +
        ggplot2::theme_minimal()
    },
    scale = {
      df_plot$sqrt_abs_res <- sqrt(abs(res))
      ggplot2::ggplot(df_plot, ggplot2::aes(x = fitted, y = sqrt_abs_res)) +
        ggplot2::geom_point(alpha = 0.65, colour = "#EF9F27", size = 2) +
        ggplot2::geom_smooth(method = "loess", se = FALSE,
                             colour = "#D85A30", linewidth = 0.8) +
        ggplot2::labs(x = "Fitted values",
                      y = expression(sqrt("|Residuals|")),
                      title = "Scale-Location") +
        ggplot2::theme_minimal()
    }
  )

  print(p)
  invisible(p)
}


#' Fit a sequence of polynomial linear models and pick the best
#'
#' Convenience function for testing linear, quadratic, and cubic fits of a
#' single continuous predictor and selecting the best by AIC.
#'
#' @param data A data frame.
#' @param x_col Predictor column name.
#' @param y_col Response column name.
#' @param max_degree Maximum polynomial degree to test (default `3`).
#'
#' @return An `agriLM` object for the best-fitting model. A comparison table
#'   is printed as a side-effect.
#'
#' @examples
#' \donttest{
#' wheat_trial <- load_example_data("wheat_trial")
#' best <- fit_polynomial(wheat_trial, x_col = "nitrogen", y_col = "yield")
#' plot(best)
#' }
#'
#' @export
fit_polynomial <- function(data, x_col, y_col, max_degree = 3) {
  stopifnot(x_col %in% names(data), y_col %in% names(data))
  results <- vector("list", max_degree)

  for (d in seq_len(max_degree)) {
    if (d == 1) {
      frm <- sprintf("%s ~ %s", y_col, x_col)
    } else {
      terms_str <- paste(
        sapply(seq_len(d), function(i) sprintf("I(%s^%d)", x_col, i)),
        collapse = " + "
      )
      frm <- sprintf("%s ~ %s", y_col, terms_str)
    }
    results[[d]] <- fit_linear(data, frm)
  }

  aics   <- sapply(results, function(m) AIC(m$fit))
  best_i <- which.min(aics)

  cmp <- data.frame(
    degree = seq_len(max_degree),
    AIC    = round(aics, 2),
    best   = seq_len(max_degree) == best_i
  )
  message("Polynomial model comparison:")
  message(paste(capture.output(print(cmp)), collapse = "\n"))
  message(sprintf("Best: degree %d", best_i))

  results[[best_i]]
}
