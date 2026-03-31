# ============================================================
# R/diagnostics.R
# Model comparison, goodness-of-fit, and residual diagnostics
# ============================================================

#' Compare multiple agriReg models side by side
#'
#' Computes AIC, BIC, RMSE, MAE, and R² for a collection of `agriLM`,
#' `agriNLS`, or `agriDRC` objects and returns them in a tidy data frame
#' ranked by AIC.
#'
#' @param ... Named model objects. Names are used as row identifiers. If
#'   unnamed, models are labelled `model1`, `model2`, …
#'
#' @return A `data.frame` with columns `model`, `engine`, `n_par`, `AIC`,
#'   `BIC`, `RMSE`, `MAE`, `R2`, and `delta_AIC` (difference from best).
#'
#' @examples
#' \donttest{
#' dat <- data.frame(
#'   nitrogen = rep(c(0, 40, 80, 120, 160), each = 8),
#'   yield    = c(2.1, 2.8, 3.6, 4.1, 4.3,
#'                2.0, 2.9, 3.5, 4.2, 4.4,
#'                2.2, 2.7, 3.7, 4.0, 4.5,
#'                2.1, 3.0, 3.4, 4.3, 4.2,
#'                2.3, 2.8, 3.6, 4.1, 4.3,
#'                2.0, 2.9, 3.5, 4.2, 4.4,
#'                2.2, 2.7, 3.7, 4.0, 4.5,
#'                2.1, 3.0, 3.4, 4.3, 4.2)
#' )
#' m1 <- fit_linear(dat, "yield ~ nitrogen")
#' m2 <- fit_nonlinear(dat, "nitrogen", "yield", "quadratic")
#' compare_models(linear = m1, quadratic = m2)
#' }
#'
#' @export
compare_models <- function(...) {
  models <- list(...)
  if (is.null(names(models)) || any(names(models) == ""))
    names(models) <- paste0("model", seq_along(models))

  rows <- lapply(names(models), function(nm) {
    m   <- models[[nm]]
    gf  <- gof_stats(m)
    fit <- if (inherits(m, c("agriLM", "agriNLS"))) m$fit else
           if (inherits(m, "agriDRC")) m$fit else m

    eng <- if (inherits(m, "agriLM")) m$engine else
           if (inherits(m, "agriNLS")) m$model else
           if (inherits(m, "agriDRC")) m$fct else "?"

    data.frame(
      model     = nm,
      engine    = eng,
      n_par     = tryCatch(length(coef(fit)), error = function(e) NA_integer_),
      AIC       = round(gf$AIC,  3),
      BIC       = round(gf$BIC,  3),
      RMSE      = round(gf$RMSE, 4),
      MAE       = round(gf$MAE,  4),
      R2        = round(gf$R2,   4),
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  out <- out[order(out$AIC), ]
  out$delta_AIC <- round(out$AIC - min(out$AIC), 3)
  rownames(out) <- NULL

  message("Models ranked by AIC (lower = better fit).")
  out
}


#' Compute goodness-of-fit statistics for a model
#'
#' Extracts R², adjusted-R², RMSE, MAE, AIC, and BIC from an `agriLM`,
#' `agriNLS`, or `agriDRC` object (or any object with `fitted()`,
#' `residuals()`, and `AIC()` methods).
#'
#' @param model An `agriLM`, `agriNLS`, `agriDRC`, or compatible model object.
#'
#' @return A named list with elements `R2`, `adj_R2`, `RMSE`, `MAE`,
#'   `AIC`, and `BIC`.
#'
#' @export
gof_stats <- function(model) {
  # Unwrap agriReg wrappers
  fit <- if (inherits(model, c("agriLM", "agriNLS", "agriDRC"))) model$fit
         else model

  obs <- fitted(fit) + residuals(fit)
  prd <- fitted(fit)
  n   <- length(obs)
  p   <- tryCatch(length(coef(fit)), error = function(e) 1L)

  ss_res <- sum((obs - prd)^2, na.rm = TRUE)
  ss_tot <- sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE)

  r2     <- 1 - ss_res / ss_tot
  adj_r2 <- if (n > p + 1) 1 - (1 - r2) * (n - 1) / (n - p - 1) else NA_real_
  rmse   <- sqrt(ss_res / n)
  mae    <- mean(abs(obs - prd), na.rm = TRUE)
  aic    <- tryCatch(AIC(fit), error = function(e) NA_real_)
  bic_v  <- tryCatch(BIC(fit), error = function(e) NA_real_)

  list(R2 = r2, adj_R2 = adj_r2, RMSE = rmse, MAE = mae,
       AIC = aic, BIC = bic_v)
}


#' Comprehensive model summary with fit statistics
#'
#' Prints a formatted block with coefficient table, goodness-of-fit
#' statistics, and (for `agriLM`) an ANOVA table.
#'
#' @param model An `agriLM` or `agriNLS` object.
#' @param anova Logical. Include ANOVA table for `agriLM` models (default `TRUE`).
#'
#' @return Invisibly returns the model object (called for its side effect of
#'   printing a formatted summary block containing coefficients,
#'   goodness-of-fit statistics, and, for `agriLM` models fitted with
#'   `engine = "lm"`, an ANOVA table).
#'
#' @export
model_summary <- function(model, anova = TRUE) {
  UseMethod("model_summary")
}

#' @export
model_summary.agriLM <- function(model, anova = TRUE) {
  summary(model)
  if (anova && model$engine == "lm") {
    cat("\n--- ANOVA table ---\n")
    print(anova(model$fit))
  }
  invisible(model)
}

#' @export
model_summary.agriNLS <- function(model, anova = TRUE) {
  summary(model)
  invisible(model)
}

#' @export
model_summary.default <- function(model, anova = TRUE) {
  print(summary(model))
  invisible(model)
}


#' Residual diagnostic plot panel
#'
#' Generates a 2×2 panel of residual diagnostics: residuals vs fitted,
#' normal Q-Q, scale-location, and a histogram of residuals.
#'
#' @param model An `agriLM` or `agriNLS` object.
#' @param ncol Integer. Number of plot columns (default `2`).
#'
#' @return Invisibly returns the list of four `ggplot` objects.
#'
#' @export
residual_check <- function(model, ncol = 2) {
  fit <- if (inherits(model, c("agriLM", "agriNLS"))) model$fit else model
  res <- residuals(fit)
  fts <- fitted(fit)

  df  <- data.frame(fitted = fts, residual = res,
                    sqrt_abs = sqrt(abs(res)))

  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = fitted, y = residual)) +
    ggplot2::geom_point(colour = "#378ADD", alpha = 0.7, size = 1.8) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed",
                        colour = "#5F5E5A") +
    ggplot2::geom_smooth(method = "loess", se = FALSE,
                         colour = "#D85A30", linewidth = 0.8) +
    ggplot2::labs(title = "Residuals vs Fitted",
                  x = "Fitted", y = "Residuals") +
    ggplot2::theme_minimal()

  p2 <- ggplot2::ggplot(df, ggplot2::aes(sample = residual)) +
    ggplot2::stat_qq(colour = "#7F77DD", alpha = 0.8) +
    ggplot2::stat_qq_line(linetype = "dashed", colour = "#5F5E5A") +
    ggplot2::labs(title = "Normal Q-Q",
                  x = "Theoretical", y = "Sample") +
    ggplot2::theme_minimal()

  p3 <- ggplot2::ggplot(df, ggplot2::aes(x = fitted, y = sqrt_abs)) +
    ggplot2::geom_point(colour = "#EF9F27", alpha = 0.7, size = 1.8) +
    ggplot2::geom_smooth(method = "loess", se = FALSE,
                         colour = "#D85A30", linewidth = 0.8) +
    ggplot2::labs(title = "Scale-Location",
                  x = "Fitted",
                  y = expression(sqrt("|Residuals|"))) +
    ggplot2::theme_minimal()

  p4 <- ggplot2::ggplot(df, ggplot2::aes(x = residual)) +
    ggplot2::geom_histogram(fill = "#1D9E75", colour = "white",
                            bins = min(30, max(10, nrow(df) %/% 5))) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        colour = "#5F5E5A") +
    ggplot2::labs(title = "Residual histogram",
                  x = "Residuals", y = "Count") +
    ggplot2::theme_minimal()

  # Combine with patchwork if available, otherwise print sequentially
  plots <- list(p1, p2, p3, p4)
  if (requireNamespace("patchwork", quietly = TRUE)) {
    print(patchwork::wrap_plots(plots, ncol = ncol))
  } else {
    old_par <- graphics::par(no.readonly = TRUE)
    for (pl in plots) print(pl)
  }
  invisible(plots)
}


#' A convenience wrapper for ggplot2 visualisation of model fit
#'
#' Dispatches to `plot.agriLM`, `plot.agriNLS`, or `plot.agriDRC` depending
#' on model class. Useful in pipeline contexts.
#'
#' @param model An `agriLM`, `agriNLS`, or `agriDRC` object.
#' @param ... Arguments passed to the underlying plot method.
#'
#' @return A `ggplot` object, returned invisibly. Called primarily for the
#'   side effect of printing the plot. The exact structure of the returned
#'   object depends on the class of `model`: `plot.agriLM`, `plot.agriNLS`,
#'   or `plot.agriDRC` is dispatched accordingly.
#'
#' @export
plot_fit <- function(model, ...) {
  plot(model, ...)
}
