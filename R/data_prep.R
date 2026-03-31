# ============================================================
# R/data_prep.R
# Data cleaning, validation, and transformation utilities
# ============================================================

#' Clean and validate agricultural field-trial data
#'
#' Removes rows with missing yield values, coerces the yield column to
#' numeric, optionally flags IQR-based outliers, and returns an `agriData`
#' object with a concise summary.
#'
#' @param df A `data.frame` containing field trial records.
#' @param yield_col Character. Name of the column that holds the primary
#'   response variable (e.g. `"yield"`, `"biomass"`). Default `"yield"`.
#' @param flag_outliers Logical. When `TRUE` (default), a logical column
#'   `.outlier` is appended: `TRUE` marks observations that fall more than
#'   1.5 x IQR below Q1 or above Q3.
#' @param na_action One of `"remove"` (default) or `"warn"`. `"remove"` drops
#'   rows with `NA` in `yield_col`; `"warn"` keeps them but issues a warning.
#'
#' @return A `data.frame` with additional class `"agriData"`. Attributes
#'   `n_removed` (rows dropped) and `n_flagged` (outliers flagged) are
#'   attached.
#'
#' @examples
#' df <- data.frame(
#'   yield = c(3.1, 4.2, NA, 8.9, 3.8, 100),
#'   block = c("A", "A", "B", "B", "C", "C")
#' )
#' clean_agri_data(df, yield_col = "yield")
#'
#' @export
clean_agri_data <- function(df,
                             yield_col     = "yield",
                             flag_outliers = TRUE,
                             na_action     = c("remove", "warn")) {
  na_action <- match.arg(na_action)
  stopifnot(is.data.frame(df))
  if (!yield_col %in% names(df))
    stop(sprintf("Column '%s' not found in data frame.", yield_col))

  n_orig <- nrow(df)

  # Handle NAs
  na_idx <- is.na(df[[yield_col]])
  if (any(na_idx)) {
    if (na_action == "remove") {
      df <- df[!na_idx, ]
      message(sprintf("Removed %d row(s) with NA in '%s'.",
                      sum(na_idx), yield_col))
    } else {
      warning(sprintf("%d NA(s) in '%s' retained.", sum(na_idx), yield_col))
    }
  }

  # Coerce to numeric
  df[[yield_col]] <- suppressWarnings(as.numeric(df[[yield_col]]))
  still_na <- sum(is.na(df[[yield_col]]))
  if (still_na > 0)
    warning(sprintf("%d value(s) could not be coerced to numeric.", still_na))

  n_removed <- n_orig - nrow(df)

  # Outlier flagging
  n_flagged <- 0L
  if (flag_outliers) {
    vals <- df[[yield_col]]
    q    <- quantile(vals, c(0.25, 0.75), na.rm = TRUE)
    iqr  <- q[2] - q[1]
    lo   <- q[1] - 1.5 * iqr
    hi   <- q[2] + 1.5 * iqr
    df$.outlier <- !is.na(vals) & (vals < lo | vals > hi)
    n_flagged   <- sum(df$.outlier, na.rm = TRUE)
    if (n_flagged > 0)
      message(sprintf("%d potential outlier(s) flagged (IQR method).", n_flagged))
  }

  structure(
    df,
    class      = c("agriData", "data.frame"),
    yield_col  = yield_col,
    n_removed  = n_removed,
    n_flagged  = n_flagged
  )
}


#' @export
print.agriData <- function(x, ...) {
  yc <- attr(x, "yield_col")
  cat("agriData object\n")
  cat(sprintf("  Rows      : %d\n", nrow(x)))
  cat(sprintf("  Columns   : %d\n", ncol(x)))
  cat(sprintf("  Yield col : %s\n", yc))
  if (!is.null(attr(x, "n_removed")))
    cat(sprintf("  NA removed: %d\n", attr(x, "n_removed")))
  if (".outlier" %in% names(x))
    cat(sprintf("  Outliers  : %d flagged\n", sum(x$.outlier, na.rm = TRUE)))
  cat("\nFirst 6 rows:\n")
  print(head(as.data.frame(x)))
  invisible(x)
}


#' @export
summary.agriData <- function(object, ...) {
  yc  <- attr(object, "yield_col")
  val <- object[[yc]]
  cat(sprintf("agriData summary -- response: '%s'\n\n", yc))
  print(summary(val))
  if (".outlier" %in% names(object)) {
    cat(sprintf("\nOutliers flagged: %d / %d\n",
                sum(object$.outlier, na.rm = TRUE), nrow(object)))
  }
  invisible(object)
}


#' Normalise yield values within groups
#'
#' Z-score or min-max normalises a numeric column, optionally within groups
#' (e.g. per trial site or year).
#'
#' @param df A data frame.
#' @param yield_col Character. Column to normalise.
#' @param method `"zscore"` (default) or `"minmax"`.
#' @param group_by Character vector of grouping column names, or `NULL` for
#'   global normalisation.
#'
#' @return `df` with a new column `<yield_col>_norm`.
#'
#' @examples
#' df <- data.frame(yield = c(3, 4, 5, 6), site = c("A","A","B","B"))
#' yield_normalize(df, group_by = "site")
#'
#' @export
yield_normalize <- function(df,
                             yield_col = "yield",
                             method    = c("zscore", "minmax"),
                             group_by  = NULL) {
  method <- match.arg(method)
  stopifnot(is.data.frame(df), yield_col %in% names(df))

  norm_fn <- if (method == "zscore") {
    function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
  } else {
    function(x) (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
  }

  new_col <- paste0(yield_col, "_norm")

  if (is.null(group_by)) {
    df[[new_col]] <- norm_fn(df[[yield_col]])
  } else {
    stopifnot(all(group_by %in% names(df)))
    grp           <- interaction(df[, group_by, drop = FALSE])
    df[[new_col]] <- unsplit(lapply(split(df[[yield_col]], grp), norm_fn), grp)
  }

  message(sprintf("Normalised '%s' -> '%s' [%s].", yield_col, new_col, method))
  df
}


#' Flag outliers using multiple methods
#'
#' A standalone outlier-detection function supporting IQR, Z-score, and
#' modified Z-score (Iglewicz-Hoaglin) methods.
#'
#' @param df A data frame.
#' @param col Column name to test.
#' @param method One of `"iqr"` (default), `"zscore"`, `"modz"`.
#' @param threshold Numeric threshold: for `"iqr"` the IQR multiplier
#'   (default 1.5); for `"zscore"` the SD multiplier (default 3); for
#'   `"modz"` the modified Z-score cutoff (default 3.5).
#'
#' @return `df` with a logical column `<col>_outlier`.
#'
#' @export
outlier_flag <- function(df,
                          col,
                          method    = c("iqr", "zscore", "modz"),
                          threshold = NULL) {
  method <- match.arg(method)
  stopifnot(is.data.frame(df), col %in% names(df))
  x <- df[[col]]

  flag <- switch(method,
    iqr = {
      thr <- if (is.null(threshold)) 1.5 else threshold
      q   <- quantile(x, c(0.25, 0.75), na.rm = TRUE)
      iqr <- q[2] - q[1]
      !is.na(x) & (x < q[1] - thr * iqr | x > q[2] + thr * iqr)
    },
    zscore = {
      thr <- if (is.null(threshold)) 3 else threshold
      z   <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
      !is.na(x) & abs(z) > thr
    },
    modz = {
      thr    <- if (is.null(threshold)) 3.5 else threshold
      med    <- median(x, na.rm = TRUE)
      mad_sc <- median(abs(x - med), na.rm = TRUE) * 1.4826
      mz     <- abs(0.6745 * (x - med) / mad_sc)
      !is.na(x) & mz > thr
    }
  )

  new_col      <- paste0(col, "_outlier")
  df[[new_col]] <- flag
  message(sprintf("Method '%s': %d outlier(s) flagged in '%s'.",
                  method, sum(flag, na.rm = TRUE), col))
  df
}
