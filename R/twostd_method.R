#' Two-Standard Method (Linear Interpolation)
#'
#' This function implements a linear interpolation method for predicting a
#' control sample (ratio of 1) based on the certified values of two standards.
#'
#' @param cal_obj ([CalData])
#'   Calibration data object.
#' @param filt_samples (`character`)
#'   Sample(s) of interest to exclude from the model. Defaults to an empty
#'   string.
#'
#' @return A [tibble::tibble] of results for the control sample.
#'
#' @export
twostd_method <- function(cal_obj, filt_samples = defaults$FILT_SAMPLES) {
  stopifnot(inherits(cal_obj, "CalData"))

  cert_data <- cal_obj$get_data()$cert_data
  cal_mats <- cal_obj$get_mats()

  stopifnot(length(setdiff(cert_data$sample_id, filt_samples)) == 2)

  # Combining certification data with cleaned data.
  cal_data <- cert_data %>%
    dplyr::filter_out(sample_id %in% filt_samples) %>%
    dplyr::mutate(sample_id = forcats::fct_drop(sample_id))

  r_subs <- purrr::map(cal_data$sample_id, \(samp) {
    which(rownames(cal_mats$ratio_mc) == samp)
  }) %>%
    purrr::list_c()
  c_subs <- rownames(cal_mats$amount_sigma) %notin% filt_samples

  ratio_mc <- cal_mats$ratio_mc[r_subs, ]
  amount_mc <- mvtnorm::rmvnorm(
    ncol(ratio_mc),
    mean = cal_data$c_cert,
    sigma = cal_mats$amount_sigma[c_subs, c_subs]
  )

  # Extracting portions of MC samples for each standard.
  ratio_splits <- split.data.frame(ratio_mc, rownames(ratio_mc))
  r1 <- t(ratio_splits[[1]])
  r2 <- t(ratio_splits[[2]])
  c1 <- amount_mc[, 1]
  c2 <- amount_mc[, 2]

  # Linear interpolation formula for predicting a value of 1. Note that R
  # performs vector operations on matrices in column-major order, which is why
  # the transpose of ratios is taken above. The vector then gets recycled across
  # the columns of the matrix.
  pred_mc <- c1 + (1 - r1) * (c2 - c1) / (r2 - r1)
  pred_sigma <- robustbase::covMcd(pred_mc)$cov

  # Summarizing results.
  summ <- .gls_mean(colMeans(pred_mc), pred_sigma, rep(1, nrow(pred_sigma)))
  tibble::tibble(
    sample_id = cal_obj$get_info()$control,
    amount = summ$mu,
    uamount = sqrt(diag(summ$sigma)),
    uamount_rel = 100 * uamount / amount
  )
}
