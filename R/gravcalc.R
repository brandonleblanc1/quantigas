#' Calculate Gravimetric Results
#'
#' This function calculates differences between cylinders and a control sample
#' for gravimetric weighings when preparing PSMs. This may be made into a
#' separate [R6::R6Class] or [ModelBuilder] subclass in the future.
#'
#' @param filepath (`character(1)`)
#'   Path to the data file.
#' @param control (`character(1)`)
#'   Name of the control sample throughout the data file.
#' @param ... Additional arguments to initialize a [COGASData] object.
#'
#' @returns A [tibble::tibble] of results for the sample cylinders.
#'
#' @export
gravcalc <- function(filepath, control, ...) {
  mass_obj <- COGASData$new(list(
    filepath = filepath,
    instrument = "KRISS_BAL",
    compound = NA,
    control = control,
    ...
  ))

  # Computing differences instead of ratios.
  diff_mc <- mass_obj$get_mats()$response_mc - mass_obj$get_mats()$control_mc

  cleaned_data <- mass_obj$get_data()$raw_data %>%
    dplyr::mutate(
      diff = response - control,
      udiff = apply(diff_mc, 1, robustbase::Qn)
    ) %>%
    dplyr::select(!tidyselect::matches("(response|control|ratio)$")) %>%
    dplyr::filter_out(dplyr::when_any(
      sample_id == control,
      control_set == 0
    )) %>%
    dplyr::mutate(dplyr::across(
      tidyselect::where(is.factor),
      forcats::fct_drop
    )) %>%
    dplyr::arrange(sample_id, sample_set)

  diff_sigma <- robustbase::covMcd(t(diff_mc[cleaned_data$sample_set, ]))$cov

  # Summarizing results.
  summ <- .gls_mean(
    cleaned_data$diff,
    diff_sigma,
    1 * outer(cleaned_data$sample_id, levels(cleaned_data$sample_id))
  )
  tibble::tibble(
    sample_id = cleaned_data$sample_id,
    diff = summ$mu,
    udiff = sqrt(diag(summ$sigma))
  )
}
