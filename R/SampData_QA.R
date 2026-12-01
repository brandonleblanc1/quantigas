#' [R6::R6Class] for Sample Data
#'
#' Derived class for processing data from COGAS. Specifically deals with QA
#' data for unknown samples and comparing a sample's certified value to the
#' current calculation. It inherits from the [SampData] class and thus has
#' access to its public and private attributes and methods.
#'
#' @export
SampData_QA <- R6::R6Class(
  classname = "SampData_QA",
  lock_class = TRUE,
  inherit = SampData,
  public = list(
    #' @description
    #' Create a new `SampData_QA` object.
    #'
    #' @param params (`list`)
    #'   Parameters to initialize a [COGASData] object. Must also include a
    #'   `data.frame` or [tibble::tibble] named `cert_data` containing the
    #'   following columns:
    #'
    #'   * sample_id (`character`): sample ids
    #'   * c_cert (`numeric`): certified amount fractions
    #'   * uc_cert (`numeric`): uncertainties associated with the amount
    #'   fractions
    #'
    #' @return A new `SampData_QA` object.
    initialize = function(params) {
      # Expected columns to check `cert_data` against.
      expected_cols <- c(
        sample_id = "character",
        c_cert = "numeric",
        uc_cert = "numeric"
      )

      # Validating inputs.
      stopifnot(
        length(params) > 0,
        "cert_data" %in% names(params),
        is.data.frame(params$cert_data),
        purrr::imap_lgl(params$cert_data, \(col, name) {
          name %in% names(expected_cols) && class(col) == expected_cols[[name]]
        })
      )

      private$cert_data <- params$cert_data %>%
        dplyr::relocate(tidyselect::all_of(names(expected_cols))) %>%
        dplyr::arrange(c_cert) %>%
        dplyr::mutate(
          sample_id = forcats::as_factor(stringr::str_to_upper(sample_id))
        )

      super$initialize(params[names(params) != "cert_data"])
    },

    #' @description
    #' Print useful information about the state of the object.
    #'
    #' @return The calling object invisibly.
    print = function() {
      super$print()

      cat(
        "<SampData_QA>\n",
        "  Private Attributes:\n",
        "    certification data: tbl_df [",
        paste0(dim(private$cert_data), collapse = " x "),
        "    qa results plot: ",
        ifelse(is.null(private$qa_results_plot), "NULL\n", "ggplot\n"),
        "]\n",
        sep = ""
      )

      invisible(self)
    },

    #' @description
    #' Calculate amount fractions and uncertainties for unknown samples, and
    #' additionally calculate differences between the certified amount
    #' fractions and the current calculations. The parameters needed in the
    #' call to
    #' [`SampData$calc_amounts()`](SampData#method-SampData-calc_amounts) must
    #' be passed through `...`.
    #'
    #' @param ... Additional named arguments.
    #'
    #' @return The calling object invisibly.
    calc_amounts = function(...) {
      super$calc_amounts(...)

      private$amounts <- private$amounts %>%
        dplyr::left_join(private$cert_data, by = "sample_id") %>%
        dplyr::mutate(
          diff = amount - c_cert,
          udiff = sqrt(uamount^2 + uc_cert^2),
          percent_diff = 100 * diff / c_cert,
          zscore = diff / udiff
        )

      invisible(self)
    },

    #' @description
    #' Generate useful diagnostic plots for the current analysis.
    #'
    #' @param units (`character(1)`)
    #'   Units to use for the y-axis label. Defaults to micromole per mole.
    #' @param interactive (`logical(1)`)
    #'   Specification for interactive use with [plotly::ggplotly]. Defaults to
    #'   FALSE.
    #'
    #' @return The calling object invisibly.
    plot_data = function(
      units = defaults$UNITS,
      interactive = defaults$INTERACTIVE
    ) {
      if (!is.null(private$amounts)) {
        super$plot_data(units, interactive)

        # Plotting amount fractions and expanded uncertainties of both the
        # certified and current values.
        private$qa_results_plot <- private$amounts %>%
          tidyr::pivot_longer_spec(tibble::tribble(
            ~.name    , ~.value  , ~type       ,
            "amount"  , "amount" , "Current"   ,
            "uamount" , "uncert" , "Current"   ,
            "c_cert"  , "amount" , "Certified" ,
            "uc_cert" , "uncert" , "Certified"
          )) %>%
          dplyr::mutate(uncert = 2 * uncert) %>%
          ggplot2::ggplot(ggplot2::aes(
            x = sample_id,
            y = amount,
            shape = type
          )) +
          ggplot2::geom_pointrange(
            ggplot2::aes(ymin = amount - uncert, ymax = amount + uncert),
            size = 0.5,
            position = ggplot2::position_dodge(0.5)
          ) +
          ggplot2::scale_shape(name = NULL) +
          ggplot2::labs(x = NULL, y = paste0("Amount Fraction (", units, ")")) +
          .rich_theme(interactive)
      }

      invisible(self)
    },

    #' @description
    #' Get all private attributes that are data frames. If all attributes are
    #' not needed at the same time, it can be convenient to select a specific
    #' one from the function call, i.e. `get_data()$cleaned_data`.
    #'
    #' @return A `list` of attributes.
    get_data = function() {
      rlang::list2(!!!super$get_data(), cert_data = private$cert_data)
    },

    #' @description
    #' Get all private attributes that are plot objects. If all attributes are
    #' not needed at the same time, it can be convenient to select a specific
    #' one from the function call, i.e. `get_plots()$break_set_plot`.
    #'
    #' @return A `list` of attributes.
    get_plots = function() {
      rlang::list2(
        !!!super$get_plots(),
        qa_results_plot = private$qa_results_plot
      )
    }
  ),
  private = list(
    # [tibble::tibble] Certification data associated with analyzed samples.
    cert_data = NULL,

    # [ggplot2::ggplot] Plot of the certified and current amount fractions
    # for each sample.
    qa_results_plot = NULL
  )
)
