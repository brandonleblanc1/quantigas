#' [R6::R6Class] for Model Building
#'
#' Derived class for modelling GSMG measurement data. Specifically deals with
#' building an error-in-variables model using polynomials for the analysis
#' function. It inherits from the [ModelBuilder] class and thus has access to
#' its public and private attributes and methods.
#'
#' @export
PolyModel <- R6::R6Class(
  classname = "PolyModel",
  lock_class = TRUE,
  inherit = ModelBuilder,
  public = list(
    #' @description
    #' Print useful information about the state of the object.
    #'
    #' @return The calling object invisibly.
    print = function() {
      super$print()

      cat(
        "<PolyModel>\n",
        "  Private Attributes:\n",
        "    parameter mc samples: matrix [",
        paste0(dim(private$p_mc), collapse = " x "),
        "]\n",
        "    parameter covariance: matrix [",
        paste0(dim(private$p_sigma), collapse = " x "),
        "]\n",
        "    simulation summary: tbl_df [",
        paste0(dim(private$sim_summ), collapse = " x "),
        "]\n",
        "    ratio residuals plot: ",
        ifelse(is.null(private$r_resid_plot), "NULL\n", "ggplot\n"),
        "    amount residuals plot: ",
        ifelse(is.null(private$c_resid_plot), "NULL\n", "ggplot\n"),
        "    ratio mc residuals plot: ",
        ifelse(is.null(private$r_mc_plot), "NULL\n", "ggplot\n"),
        "    amount mc residuals plot: ",
        ifelse(is.null(private$c_mc_plot), "NULL\n", "ggplot\n"),
        "    parameter correlation plot: ",
        ifelse(is.null(private$p_corr_plot), "NULL\n", "ggplot\n"),
        "    analysis function plot: ",
        ifelse(is.null(private$model_plot), "NULL\n", "ggplot\n"),
        sep = ""
      )

      invisible(self)
    },

    #' @description
    #' Plot the selected model's analysis function.
    #'
    #' @param units (`character(1)`)
    #'   Units to use for the y-axis label. Defaults to micromole per mole.
    #' @param interactive (`logical(1)`)
    #'   Specification for interactive use with [plotly::ggplotly]. Defaults to
    #'   FALSE.
    #'
    #' @return The calling object invisibly.
    plot_model = function(
      units = defaults$UNITS,
      interactive = defaults$INTERACTIVE
    ) {
      if (is.null(private$selected_model)) {
        self$simulate()
      }

      model_info <- private$models %>%
        dplyr::filter(model_num == private$selected_model)

      beta <- model_info$beta[[1]]

      # Substituting coefficients into model formula for display on plot.
      model_form <- stringr::str_remove(model_info$forms, "c ~ ") %>%
        {
          if (stringr::str_starts(., "0")) {
            stringr::str_remove(., "0 \\+ ")
          } else {
            stringr::str_replace(., "1", "I") %>%
              stringr::str_split_1("\\+") %>%
              stringr::str_trim()
          }
        } %>%
        stringr::str_replace(
          "\\(r\\^([:digit:])\\)",
          "<i>r</i><sup>\\1</sup>"
        ) %>%
        purrr::imap_chr(\(form, i) {
          coef <- signif(beta[i], 5)
          if (i == 1) {
            stringr::str_replace(form, "I", as.character(coef))
          } else {
            str_coef <- if (coef > 0) "+ {coef}" else "− {-coef}"
            stringr::str_replace(form, "I", stringr::str_glue(str_coef))
          }
        }) %>%
        c("<i>c</i> =", .) %>%
        stringr::str_flatten(" ")

      # Generating text elements to display on plot.
      plot_text <- if (inherits(self, "PolyModel_CH")) {
        c(
          model_form,
          paste("<i>R</i><sup>2</sup> =", signif(model_info$r_sq)),
          paste("τ =", signif(model_info$tau)),
          if (!is.null(private$chisq_red)) {
            c(
              paste(
                "<i>Χ</i><sup>2</sup><sub>red</sub> =",
                signif(private$chisq_red, 3)
              ),
              paste("p =", signif(private$chisq_p, 2))
            )
          }
        ) %>%
          stringr::str_flatten("<br>")
      }

      # Generating points defined by the analysis function.
      r_vals <- seq(
        min(private$cal_data$r),
        max(private$cal_data$r),
        length = 1000
      )
      c_vals <- self$predict(r_vals)
      q68 <- apply(c_vals, 1, \(row) {
        quantile(row, c(0.16, 0.84), names = FALSE)
      })
      q95 <- apply(c_vals, 1, \(row) {
        quantile(row, c(0.025, 0.975), names = FALSE)
      })

      ribbon_df <- tibble::tibble(
        r = r_vals,
        c = rowMeans(c_vals),
        q68 = split(q68, col(q68)),
        q95 = split(q95, col(q95))
      ) %>%
        tidyr::unnest_wider(c(q68, q95), names_sep = "_") %>%
        tidyr::pivot_longer_spec(tibble::tribble(
          ~.name  , ~.value , ~type    ,
          "q68_1" , "lower" , "68% CI" ,
          "q68_2" , "upper" , "68% CI" ,
          "q95_1" , "lower" , "95% CI" ,
          "q95_2" , "upper" , "95% CI"
        ))

      private$model_plot <- ggplot2::ggplot(
        mapping = ggplot2::aes(x = r, y = c)
      ) +
        ggplot2::geom_ribbon(
          ggplot2::aes(ymin = lower, ymax = upper, fill = type),
          data = ribbon_df,
          alpha = 0.5
        ) +
        ggplot2::geom_line(data = ribbon_df, linetype = 2) +
        ggplot2::geom_pointrange(
          ggplot2::aes(ymin = c - uc, ymax = c + uc),
          data = private$cal_data,
          size = 0.25
        ) +
        ggplot2::geom_errorbar(
          ggplot2::aes(xmin = r - ur, xmax = r + ur),
          data = private$cal_data,
          width = 0
        ) +
        .rich_annotate(
          plot_text,
          1.05 * min(r_vals),
          0.95 * max(c_vals),
          interactive
        ) +
        ggplot2::scale_fill_manual(name = NULL, values = c("red", "skyblue")) +
        ggplot2::labs(
          x = "Ratio",
          y = paste0("Amount Fraction (", units, ")")
        ) +
        .rich_theme(interactive)

      invisible(self)
    },

    #' @description
    #' Get all private attributes containing MC samples. If all attributes are
    #' not needed at the same time, it can be convenient to select a specific
    #' one from the function call, i.e. `get_mats()$r_mc`.
    #'
    #' @return A `list` of attributes.
    get_mats = function() {
      list(p_mc = private$p_mc, p_sigma = private$p_sigma)
    },

    #' @description
    #' Get all private attributes that are data frames. If all attributes are
    #' not needed at the same time, it can be convenient to select a specific
    #' one from the function call, i.e. `get_data()$cal_data`.
    #'
    #' @return A `list` of attributes.
    get_data = function() {
      rlang::list2(!!!super$get_data(), sim_summ = private$sim_summ)
    },

    #' @description
    #' Get all private attributes that are plot objects. If all attributes are
    #' not needed at the same time, it can be convenient to select a specific
    #' one from the function call, i.e. `get_plots()$r_resid_plot`.
    #'
    #' @return A `list` of attributes.
    get_plots = function() {
      list(
        r_resid_plot = private$r_resid_plot,
        c_resid_plot = private$c_resid_plot,
        r_mc_plot = private$r_mc_plot,
        c_mc_plot = private$c_mc_plot,
        p_corr_plot = private$p_corr_plot,
        model_plot = private$model_plot
      )
    }
  ),
  private = list(
    # `matrix`: Monte Carlo samples for the optimized model parameters.
    p_mc = NULL,

    # `matrix`: Covariance matrix of parameters.
    p_sigma = NULL,

    # [tibble::tibble]: Summary of residuals from the uncertainty simulation
    # for both ratios and amount fractions.
    sim_summ = NULL,

    # [ggplot2::ggplot]: Plot of the standardized ratio residuals for each
    # candidate model.
    r_resid_plot = NULL,

    # [ggplot2::ggplot]: Plot of the standardized amount fraction residuals
    # for each candidate model.
    c_resid_plot = NULL,

    # [ggplot2::ggplot]: Plot of the ratio residuals from the uncertainty
    # simulation.
    r_mc_plot = NULL,

    # [ggplot2::ggplot]: Plot of the amount fraction residuals from the
    # uncertainty simulation.
    c_mc_plot = NULL,

    # [ggplot2::ggplot]: Plot of the correlation between parameters.
    p_corr_plot = NULL,

    # [ggplot2::ggplot]: Plot of the selected model's analysis function.
    model_plot = NULL,

    # This function builds the formulas and analysis functions for candidate
    # polynomial models up to the 3rd degree.
    build_models = function() {
      degrees <- seq(0, 3)

      # Building formulas to use in `lm()`.
      forms <- degrees %>%
        purrr::map_chr(\(num) {
          if (num == 0) "c ~ 1" else paste0("I(r^", num, ")")
        }) %>%
        purrr::accumulate(
          \(form1, form2) paste(form1, form2, sep = " + "),
          .simplify = TRUE
        )

      # Building analysis functions.
      funcs <- degrees %>%
        purrr::accumulate(c) %>%
        purrr::map_chr(\(set) {
          paste0(
            "\\(rho, beta) sum(beta * rho^c(",
            paste0(set, collapse = ", "),
            "))"
          )
        })

      tibble::tibble(
        model_num = degrees,
        forms = c("c ~ 0 + I(r^1)", forms[-1]),
        funcs = c("\\(rho, beta) sum(beta * rho^c(1))", funcs[-1])
      )
    },

    # This function generates a plot of the standardized residuals for each
    # candidate polynomial model for either the ratios or the amount fractions.
    plot_models_resid = function(plot_var = c("r", "c")) {
      plot_var <- match.arg(plot_var)
      fitted_var <- switch(plot_var, r = "rho", c = "xi")
      zscore <- paste0(plot_var, "_zscore")

      private$models %>%
        dplyr::select(model_num, tidyselect::all_of(c(fitted_var, zscore))) %>%
        tidyr::unnest_longer(!model_num) %>%
        ggplot2::ggplot(ggplot2::aes(
          x = .data[[fitted_var]],
          y = .data[[zscore]]
        )) +
        ggplot2::geom_hline(
          ggplot2::aes(yintercept = 2),
          linetype = 2,
          color = "red"
        ) +
        ggplot2::geom_hline(
          ggplot2::aes(yintercept = -2),
          linetype = 2,
          color = "red"
        ) +
        ggplot2::geom_smooth(
          method = "loess",
          formula = y ~ x,
          se = FALSE,
          linetype = 3,
          color = "black",
          alpha = 0.5
        ) +
        ggplot2::geom_point(size = 1.5, color = "black") +
        ggplot2::facet_wrap(
          ggplot2::vars(model_num),
          ncol = 2,
          scales = "free",
          labeller = "label_both"
        ) +
        ggplot2::labs(
          x = stringr::str_to_title(fitted_var),
          y = "Standardized Residual"
        ) +
        ggplot2::theme_bw()
    },

    # This function generates a plot of the selected model's MC sample
    # residuals for either the ratios or the amount fractions.
    plot_mc_resid = function(plot_var = c("r", "c"), mc_data = NULL) {
      plot_var <- match.arg(plot_var)

      tlabel <- switch(
        plot_var,
        r = "Ratio Residuals",
        c = "Amount Fraction Residuals"
      )

      resid <- paste0(plot_var, "_resid")
      uresid <- paste0(plot_var, "_uresid")

      # Getting unnested residuals for violin plots.
      violin_layer <- if (is.null(mc_data)) {
        NULL
      } else {
        mc_data %>%
          `dimnames<-`(list(levels(private$cal_data$sample_id), NULL)) %>%
          tibble::as_tibble(
            .name_repair = "unique_quiet",
            rownames = "sample_id"
          ) %>%
          tidyr::pivot_longer(tidyselect::starts_with("...")) %>%
          ggplot2::geom_violin(
            mapping = ggplot2::aes(y = value),
            quantile.linetype = 3,
            quantile.color = "grey",
            alpha = 0.8
          )
      }

      ggplot2::ggplot(
        mapping = ggplot2::aes(x = forcats::as_factor(sample_id))
      ) +
        ggplot2::geom_hline(
          ggplot2::aes(yintercept = 0),
          linetype = 2,
          color = "red",
          alpha = 0.5
        ) +
        violin_layer +
        ggplot2::geom_pointrange(
          ggplot2::aes(
            y = .data[[resid]],
            ymin = .data[[resid]] - .data[[uresid]],
            ymax = .data[[resid]] + .data[[uresid]]
          ),
          data = private$sim_summ
        ) +
        ggplot2::labs(title = tlabel, x = NULL, y = "Residual") +
        ggplot2::theme_bw()
    }
  )
)
