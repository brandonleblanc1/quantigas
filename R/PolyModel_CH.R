#' [R6::R6Class] for Model Building
#'
#' Derived class for modelling GSMG measurement data. Specifically deals with
#' building an error-in-variables model with all replicates data that includes
#' correlation within the ratios. Parameter uncertainties are obtained through
#' numerical methods. It inherits from the [PolyModel] class and thus has
#' access to its public and private attributes and methods.
#'
#' @export
PolyModel_CH <- R6::R6Class(
  classname = "PolyModel_CH",
  lock_class = TRUE,
  inherit = PolyModel,
  public = list(
    #' @description
    #' Create a new `PolyModel_CH` object.
    #'
    #' @param cal_obj ([CalData])
    #'   Calibration data object.
    #' @param filt_samples (`character`)
    #'   Sample(s) of interest to exclude from the model. Defaults to an empty
    #'   string.
    #'
    #' @return A new `PolyModel_CH` object.
    initialize = function(cal_obj, filt_samples = defaults$FILT_SAMPLES) {
      stopifnot(inherits(cal_obj, "CalData"))

      cal_data <- cal_obj$get_data()
      cal_mats <- cal_obj$get_mats()

      # Gathering ratios for samples that are being kept in the model.
      ratios <- cal_data$cleaned_data %>%
        dplyr::mutate(
          sample_id = factor(
            sample_id,
            levels = levels(cal_data$cert_data$sample_id),
            exclude = filt_samples
          ),
          row_id = seq_len(dplyr::n())
        ) %>%
        tidyr::drop_na(sample_id) %>%
        dplyr::select(sample_id, row_id, r = ratio) %>%
        dplyr::arrange(sample_id, row_id)

      S <- cal_mats$ratio_sigma[ratios$row_id, ratios$row_id]
      M <- 1 * outer(ratios$sample_id, levels(ratios$sample_id), FUN = "==")
      summ <- .gls_mean(ratios$r, S, M)

      # Combining certification data with measurement summaries, and setting
      # lower and upper bounds for rho.
      private$cal_data <- cal_data$cert_data %>%
        dplyr::mutate(
          sample_id = factor(sample_id, levels = levels(ratios$sample_id))
        ) %>%
        tidyr::drop_na(sample_id) %>%
        dplyr::mutate(
          sample_id = sample_id,
          row_id = match(sample_id, rownames(cal_mats$amount_sigma)),
          r = summ$mu,
          ur = sqrt(diag(summ$sigma)),
          rho_lb = r - 6 * ur,
          rho_ub = r + 6 * ur,
          c = c_cert,
          uc = uc_cert,
          n = colSums(M),
          .keep = "none"
        )

      private$r_sigma <- summ$sigma
      private$c_sigma <- cal_mats$amount_sigma[
        private$cal_data$row_id,
        private$cal_data$row_id
      ]

      private$n_std <- nrow(private$cal_data)
      private$nu <- max(1 / mean(cov2cor(S)) - private$n_std, 3)
      private$K <- ncol(cal_mats$ratio_mc)
    },

    #' @description
    #' Print useful information about the state of the object.
    #'
    #' @return The calling object invisibly.
    print = function() {
      super$print()

      cat(
        "<PolyModel_CH>\n",
        "  Private Attributes:\n",
        "    number standards: ",
        private$n_std,
        "\n",
        "    degrees of freedom: ",
        private$nu,
        "\n",
        "    number MC samples: ",
        private$K,
        "\n",
        "    selected model: ",
        private$selected_model,
        "\n",
        "    reduced chi squared: ",
        private$chisq_red,
        "\n",
        "    chi squared p-val: ",
        private$chisq_p,
        "\n",
        "    ratio covariances: matrix [",
        paste0(dim(private$r_sigma), collapse = " x "),
        "]\n",
        "    amount covariances: matrix [",
        paste0(dim(private$c_sigma), collapse = " x "),
        "]\n",
        sep = ""
      )

      invisible(self)
    },

    #' @description
    #' Build candidate polynomial models and run the optimization algorithm to
    #' assess their fit of the data. Residual plots are also generated. The
    #' best model typically has the smallest signed value of AIC, BIC, or both;
    #' however, the model selected for use is usually the one in which the
    #' values of AIC and BIC show their first substantial drop as model
    #' complexity increases. These statistical criteria should be taken into
    #' account in conjunction with the residual plots, which should show no
    #' discernable patterns. The resulting uncertainty implications from tau
    #' should also be considered with the desired uncertainty.
    #'
    #' @param train_models (`numeric`)
    #'   Number identifying the candidate polynomial model(s) to optimize.
    #'   Defaults to all.
    #'
    #' @return The calling object invisibly.
    train = function(train_models = defaults$TRAIN_MODELS) {
      # Setting up for parallel processing.
      future::plan(future::multisession, workers = length(model_num))

      private$models <- private$build_models() %>%
        dplyr::filter(model_num %in% train_models) %>%
        dplyr::mutate(
          # Running the optimization algorithm for each candidate model.
          opt = furrr::future_map2(forms, funcs, private$run_opt)
        ) %>%
        dplyr::rowwise() %>%
        dplyr::mutate(
          # Extracting parameters and calculating performance metrics.
          tau = exp(opt$solution[1]),
          rho = list(opt$solution[2:(private$n_std + 1)]),
          beta = list(opt$solution[-(1:(private$n_std + 1))]),
          c_control = sum(beta),
          xi = list(vapply(
            rho,
            eval(bquote(\(r) .(str2lang(funcs))(r, beta))),
            numeric(1)
          )),
          r_resid = list(private$cal_data$r - rho),
          r_zscore = list(r_resid / private$cal_data$ur),
          c_resid = list(private$cal_data$c - xi),
          c_zscore = list(c_resid / sqrt(private$cal_data$uc^2 + tau^2)),
          n_points = 2 * private$n_std,
          n_params = length(opt$solution),
          df = n_points - n_params,
          objective = opt$objective,
          aic = 2 * (n_params + objective),
          bic = log(n_points) * n_params + 2 * objective,
          rmse = sqrt(mean(c_resid^2)),
          rse = if (df > 0) {
            sqrt(sum(c_resid^2) / (df))
          } else {
            0
          },
          r_sq = 1 -
            sum(c_resid^2) /
              sum((private$cal_data$c - mean(private$cal_data$c))^2)
        ) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(
          lrt = -2 * c(0, diff(objective)),
          n_points = NULL,
          .after = objective
        )

      # Done with parallel processing.
      future::plan(future::sequential)

      # Generating plots of standardized residuals for each candidate model.
      private$r_resid_plot <- private$plot_models_resid("r")
      private$c_resid_plot <- private$plot_models_resid("c")

      invisible(self)
    },

    #' @description
    #' Perform a numerical simulation on the selected candidate model to
    #' calculate parameter uncertainty estimates for propagation to predicted
    #' values.
    #'
    #' @param model_num (`numeric(1)`)
    #'   Number identifying the candidate polynomial model to use in the
    #'   simulation. Defaults to 1.
    #'
    #' @return The calling object invisibly.
    simulate = function(model_num = defaults$MODEL_NUM) {
      private$selected_model <- model_num

      # Extracting necessary parameters from the selected model.
      model_info <- private$models %>%
        dplyr::filter(.data$model_num == private$selected_model)

      soln <- model_info$opt[[1]]$solution
      n_coef <- length(model_info$beta[[1]])
      drop_tau <- model_info$tau < 1e-6
      p_names <- c(
        "tau",
        levels(private$cal_data$sample_id),
        purrr::map_chr(seq_len(n_coef), \(i) {
          paste0("beta", i)
        })
      )

      # Estimating parameter covariances, and drawing random samples from the
      # multivariate distribution defined by the covariance matrix at the
      # solution.
      private$p_sigma <- private$eval_hess(soln, model_info$funcs, drop_tau) %>%
        `dimnames<-`(list(p_names, p_names))
      private$p_mc <- mvtnorm::rmvnorm(
        private$K,
        mean = if (drop_tau) c(0, soln[-1]) else soln,
        sigma = private$p_sigma
      ) %>%
        t()
      private$p_mc[1, ] <- if (drop_tau) 0 else exp(private$p_mc[1, ])

      rho_mc <- private$p_mc[2:(private$n_std + 1), ]
      xi_mc <- self$predict(rho_mc, FALSE)
      S_fit <- cov(t(rbind(rho_mc, xi_mc)))

      n <- 2 * private$n_std
      S <- matrix(0, nrow = n, ncol = n)
      S[1:(n / 2), 1:(n / 2)] <- private$r_sigma
      S[(n / 2 + 1):n, (n / 2 + 1):n] <- if (drop_tau) {
        private$c_sigma
      } else {
        private$c_sigma + model_info$tau^2 * diag(private$n_std)
      }

      resid <- c(model_info$r_resid[[1]], model_info$c_resid[[1]])
      S_resid <- S - S_fit
      df <- private$n_std - n_coef - (if (drop_tau) 0 else 1)
      if (df > 0) {
        gof <- .chisq(resid, S_resid, df)
        private$chisq_red <- gof$red_chisq
        private$chisq_p <- gof$p_val
      }

      # Summarizing residuals for both ratios and amounts fractions.
      private$sim_summ <- tibble::tibble(
        sample_id = private$cal_data$sample_id,
        rho = model_info$rho[[1]],
        urho = sqrt(diag(S_fit)[1:(n / 2)]),
        r_resid = resid[1:(n / 2)],
        r_uresid = sqrt(diag(S_resid)[1:(n / 2)]),
        r_zscore = r_resid / r_uresid,
        xi = model_info$xi[[1]],
        uxi = sqrt(diag(S_fit)[(n / 2 + 1):n]),
        c_resid = resid[(n / 2 + 1):n],
        c_uresid = sqrt(diag(S_resid)[(n / 2 + 1):n]),
        c_zscore = c_resid / c_uresid
      )

      # Generating summary plots of residuals and parameters.
      private$r_mc_plot <- private$plot_mc_resid("r")
      private$c_mc_plot <- private$plot_mc_resid("c")
      private$p_corr_plot <- suppressWarnings(.corr_plot(private$p_sigma))

      invisible(self)
    },

    #' @description
    #' Predict unknowns utilizing the results obtained from
    #' [`simulate()`](#method-simulate). MC samples are returned and must be
    #' summarized by the caller.
    #'
    #' @param data (NULL | `numeric` | `matrix`)
    #'   Behavior will change based on the value provided:
    #'
    #'   * NULL: will calculate the value for a control sample by taking the
    #'   sums of each set of coefficients. Returns a vector.
    #'   * vector: will calculate the outer product of the vector with the
    #'   coefficients for each power of r. Returns a matrix.
    #'   * matrix: will calculate the product of each element of the matrix
    #'   with the corresponding coefficients for each power of r. Returns a
    #'   matrix.
    #' @param use_tau (`logical(1)`)
    #'   Whether or not to use tau in calculations. Defaults to TRUE. Should
    #'   almost always stay with default; implemented for uncertainty estimates
    #'   of in-sample predictions.
    #'
    #' @return A `vector` or `matrix` with the calculated MC samples.
    predict = function(data = defaults$DATA, use_tau = defaults$USE_TAU) {
      if (is.null(private$p_mc)) {
        self$simulate()
      }

      beta_mc <- private$p_mc[-(1:(private$n_std + 1)), , drop = FALSE]

      if (is.null(data)) {
        # Control sample is a ratio of 1, so just taking the sums of
        # coefficients.
        colSums(beta_mc) + stats::rnorm(private$K, sd = private$p_mc[1, ])
      } else {
        # Extracting the powers of r from the analysis function.
        powers <- eval(str2lang(stringr::str_extract(
          private$models$funcs[
            private$models$model_num == private$selected_model
          ],
          "c\\(.+\\)(?=\\))"
        )))

        purrr::imap(powers, \(pow, i) {
          if (is.matrix(data)) {
            sweep(data^pow, 2, beta_mc[i, ], FUN = "*")
          } else {
            tcrossprod(data^pow, beta_mc[i, ])
          }
        }) %>%
          purrr::reduce(`+`) %>%
          {
            if (use_tau) {
              . +
                matrix(
                  stats::rnorm(nrow(.) * private$K, sd = private$p_mc[1, ]),
                  ncol = private$K,
                  byrow = TRUE
                )
            } else {
              .
            }
          }
      }
    },

    #' @description
    #' Get all private attributes containing MC samples. If all attributes are
    #' not needed at the same time, it can be convenient to select a specific
    #' one from the function call, i.e. `get_mats()$r_mc`.
    #'
    #' @return A `list` of attributes.
    get_mats = function() {
      rlang::list2(
        !!!super$get_mats(),
        r_sigma = private$r_sigma,
        c_sigma = private$c_sigma
      )
    }
  ),
  private = list(
    # `numeric(1)`: Number of calibration standards.
    n_std = NULL,

    # `numeric(1)`: Degrees of freedom.
    nu = NULL,

    # `numeric(1)`: Number of MC samples to use.
    K = NULL,

    # `numeric(1)`: Number identifying the model selected in the uncertainty
    # simulation.
    selected_model = NULL,

    # `numeric(1)`: Reduced chi-square statistic.
    chisq_red = NULL,

    # `numeric(1)`: P-value for the chi-square statistic.
    chisq_p = NULL,

    # `matrix`: Covariance matrix of ratios.
    r_sigma = NULL,

    # `matrix`: Covariance matrix for certified amount fractions.
    c_sigma = NULL,

    # This function serves as the objective during optimization and represents
    # the likelihood of observing the data given the measurement model, the
    # calibration relationship, and the values of the model's adjustable
    # parameters.
    objective = function(theta, func, x, y) {
      # Extracting parameters from `theta`. `rho` is the true ratio means,
      # `tau` is the dark uncertainty lurking in the standards, and `beta` is
      # the polynomial coefficients.
      tau <- exp(theta[1])
      rho <- theta[2:(private$n_std + 1)]
      beta <- theta[-(1:(private$n_std + 1))]

      # Likelihood of observing the replicate ratios.
      loglik_r <- mvtnorm::dmvt(
        x - rho,
        sigma = private$r_sigma * (private$nu - 2) / private$nu,
        df = private$nu,
        checkSymmetry = FALSE
      )

      # Likelihood of observing the certified amount fractions.
      loglik_c <- mvtnorm::dmvnorm(
        y - vapply(rho, \(r) func(r, beta), numeric(1)),
        sigma = private$c_sigma + tau^2 * diag(private$n_std),
        log = TRUE,
        checkSymmetry = FALSE
      )

      -sum(loglik_r, loglik_c)
    },

    # Run the optimization algorithm for the specified model.
    run_opt = function(form, func) {
      # Getting initial parameter values for the model.
      lm0 <- stats::lm(stats::formula(form), private$cal_data)
      beta0 <- unname(lm0$coefficients)
      tau0 <- stats::sigma(lm0)
      theta0 <- c(
        if (is.nan(tau0)) -Inf else log(tau0),
        private$cal_data$r,
        beta0
      )

      # Setting lower and upper bounds for each parameter.
      lb <- c(-Inf, private$cal_data$rho_lb, rep(-Inf, length(beta0)))
      ub <- c(Inf, private$cal_data$rho_ub, rep(Inf, length(beta0)))

      private$optimizer(
        theta0,
        lb,
        ub,
        eval(str2lang(func)),
        private$cal_data$r,
        private$cal_data$c,
        maxtime = 300
      )
    },

    # Estimate the Hessian for the objective function at the optimized parameter
    # values and invert to get covariance estimates for the parameters. Cholesky
    # decomposition is attempted first, with the generalized inverse as the
    # fallback for an ill-defined problem.
    eval_hess = function(soln, func, drop_tau) {
      # Setting a strict boundary for cases where tau is essentially zero and
      # dropping it from the Hessian calculation in these cases to prevent
      # issues with inverting a singular matrix.
      if (drop_tau) {
        p_expr <- quote(c(-Inf, x))
        theta_hat <- soln[-1]
      } else {
        p_expr <- quote(x)
        theta_hat <- soln
      }

      H <- numDeriv::hessian(
        eval(bquote(\(x) {
          private$objective(
            theta = .(p_expr),
            func = .(str2lang(func)),
            x = private$cal_data$r,
            y = private$cal_data$c
          )
        })),
        theta_hat,
        method.args = list(eps = 1e-5, d = 1e-4, zero.tol = 1e-6, r = 6)
      )

      # Attempting to compute the inverse of the Hessian assuming it is
      # non-singular and positive-semidefinite (a well-defined problem). If any
      # assumptions are not true, due to strong collinearity between parameters
      # or issues from the optimization, the generalized inverse is computed
      # as a fallback.
      tryCatch(
        {
          D <- diag(H)
          stopifnot(
            "Non-finite entries on the Hessian diagonal." = is.finite(D),
            "Non-positive entries on the Hessian diagonal." = D > 0
          )

          # Scaling H in case of drastic differences in magnitude across
          # parameters. Using condition number as a metric for inversion
          # accuracy and floating-point errors.
          H_scaled <- cov2cor(H)
          rc <- rcond(H_scaled)
          stopifnot(
            "Unable to scale Hessian." = is.finite(rc),
            "Scaled Hessian is numerically singular." = rc > .Machine$double.eps
          )

          if (rc < 1e-10) {
            warning(sprintf(
              "Strong collinearity detected (scaled rcond = %.2e).",
              rc
            ))
          }

          # Attempting inversion by Cholesky decomposition of the scaled
          # Hessian and rescaling the inverse.
          chol2inv(chol(H_scaled)) * tcrossprod(1 / sqrt(D))
        },
        error = \(e) {
          warning(sprintf(
            "Cholesky inversion failed (%s); falling back to MASS::ginv().",
            conditionMessage(e)
          ))

          # Computing generalized inverse and symmetrizing the output.
          H_inv <- MASS::ginv(H) %>%
            {
              (. + t(.)) / 2
            }

          eig <- eigen(H_inv, symmetric = TRUE)
          if (min(eig$values) < -1e-8) {
            warning(sprintf(
              "Hessian has negative curvature (min eig = %.2e); check convergence.",
              min(eig$values)
            ))
          }

          # Ensuring inverse is positive-semidefinite.
          eig$vectors %*% (pmax(eig$values, 0) * t(eig$vectors))
        }
      ) %>%
        {
          if (drop_tau) rbind(0, cbind(0, .)) else .
        }
    }
  )
)
