exp1_fit_T <- function(data_fit, scenario, xnames, fitting_survival_model = "weibull") {
    # fit T|X in Experiment 1 (model misspecification simulation study)

    if (scenario %in% c(1, 3)) {
        # correctly specified survival time model
        fmla <- survival::Surv(censored_T, event) ~ I(X1 * (X1 <= 2)) + I(X1 > 2)
        return(fit_survival_time_model(fmla, data_fit, "lognormal"))
    }

    # misspecified survival time model
    fmla <- as.formula(paste(
        "survival::Surv(censored_T, event) ~",
        paste(xnames, collapse = "+")
    )) # construct a regression formula based on the names of the covariates
    fit_survival_time_model(fmla, data_fit, fitting_survival_model)
}

exp1_fit_C <- function(data_fit, scenario, xnames, gui_setting) {
    # fit C|X in Experiment 1 (model misspecification simulation study)

    if (scenario %in% c(1, 2)) {
        if (gui_setting == 3) {
            x <- data_fit$X1
            C <- data_fit$C
            n <- length(C)

            # C|X \sim Exp(d+bx) = Exp(lambda(x)) where lambda(x)=d(1+kx), k=b/d
            # Estimate the parameters d_hat and b_hat using maximum likelihood estimation on the training data
            d_hat_given_k <- function(k) {
                n / sum(C * (1 + k * x))
            }

            neg_profile_loglik <- function(k) {
                d <- d_hat_given_k(k)
                rate <- d * (1 + k * x)
                -sum(log(rate) - rate * C)
            }

            opt <- optimize(
                f = neg_profile_loglik,
                interval = c(0, 100),
                tol = 1e-8
            )

            if (neg_profile_loglik(0) <= opt$objective) {
                k_hat <- 0
            } else {
                k_hat <- opt$minimum
            }

            d_hat <- d_hat_given_k(k_hat)
            b_hat <- d_hat * k_hat

            return(list(
                type = "exponential",
                rate_intercept = d_hat,
                rate_slope = b_hat
            ))
        } else if (gui_setting == 4) {
            fit <- lm(log(C) ~ X1, data = data_fit)
            sigma_hat <- sqrt(mean(residuals(fit)^2))

            return(list(
                type = "lognormal",
                model = fit, # params can be extracted with coef()
                sigma = sigma_hat
            ))
        } else {
            stop("Invalid gui_setting")
        }
    }

    # misspecified censoring model
    fit <- fit_censoring_gp(data_fit[, xnames, drop = FALSE], data_fit$C)

    list(type = "GP", model = fit)
}

exp1_C_params <- function(Cfit_model, x) {
    if (Cfit_model$type == "exponential") {
        rate <- Cfit_model$rate_intercept + Cfit_model$rate_slope * x$X1
        return(list(type = Cfit_model$type, rate = rate))
    }
    if (Cfit_model$type == "lognormal") {
        mu <- as.numeric(predict(Cfit_model$model, newdata = x))
        return(list(type = Cfit_model$type, mu = mu, sigma = Cfit_model$sigma))
    }
    pred <- gp_predict_parameters(Cfit_model$model, x)
    list(type = Cfit_model$type, mean = pred$mean, sd = pred$sd)
}


exp1_censor_survival <- function(params, t, retained, log.p = FALSE) {
    # estimate P(C >= t | X) for retained calib obs
    if (params$type == "exponential") {
        log_prob <- -params$rate[retained] * pmax(t, 0)
        return(if (log.p) log_prob else exp(log_prob))
    }
    if (params$type == "lognormal") {
        return(plnorm(t,
            meanlog = params$mu[retained], sdlog = params$sigma,
            lower.tail = FALSE, log.p = log.p
        ))
    }
    gp_prob(t, params$mean[retained], params$sd[retained], log.p = log.p)
}

run_exp1 <- function(data_obj, alpha, use_augmented_grid = FALSE,
                     fitting_survival_model, gui_setting) {
    data_fit <- data_obj$data_fit
    data_calib <- data_obj$data_calib
    data_test <- data_obj$data_test
    xnames <- grep("^X[0-9]+$", names(data_fit), value = TRUE)
    xcalib <- data_calib[, xnames, drop = FALSE]
    xtest <- data_test[, xnames, drop = FALSE]

    Tfit_model <- exp1_fit_T(data_fit, data_obj$setting, xnames, fitting_survival_model)
    Cfit_model <- exp1_fit_C(data_fit, data_obj$setting, xnames, gui_setting)

    H0hat <- baseline_cum_hazard_cox(Tfit_model)
    predictor_calib <- survival_time_predictor(Tfit_model, xcalib)
    predictor_test <- survival_time_predictor(Tfit_model, xtest)
    C_params <- exp1_C_params(Cfit_model, xcalib)

    atilde <- survival_time_cdf(Tfit_model, xcalib, data_calib$C, H0hat = H0hat, predictor = predictor_calib)
    abar <- survival_time_cdf(Tfit_model, xcalib, data_calib$censored_T, H0hat = H0hat, predictor = predictor_calib)

    retention_prob <- function(t, retained) {
        exp1_censor_survival(C_params, t, retained)
    }

    cens_beta <- 1 - 1 / log(nrow(data_calib))
    qc_forest <- grf::quantile_forest(as.matrix(data_fit[, xnames, drop = FALSE]), data_fit$C)
    qC_calib <- as.numeric(predict(qc_forest, as.matrix(xcalib), quantiles = cens_beta)$predictions[, 1])
    qC_test <- as.numeric(predict(qc_forest, as.matrix(xtest), quantiles = cens_beta)$predictions[, 1])

    evaluate_method <- function(method, qC_calib = NULL, qC_test = NULL) {
        knot_grid <- make_adaptive_knot_grid(
            atilde, abar, data_calib$C, data_calib$censored_T, qC_calib
        )
        if (use_augmented_grid) {
            candidates <- make_aug_grid(knot_grid, interior = 3, uniform_n = 10000)
        } else {
            candidates <- knot_grid
        }

        est_miscoverage <- function(a) {
            cutoff <- survival_time_quantile(Tfit_model, xcalib, a,
                H0hat = H0hat, predictor = predictor_calib
            )
            if (!is.null(qC_calib)) cutoff <- pmin(cutoff, qC_calib)
            adaptive_weighted_miscoverage(cutoff, data_calib, retention_prob)
        }

        est_mis_rates <- vapply(candidates, est_miscoverage, numeric(1)) # estimated miscoverage rate for each a in grid

        a_hat <- largest_a_by_running_sup(candidates, est_mis_rates, alpha)
        qT_test <- survival_time_quantile(Tfit_model, xtest, a_hat, H0hat = H0hat, predictor = predictor_test)
        lpb <- if (is.null(qC_test)) qT_test else pmin(qT_test, qC_test)
        binding_rate <- if (is.null(qC_test)) NA_real_ else mean(qC_test < qT_test)

        data.frame(
            method = method,
            coverage = mean(data_obj$T_test >= lpb),
            mean_lpb = mean(lpb),
            a_hat = a_hat,
            binding_rate = binding_rate,
            inf_rate = if (all(is.na(lpb))) NA_real_ else mean(is.infinite(lpb))
        )
    }

    res_T <- evaluate_method("Adaptive-T")
    res_CT <- evaluate_method("Adaptive-CT", qC_calib, qC_test)
    rbind(res_T, res_CT)
}
