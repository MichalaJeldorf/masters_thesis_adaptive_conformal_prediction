ht_fit_censoring_time_model <- function(data_fit, xnames, model = "weibull") {
    # fit conditional censoring time model using 1-Delta as the event indicator, Delta = indicator(T<=C)

    # recall that Surv(Y, event) means that an observed obs corresponds to event=1 [we use Surv(censored_T, event) to fit T|X]
    # since we want to fit for C|X (and not T|X), we must use 1-event, since 1-event=1 means that C is observed
    fmla <- as.formula(paste(
        "survival::Surv(censored_T, 1 - event) ~",
        paste(xnames, collapse = " + ")
    ))
    fit_survival_time_model(
        formula = fmla,
        data = data_fit,
        fitting_survival_model = model
    )
}

ht_censoring_time_survival <- function(mdl, t, predictor, H0hat = NULL) {
    # calculate estimated conditional censoring survival function
    if (inherits(mdl, "survreg")) {
        return(exp(-exp((log(t) - predictor) / mdl$scale)))
    }

    # cox censoring model
    idx <- findInterval(
        t,
        H0hat$time,
        left.open = TRUE
    )
    baseline_cum_haz <- numeric(length(t))
    baseline_cum_haz[idx > 0] <- H0hat$hazard[idx[idx > 0]]
    exp(-baseline_cum_haz * predictor)
}

ht_make_weights <- function(Cfit_model, data_calib, predictor, H0hat = NULL) {
    # calculate estimated weights for uncensored calibration obs (to make the estimated miscoverage rate, we only sum over these)
    ids <- which(data_calib$event == 1)

    weights <- numeric(nrow(data_calib))

    S_C_hat <- ht_censoring_time_survival(
        mdl = Cfit_model,
        t = data_calib$censored_T[ids],
        predictor = predictor[ids],
        H0hat = H0hat
    )

    weights[ids] <- 1 / S_C_hat

    return(weights)
}

ht_breakpoints <- function(mdl, data_calib, xnames,
                           qC_calib = NULL, H0hat = NULL, predictor_calib = NULL) {
    # get knots for adaptive-T-HT and adaptive-CT-HT methods from the fitted conditional CDF
    x <- data_calib[, xnames, drop = FALSE]

    ids <- which(data_calib$event == 1)

    if (!length(ids)) {
        return(0)
    }

    atilde <- survival_time_cdf(
        mdl = mdl,
        x = x[ids, , drop = FALSE],
        t = data_calib$censored_T[ids],
        H0hat = H0hat,
        predictor = predictor_calib[ids]
    )

    if (!is.null(qC_calib)) { # for adaptive-CT-HT, we have F_{T|X}(censored_T|X)=atilde if censored_T<qC and atilde=1 else
        atilde[data_calib$censored_T[ids] >= qC_calib[ids]] <- 1
    }

    A_HT <- sort(unique(c(0, atilde)))

    return(A_HT)
}

ht_est_miscoverage <- function(a, mdl, data_calib, xnames, weights, qC_calib = NULL,
                               H0hat = NULL, predictor_calib = NULL) {
    # calculate estimated miscoverage rate for adaptive-T-HT and adaptive-CT-HT
    if (a == 0) {
        return(0)
    }

    x <- data_calib[, xnames, drop = FALSE]

    cutoff <- survival_time_quantile(
        mdl = mdl,
        x = x,
        a = a,
        H0hat = H0hat,
        predictor = predictor_calib
    )

    if (!is.null(qC_calib)) {
        cutoff <- pmin(cutoff, qC_calib)
    }

    miscovered <- (data_calib$event == 1) & (data_calib$censored_T < cutoff)

    return(1 / nrow(data_calib) * sum(weights[miscovered]))
}

run_adaptive_HT <- function(
  data_obj,
  alpha = 0.1,
  fitting_survival_model = "weibull",
  fitting_censoring_model = "weibull"
) {
    data_fit <- data_obj$data_fit
    data_calib <- data_obj$data_calib
    data_test <- data_obj$data_test

    xnames <- grep(
        "^X[0-9]+$",
        names(data_fit),
        value = TRUE
    )

    xcalib <- data_calib[, xnames, drop = FALSE]
    xtest <- data_test[, xnames, drop = FALSE]

    fmla <- as.formula(paste(
        "survival::Surv(censored_T, event) ~",
        paste(xnames, collapse = " + ")
    ))

    Tfit_model <- fit_survival_time_model(
        formula = fmla,
        data = data_fit,
        fitting_survival_model = fitting_survival_model
    )

    Cfit_model <- ht_fit_censoring_time_model(
        data_fit = data_fit,
        xnames = xnames,
        model = fitting_censoring_model
    )

    H0hat_T <- baseline_cum_hazard_cox(Tfit_model)
    H0hat_C <- baseline_cum_hazard_cox(Cfit_model)

    predictor_T_calib <- survival_time_predictor(Tfit_model, xcalib)
    predictor_T_test <- survival_time_predictor(Tfit_model, xtest)
    predictor_C_calib <- survival_time_predictor(Cfit_model, xcalib)

    weights <- ht_make_weights(
        Cfit_model = Cfit_model,
        data_calib = data_calib,
        predictor = predictor_C_calib,
        H0hat = H0hat_C
    )

    if (any(!is.finite(weights)) || !is.finite(sum(weights))) {
        stop("Non-finite HT weights or total weight")
    }

    cens_beta <- 1 - 1 / log(nrow(data_calib))

    qC_calib <- survival_time_quantile(
        mdl = Cfit_model,
        x = xcalib,
        a = cens_beta,
        H0hat = H0hat_C,
        predictor = predictor_C_calib
    )

    qC_test <- survival_time_quantile(
        mdl = Cfit_model,
        x = xtest,
        a = cens_beta,
        H0hat = H0hat_C
    )

    evaluate_method <- function(method, qC_calib = NULL, qC_test = NULL) {
        A_HT <- ht_breakpoints(
            mdl = Tfit_model,
            data_calib = data_calib,
            xnames = xnames,
            qC_calib = qC_calib,
            H0hat = H0hat_T,
            predictor_calib = predictor_T_calib
        )

        est_mis_rates <- vapply(A_HT, ht_est_miscoverage, numeric(1),
            mdl = Tfit_model,
            data_calib = data_calib,
            xnames = xnames,
            weights = weights,
            qC_calib = qC_calib,
            H0hat = H0hat_T,
            predictor_calib = predictor_T_calib
        )

        a_hat <- max(A_HT[est_mis_rates <= alpha])

        qT_test <- if (a_hat == 0) {
            rep(0, nrow(data_test))
        } else {
            survival_time_quantile(
                mdl = Tfit_model,
                x = xtest,
                a = a_hat,
                H0hat = H0hat_T,
                predictor = predictor_T_test
            )
        }

        lower_bnd <- if (is.null(qC_test)) {
            qT_test
        } else {
            pmin(qT_test, qC_test)
        }

        data.frame(
            method = method,
            coverage = mean(data_obj$T_test >= lower_bnd),
            mean_lpb = mean(lower_bnd),
            a_hat = a_hat
        )
    }

    res_T <- evaluate_method("Adaptive-T-HT")
    res_CT <- evaluate_method("Adaptive-CT-HT", qC_calib, qC_test)
    rbind(res_T, res_CT)
}
