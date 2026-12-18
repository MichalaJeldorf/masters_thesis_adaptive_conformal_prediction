run_exp2_adaptive <- function(data_obj, alpha, fitting_survival_model = "weibull") {
    total_start <- proc.time()[["elapsed"]]

    data_fit <- data_obj$data_fit
    data_calib <- data_obj$data_calib
    data_test <- data_obj$data_test
    xnames <- grep("^X[0-9]+$", names(data_fit), value = TRUE)
    xcalib <- data_calib[, xnames, drop = FALSE]
    xtest <- data_test[, xnames, drop = FALSE]

    gp_start <- proc.time()[["elapsed"]]

    gp <- fit_censoring_gp(data_fit[, xnames, drop = FALSE], data_fit$C)

    C_params <- gp_predict_parameters(gp, xcalib)

    gp_runtime <- proc.time()[["elapsed"]] - gp_start

    fmla <- as.formula(paste(
        "survival::Surv(censored_T, event) ~", paste(xnames, collapse = " + ")
    ))
    mdl <- fit_survival_time_model(fmla, data_fit, fitting_survival_model)
    H0hat <- baseline_cum_hazard_cox(mdl)
    predictor_calib <- survival_time_predictor(mdl, xcalib)
    predictor_test <- survival_time_predictor(mdl, xtest)

    atilde <- survival_time_cdf(mdl, xcalib, data_calib$C,
        H0hat = H0hat, predictor = predictor_calib
    )
    abar <- survival_time_cdf(mdl, xcalib, data_calib$censored_T,
        H0hat = H0hat, predictor = predictor_calib
    )

    shared_runtime <- proc.time()[["elapsed"]] - total_start

    retention_prob <- function(cutoff, retained) {
        gp_prob(cutoff, C_params$mean[retained], C_params$sd[retained])
    }

    evaluate_method <- function(method, qC_calib = NULL, qC_test = NULL,
                                forest_runtime = 0) {
        adaptive_start <- proc.time()[["elapsed"]]
        knot_grid <- make_adaptive_knot_grid(
            atilde, abar, data_calib$C, data_calib$censored_T, qC_calib
        )

        est_miscoverage <- function(a) {
            if (a == 0) {
                return(0)
            }
            cutoff <- survival_time_quantile(mdl, xcalib, a,
                H0hat = H0hat, predictor = predictor_calib
            )
            if (!is.null(qC_calib)) cutoff <- pmin(cutoff, qC_calib)
            adaptive_weighted_miscoverage(cutoff, data_calib, retention_prob)
        }

        est_mis_rates <- vapply(knot_grid, est_miscoverage, numeric(1))
        a_hat <- largest_a_by_running_sup(knot_grid, est_mis_rates, alpha)
        if (a_hat == 0) {
            qT_test <- rep(0, nrow(data_test))
        } else {
            qT_test <- survival_time_quantile(mdl, xtest, a_hat,
                H0hat = H0hat, predictor = predictor_test
            )
        }
        lpb <- if (is.null(qC_test)) qT_test else pmin(qT_test, qC_test)
        binding_rate <- if (is.null(qC_test)) NA_real_ else mean(qC_test < qT_test) # can only be calculated for adaptive-CT
        adaptive_runtime <- proc.time()[["elapsed"]] - adaptive_start

        data.frame(
            method = method,
            coverage = mean(data_obj$T_test >= lpb),
            mean_lpb = mean(lpb),
            a_hat = a_hat,
            binding_rate = binding_rate,
            runtime = shared_runtime - gp_runtime + forest_runtime + adaptive_runtime,
            gp_runtime = gp_runtime,
            forest_runtime = if (is.null(qC_test)) NA_real_ else forest_runtime,
            adaptive_runtime = adaptive_runtime,
            runtime_total = shared_runtime + forest_runtime + adaptive_runtime,
            n_invalid_miscoverage = sum(!is.finite(est_mis_rates))
        )
    }

    res_T <- evaluate_method("Adaptive-T")

    cens_beta <- 1 - 1 / log(nrow(data_calib))
    forest_start <- proc.time()[["elapsed"]]
    qc_forest <- grf::quantile_forest(as.matrix(data_fit[, xnames, drop = FALSE]), data_fit$C)
    qC_calib <- as.numeric(predict(qc_forest, as.matrix(xcalib), quantiles = cens_beta)$predictions[, 1])
    qC_test <- as.numeric(predict(qc_forest, as.matrix(xtest), quantiles = cens_beta)$predictions[, 1])
    forest_runtime <- proc.time()[["elapsed"]] - forest_start

    res_CT <- evaluate_method("Adaptive-CT", qC_calib, qC_test, forest_runtime)
    rbind(res_T, res_CT)
}
