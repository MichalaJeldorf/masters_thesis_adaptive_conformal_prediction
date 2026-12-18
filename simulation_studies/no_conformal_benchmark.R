run_standalone_weibull_or_cox_results <- function(data_obj, alpha, fitting_survival_model) {
    start <- proc.time()[["elapsed"]]

    train_and_calib_data <- rbind(data_obj$data_fit, data_obj$data_calib)
    xnames <- grep("^X[0-9]+$", names(train_and_calib_data), value = TRUE)

    fmla <- stats::as.formula(paste(
        "survival::Surv(censored_T, event) ~",
        paste(xnames, collapse = " + ")
    ))
    mdl <- fit_survival_time_model(fmla, train_and_calib_data, fitting_survival_model)
    qT_test <- survival_time_quantile(mdl, data_obj$data_test[, xnames, drop = FALSE], alpha)

    runtime <- proc.time()[["elapsed"]] - start

    data.frame(
        method = if (fitting_survival_model == "cox") "Cox" else "Weibull",
        coverage = mean(data_obj$T_test >= qT_test),
        mean_lpb = mean(qT_test),
        runtime_total = runtime
    )
}
