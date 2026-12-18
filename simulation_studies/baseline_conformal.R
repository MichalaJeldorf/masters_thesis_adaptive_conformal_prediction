baseline_cqr <- function(data_fit, data_calib, data_test,
                         xnames, alpha) {
    data_fit <- data_fit[, c(xnames, "censored_T"), drop = FALSE]
    xcalib <- data_calib[, xnames, drop = FALSE]
    xtest <- data_test[, xnames, drop = FALSE]

    fmla <- stats::as.formula(paste("censored_T ~", paste(xnames, collapse = " + ")))

    mdl <- quantreg::rq(formula = fmla, data = data_fit, tau = alpha)

    quantile_calib <- as.numeric(stats::predict(mdl, newdata = xcalib))

    scores <- quantile_calib - data_calib$censored_T

    m <- length(scores)
    k <- ceiling((m + 1) * (1 - alpha))

    scores_aug <- sort(c(scores, Inf))
    correction_term <- scores_aug[k]

    quantile_test <- as.numeric(stats::predict(mdl, newdata = xtest))

    lpb <- quantile_test - correction_term

    return(lpb)
}

run_baseline <- function(data_obj, alpha = 0.1) {
    total_start <- proc.time()[3]

    data_fit <- data_obj$data_fit
    data_calib <- data_obj$data_calib
    data_test <- data_obj$data_test
    T_test <- data_obj$T_test

    xnames <- grep(
        "^X[0-9]+$",
        names(data_fit),
        value = TRUE
    )

    start_time <- proc.time()[3]

    lpb <- baseline_cqr(
        data_fit = data_fit,
        data_calib = data_calib,
        data_test = data_test,
        xnames = xnames,
        alpha = alpha
    )

    baseline_runtime <- unname(proc.time()[3] - start_time)

    coverage <- mean(T_test >= lpb)
    mean_lpb <- mean(lpb)

    data.frame(
        method = "baseline-conformal",
        coverage = coverage,
        mean_lpb = mean_lpb,
        runtime = baseline_runtime,
        runtime_total = unname(proc.time()[3] - total_start)
    )
}
