fixed_weights <- function(cutoff, params) {
    # estimate weights
    1 / gp_prob(cutoff, params$mean, params$sd)
}

fixed_weighted_calibration <- function(score, weight_calib, weight_test, alpha) {
    # calculate the calibration term for the fixed-cutoff method (conformal weighted (1-alpha)-quantile for every test obs)

    out <- rep(Inf, length(weight_test)) # initialize calibration term to inf for every test obs

    score_indices <- order(score)
    ordered_scores <- score[score_indices]

    weight_calib_ordered <- weight_calib[score_indices]

    sum_of_calib_weights <- sum(weight_calib_ordered)

    # the weighted quantile is the smallest score V_j satisfying
    # sum_{i=1}^{j}\widehat w(X_{(i)})/[sum_{i\in\mathcal I_2'}\widehat w(X_i)+\widehat w(x)] >= 1-alpha
    # hence cumsum_weight_calib_ordered[j] >= weight_threshold
    cumsum_weight_calib_ordered <- cumsum(weight_calib_ordered)
    weight_threshold <- (1 - alpha) * (sum_of_calib_weights + weight_test)

    # if weight_threshold exceeds the total calibration weight, no finite nonconformity score can satisfy the quantile condition
    # In that case, the weighted quantile must be infinity because of the additional probability mass at +\infty
    valid <- is.finite(weight_threshold) & weight_threshold <= sum_of_calib_weights

    # find the index of the first cumulative weight that is greater than or equal to weight_threshold
    idx <- findInterval(
        weight_threshold[valid], cumsum_weight_calib_ordered,
        left.open = TRUE
    ) + 1

    # extract the nonconformity score associated with each selected index and store it in out
    test_idx <- which(valid)
    ok <- idx >= 1 & idx <= length(ordered_scores)
    out[test_idx[ok]] <- ordered_scores[idx[ok]]
    out
}

fixed_lpb <- function(cutoff, alpha, data_calib, data_test, quantile_calib, quantile_test,
                      gp_params_calib, gp_params_test) {
    retained <- data_calib$C >= cutoff
    if (!any(retained)) {
        return(rep(0, nrow(data_test)))
    }

    gp_params_retained <- list(
        mean = gp_params_calib$mean[retained],
        sd = gp_params_calib$sd[retained]
    )

    weights_calib <- fixed_weights(cutoff, gp_params_retained)

    weights_test <- fixed_weights(cutoff, gp_params_test)

    score <- quantile_calib[retained] - pmin(data_calib$censored_T[retained], cutoff)

    correction_term <- fixed_weighted_calibration(score, weights_calib, weights_test, alpha)

    lower_bnd <- quantile_test - correction_term

    pmax(lower_bnd, 0)
}

fixed_select_cutoff <- function(data_fit, xnames, alpha,
                                n_cutoffs = 100, split_seed = 2020,
                                fitting_survival_model) {
    n <- nrow(data_fit)
    cutoff_grid <- seq(min(data_fit$C), max(data_fit$C), length.out = n_cutoffs)

    set.seed(split_seed)
    idx_fit <- sample(seq_len(n), floor(n / 2), replace = FALSE)
    idx_calib <- sample(seq_len(n)[-idx_fit], floor(n / 4), replace = FALSE)
    idx_test <- seq_len(n)[-c(idx_fit, idx_calib)]

    inner_fit <- data_fit[idx_fit, , drop = FALSE] # the empty position after the first comma means select all columns
    inner_calib <- data_fit[idx_calib, , drop = FALSE]
    inner_test <- data_fit[idx_test, , drop = FALSE]

    gp_start <- proc.time()[3]
    gp <- fit_censoring_gp(inner_fit[, xnames, drop = FALSE], inner_fit$C)
    gp_params_calib <- gp_predict_parameters(gp, inner_calib[, xnames, drop = FALSE])
    gp_params_test <- gp_predict_parameters(gp, inner_test[, xnames, drop = FALSE])
    selection_gp_runtime <- unname(proc.time()[3] - gp_start)

    formula <- stats::as.formula(paste(
        "survival::Surv(censored_T, event) ~", paste(xnames, collapse = " + ")
    ))
    mdl <- fit_survival_time_model(
        formula = formula,
        data = inner_fit,
        fitting_survival_model = fitting_survival_model
    )
    H0hat <- baseline_cum_hazard_cox(mdl)
    quantile_calib <- survival_time_quantile(
        mdl = mdl,
        x = inner_calib[, xnames, drop = FALSE],
        a = alpha,
        H0hat = H0hat
    )
    quantile_test <- survival_time_quantile(
        mdl = mdl,
        x = inner_test[, xnames, drop = FALSE],
        a = alpha,
        H0hat = H0hat
    )

    mean_lpb_for_each_c <- numeric(length(cutoff_grid))
    for (j in seq_along(cutoff_grid)) {
        # fit a lpb for each c in cutoff_grid
        c <- cutoff_grid[j]
        lpb <- fixed_lpb(
            c, alpha, inner_calib, inner_test,
            quantile_calib, quantile_test, gp_params_calib, gp_params_test
        )
        mean_lpb_for_each_c[j] <- mean(lpb) # average over test obs
    }

    best <- which.max(mean_lpb_for_each_c)

    list(c_opt = cutoff_grid[best], selection_gp_runtime = selection_gp_runtime)
}

run_fixed <- function(data_obj, alpha = 0.1, n_cutoffs = 100,
                      cutoff_selection_seed = 2020, fitting_survival_model) {
    total_start <- proc.time()[3]

    data_fit <- data_obj$data_fit
    data_calib <- data_obj$data_calib
    data_test <- data_obj$data_test
    xnames <- grep("^X[0-9]+$", names(data_fit), value = TRUE)

    cutoff_selection_start <- proc.time()[3]
    choice <- fixed_select_cutoff(
        data_fit = data_fit,
        xnames = xnames,
        alpha = alpha,
        n_cutoffs = n_cutoffs,
        split_seed = cutoff_selection_seed,
        fitting_survival_model = fitting_survival_model
    )
    cutoff_selection_runtime <- unname(proc.time()[3] - cutoff_selection_start)
    c0 <- choice$c_opt

    final_gp_start <- proc.time()[3]

    gp <- fit_censoring_gp(data_fit[, xnames, drop = FALSE], data_fit$C)
    gp_params_calib <- gp_predict_parameters(gp, data_calib[, xnames, drop = FALSE])
    gp_params_test <- gp_predict_parameters(gp, data_test[, xnames, drop = FALSE])
    gp_final_runtime <- unname(proc.time()[3] - final_gp_start)

    formula <- stats::as.formula(paste(
        "survival::Surv(censored_T, event) ~", paste(xnames, collapse = " + ")
    ))
    mdl <- fit_survival_time_model(
        formula = formula,
        data = data_fit,
        fitting_survival_model = fitting_survival_model
    )
    H0hat <- baseline_cum_hazard_cox(mdl)
    quantile_calib <- survival_time_quantile(
        mdl = mdl,
        x = data_calib[, xnames, drop = FALSE],
        a = alpha,
        H0hat = H0hat
    )
    quantile_test <- survival_time_quantile(
        mdl = mdl,
        x = data_test[, xnames, drop = FALSE],
        a = alpha,
        H0hat = H0hat
    )

    lower_bnd <- fixed_lpb(
        c0, alpha, data_calib, data_test,
        quantile_calib, quantile_test,
        gp_params_calib, gp_params_test
    )

    # output weights for diagnostics
    weights_test <- fixed_weights(c0, gp_params_test)
    mean_estimated_weight <- mean(weights_test)

    out <- data.frame(
        method = "fixed-conformal",
        experiment = if (!is.null(data_obj$experiment)) data_obj$experiment else NA_integer_,
        setting = if (!is.null(data_obj$setting)) data_obj$setting else NA_integer_,
        coverage = mean(data_obj$T_test >= lower_bnd),
        mean_lpb = mean(lower_bnd),
        gp_runtime = choice$selection_gp_runtime + gp_final_runtime,
        forest_runtime = NA_real_,
        adaptive_runtime = NA_real_,
        runtime_total = unname(proc.time()[3] - total_start),
        censoring_rate = mean(!data_test$event),
        a_hat = NA_real_,
        binding_rate = NA_real_,
        c_opt = c0,
        cutoff_selection_runtime = cutoff_selection_runtime,
        mean_estimated_weight = mean_estimated_weight
    )
    out
}
