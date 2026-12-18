library(survival)
library(GauPro)

# Set a wd with setwd()

source("generate_data.R")
source("utils.R")

fitting_survival_model <- "weibull" # "weibull" or "cox"
adaptive_method <- "adaptive_CT" # "adaptive_T" or "adaptive_CT"

# Set an output dir
# output_dir <- paste0("/outputdirexample", fitting_survival_model)

if (adaptive_method == "adaptive_CT") output_dir <- file.path(output_dir, "adaptive_CT")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

settings <- c(
    "ld_setting1", "ld_setting2", "ld_setting3", "ld_setting4",
    "hd_homosc", "hd_heterosc"
)

a_levels <- sort(unique(c(seq(0.01, 0.99, by = 0.01), 0)))

if (adaptive_method == "adaptive_CT") a_levels <- sort(unique(c(a_levels, 1)))

n_train <- 1000
n_calib <- 1000
n_test <- 5000
n_rep <- 100
start_seed <- 1
beta_data <- 20 / sqrt(n_calib)
exp_rate <- 0.1

prefix <- sprintf(
    "gp_%s_weights_setting1-6_seed%d-%d",
    fitting_survival_model,
    start_seed, start_seed + n_rep - 1
)

metrics_path <- file.path(output_dir, paste0(prefix, "_metrics.rds"))
failures_path <- file.path(output_dir, paste0(prefix, "_failures.rds"))

true_log_censoring_prob <- function(setting, X, cutoff, exp_rate) {
    # calculate log(P{C >= fhat_a(x) | X=x})
    X <- as.data.frame(X)
    if (setting %in% c("ld_setting1", "ld_setting2")) {
        out <- -exp_rate * cutoff # for C ~ Exp(lambda), we have P(C >= c) = exp(-lambda * c)
    } else if (setting == "ld_setting3") {
        out <- -exp_rate * (2.5 + (6 + X$X1) / 10) * cutoff
    } else if (setting == "ld_setting4") {
        out <- plnorm(
            cutoff,
            meanlog = 2 + (2 - X$X1) / 50,
            sdlog = 0.5,
            lower.tail = FALSE, # returns the survival prob instead of the CDF
            log.p = TRUE # returns log of the prob
        ) # for C ~ LogNormal(mu, sigma), we have P(C > c) = 1 - F(c)
    } else if (setting %in% c("hd_homosc", "hd_heterosc")) {
        out <- -exp_rate * (X$X10 + 0.5) * cutoff
    }
    as.numeric(out)
}

log_mean_weights <- function(log_w) {
    # calculate log(mean(logweights)) in a numerically stable way
    m <- max(log_w)
    m + log(mean(exp(log_w - m)))
}

fit_censoring_cap <- function(data_fit, xnames, seed) {
    # fit a quantile regression forest to estimate the conditional quantiles of the censoring times C (used in the adaptive-CT method)
    if (adaptive_method == "adaptive_T") {
        return(NULL)
    }
    grf::quantile_forest(as.matrix(data_fit[, xnames, drop = FALSE]), data_fit$C, seed = seed)
}

predict_censoring_cap <- function(forest, X) {
    # predict q^C_{1-beta}(X) for a new X (in this script we only use the function with a test X)
    if (is.null(forest)) {
        return(rep(Inf, nrow(X)))
    }
    cap <- as.numeric(predict(forest, as.matrix(X),
        quantiles = 1 - 1 / log(n_calib)
    )$predictions)
    cap
}

# Run one simulation (hence for one seed) for a given setting
run_one <- function(setting, rep_id, seed) {
    set.seed(seed)
    data_fit <- generate_one_dataset(setting, n_train, beta_data, exp_rate)
    data_test <- generate_one_dataset(setting, n_test, beta_data, exp_rate)
    xnames <- grep("^X[0-9]+$", names(data_fit), value = TRUE)
    xtrain <- data_fit[, xnames, drop = FALSE]
    xtest <- data_test[, xnames, drop = FALSE]

    fmla <- as.formula(paste(
        "Surv(censored_T, event) ~",
        paste(xnames, collapse = " + ")
    ))

    event_fit <- fit_survival_time_model(fmla, data_fit, fitting_survival_model)
    H0hat <- baseline_cum_hazard_cox(event_fit)
    predictor_test <- survival_time_predictor(event_fit, xtest)

    gp <- fit_censoring_gp(xtrain, data_fit$C, nug = 1e-4, nug.min = 1e-4, nug.est = TRUE)
    gp_params_test <- gp_predict_parameters(gp, xtest)
    cap_forest <- fit_censoring_cap(data_fit, xnames, seed)
    cap_pred <- predict_censoring_cap(cap_forest, xtest)

    metrics_list <- vector("list", length(a_levels))

    for (k in seq_along(a_levels)) {
        a <- a_levels[k]

        if (a == 0) {
            cutoff <- rep(0, n_test)
        } else {
            cutoff <- survival_time_quantile(
                mdl = event_fit,
                x = xtest,
                a = a,
                H0hat = H0hat,
                predictor = predictor_test
            )
        }

        raw_cutoff <- cutoff
        cutoff <- pmin(raw_cutoff, cap_pred) # cap_pred is inf for adaptive-T, so this does not change the cutoff for adaptive-T
        n_inf_cutoff <- sum(is.infinite(cutoff))

        # # calculate estimated log retention probability log(P^hat(C >= cutoff | X)) = log(P^hat(Y <= -cutoff | X)) = log(Phi(z)) with fitted GP params
        log_pi_hat <- gp_prob(cutoff, gp_params_test$mean, gp_params_test$sd, log.p = TRUE)
        log_pi_hat[is.infinite(cutoff)] <- -Inf # log(0) = -inf

        log_pi_true <- true_log_censoring_prob(setting, xtest, cutoff, exp_rate) # calculate true log retention probability

        log_w_hat <- -log_pi_hat # log(w)=log(1/pi)= -log(pi)
        log_w_true <- -log_pi_true
        log_mean_estimated_weight <- log_mean_weights(log_w_hat)
        mean_estimated_weight <- exp(log_mean_estimated_weight)
        log_mean_true_weight <- log_mean_weights(log_w_true)
        mean_true_weight <- exp(log_mean_true_weight)

        n_inf_est_weight <- sum(is.infinite(log_w_hat))
        n_inf_true_weight <- sum(is.infinite(log_w_true))

        max_log_weight <- if (anyNA(log_w_hat)) {
            NA_real_
        } else {
            max(log_w_hat)
        } # maximum estimated log weight

        # identify observations with finite true and estimated log weights
        valid_finite <- is.finite(log_w_hat) & is.finite(log_w_true)
        n_valid <- sum(valid_finite)
        valid_all <- all(valid_finite)

        # calculate weight estimation error from Theorem 6 (thm 3 gui et al)
        theorem6_weight_error <- NA_real_
        if (valid_all) {
            log_ratio <- log_w_hat - log_w_true
            log_pi_normalization <- log_mean_weights(log_ratio)
            if (is.finite(log_pi_normalization)) {
                normalized_ratio <- exp(log_ratio - log_pi_normalization)
                theorem6_weight_error <- mean(abs(normalized_ratio - 1))
            }
        }

        # diagnostics used in investigate_weights.R
        lph <- log_pi_hat[valid_finite]
        lpt <- log_pi_true[valid_finite]
        lr <- log_w_hat[valid_finite] - log_w_true[valid_finite]
        mean_signed_log_weight_error <- mean(lr)
        frac_true_pi_below_005 <- mean(lpt < log(0.05))
        frac_est_pi_below_005 <- mean(lph < log(0.05))

        metrics_list[[k]] <- data.frame(
            setting = setting,
            rep_id = rep_id,
            seed = seed,
            a = a,
            n_infinite_fitted_cutoffs = n_inf_cutoff,
            n_infinite_estimated_weights = n_inf_est_weight,
            n_infinite_true_weights = n_inf_true_weight,
            max_log_weight = max_log_weight,
            mean_estimated_weight = mean_estimated_weight,
            mean_true_weight = mean_true_weight,
            log_mean_estimated_weight = log_mean_estimated_weight,
            log_mean_true_weight = log_mean_true_weight,
            theorem6_weight_error = theorem6_weight_error,
            fraction_valid = n_valid / n_test,
            fraction_capped = mean(raw_cutoff > cap_pred),
            mean_signed_log_weight_error = mean_signed_log_weight_error,
            frac_true_pi_below_005 = frac_true_pi_below_005,
            frac_est_pi_below_005 = frac_est_pi_below_005
        )
    }
    list(metrics = do.call(rbind, metrics_list))
}

all_metrics <- list()
failures <- list()
counter <- 0
for (setting in settings) {
    for (r in seq_len(n_rep)) {
        seed_r <- start_seed + r - 1
        if (r %% 20 == 0) {
            message(sprintf(
                "Setting %s | replication %d/%d | seed %d",
                setting, r, n_rep, seed_r
            ))
        }
        outcome <- tryCatch(
            run_one(setting, r, seed_r),
            error = function(e) e
        ) # use tryCatch to capture errors and continue with the next iteration if an error occurs
        if (inherits(outcome, "error")) {
            message(sprintf(
                "FAILED: Setting %s | Seed %d | Error: %s",
                setting, seed_r, conditionMessage(outcome)
            ))
            failures[[length(failures) + 1]] <- data.frame(
                setting = setting, rep_id = r, seed = seed_r,
                error_message = conditionMessage(outcome)
            )
        } else {
            counter <- counter + 1
            all_metrics[[counter]] <- outcome$metrics
        }
        if (length(all_metrics)) saveRDS(do.call(rbind, all_metrics), metrics_path)
        saveRDS(
            if (length(failures)) do.call(rbind, failures) else data.frame(),
            failures_path
        )
    }
}

metrics <- do.call(rbind, all_metrics)

write.csv(metrics, file.path(output_dir, paste0(prefix, "_metrics.csv")),
    row.names = FALSE
)

print("Done")
