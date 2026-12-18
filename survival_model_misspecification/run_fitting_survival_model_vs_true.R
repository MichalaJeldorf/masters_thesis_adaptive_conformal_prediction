library(survival)

# Set a wd with setwd()

source("generate_data.R")
source("utils.R")

# Set an output dir
# output_dir <- "/outputdirexample"

fitting_survival_model <- "weibull" # "weibull" or "cox"
adaptive_method <- "adaptive_CT" # "adaptive_T" or "adaptive_CT"

settings <- c(
    "ld_setting1", "ld_setting2", "ld_setting3",
    "ld_setting4", "hd_homosc", "hd_heterosc"
)

n_train <- 1000
n_calib <- 1000
n_test <- 5000
beta_data <- 20 / sqrt(n_calib)
exp_rate <- 0.1

n_rep <- 100
start_seed <- 1

alpha <- 0.1
beta_keep <- c(0.10, 0.125, 0.15, 0.175, 0.20)

r_values <- sort(unique(c(0.005, 0.01, seq(0.05, 0.85, by = 0.05))))

# All beta values needed for every interval [alpha, alpha + r]
quantile_levels <- round(seq(alpha, alpha + max(r_values), by = 0.005), 8)

results_dir <- file.path(
    output_dir,
    if (fitting_survival_model == "cox") {
        "Cox_diagnostic_results_new"
    } else {
        "Weibull_diagnostic_results_new"
    }
)

if (adaptive_method == "adaptive_CT") results_dir <- file.path(results_dir, "adaptive_CT")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)


output_file <- file.path(
    results_dir, paste0(fitting_survival_model, "_oracle_quantile_errors_r.rds")
)

fit_survival_model_with_baseline <- function(formula, data_fit, model) {
    fit <- fit_survival_time_model(formula, data_fit, model)
    H0hat <- baseline_cum_hazard_cox(fit)

    list(model = model, fit = fit, H0hat = H0hat)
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

make_survival_time_predictor <- function(fitted, X) {
    list(
        mdl = fitted$fit,
        values = survival_time_predictor(fitted$fit, X),
        H0hat = fitted$H0hat,
        cap = predict_censoring_cap(fitted$censoring_forest, X)
    )
}

fitted_quantile_raw <- function(a, predictor) {
    # fitted conditional quantile of T at level a
    if (a == 0) {
        return(rep(0, length(predictor$values)))
    }
    survival_time_quantile(
        mdl = predictor$mdl,
        x = NULL,
        a = a,
        H0hat = predictor$H0hat,
        predictor = predictor$values
    )
}

fitted_quantile <- function(a, predictor) {
    # fhat = min(qThat, qChat) where qChat=inf for adaptive-T such that fhat=qThat
    pmin(fitted_quantile_raw(a, predictor), predictor$cap)
}

oracle_miscoverage <- function(a, predictor, mu, sigma) {
    # estimate P(T<fhat | I_1) = E(F_{T|X}(fhat))
    if (a <= 0) {
        return(0)
    }
    f_hat <- fitted_quantile(a, predictor)
    mean(plnorm(f_hat, meanlog = mu, sdlog = sigma)) # plnorm calculates F_{T|X}(f_hat) of a lognormal dist (T|X is lognormal)
}

find_oracle_a <- function(beta, predictor, mu, sigma,
                          tolerance = 1e-7, max_iter = 30) {
    # approximate the oracle adaptive cutoff parameter a(beta) = sup{a in [0,1]: P(T<fhat | I_1) <= beta} using a binary search
    if (adaptive_method == "adaptive_CT" &&
        oracle_miscoverage(1, predictor, mu, sigma) <= beta) {
        # only adaptive-CT is valid for a=1
        return(1)
    }
    lower <- 0
    upper <- 1
    for (iter in seq_len(max_iter)) {
        middle <- (lower + upper) / 2
        miscoverage <- oracle_miscoverage(middle, predictor, mu, sigma)
        if (miscoverage <= beta) lower <- middle else upper <- middle
        if ((upper - lower) < tolerance) break
    }
    lower
}

evaluate_oracle_quantile_errors <- function(
  fitted, xoracle, xeval, xtest,
  setting, quantile_levels, beta_data
) {
    # evaluate fhat_{a(beta)}(X) and the true quantiles q_{beta}(X) for a range of beta values,
    # and output mean(fhat), mean(q), max(|fhat - q|) over xeval for each beta level in quantile_levels

    params_oracle <- true_t_params(xoracle, setting, beta_data)
    params_eval <- true_t_params(xeval, setting, beta_data)
    pred_oracle <- make_survival_time_predictor(fitted, xoracle)
    pred_eval <- make_survival_time_predictor(fitted, xeval)

    # in the 10-dim settings, xeval is exactly xtest
    same_covariates <- identical(xeval, xtest)
    pred_test <- if (same_covariates) pred_eval else make_survival_time_predictor(fitted, xtest)
    params_test <- if (same_covariates) params_eval else true_t_params(xtest, setting, beta_data)

    output <- lapply(quantile_levels, function(b) {
        a_star <- find_oracle_a(
            beta = b, predictor = pred_oracle,
            mu = params_oracle$mu, sigma = params_oracle$sigma
        )
        f_hat <- fitted_quantile(a_star, pred_eval)
        f_true <- qlnorm(b, meanlog = params_eval$mu, sdlog = params_eval$sigma)
        max_error <- max(abs(f_hat - f_true))

        # mean quantiles are plotted only at the five selected levels
        mean_hat <- mean_true <- NA_real_
        if (b %in% beta_keep) {
            f_hat_test <- if (same_covariates) f_hat else fitted_quantile(a_star, pred_test)
            f_true_test <- if (same_covariates) {
                f_true
            } else {
                qlnorm(b, meanlog = params_test$mu, sdlog = params_test$sigma)
            }
            mean_hat <- mean(f_hat_test)
            mean_true <- mean(f_true_test)
        }
        data.frame(
            beta_level = b,
            a_oracle = a_star,
            mean_fitted_quantile = mean_hat,
            mean_true_quantile = mean_true,
            max_absolute_error = max_error
        )
    })
    do.call(rbind, output)
}

run_model_oracle_r <- function(setting, seed, rep_id) {
    # run for a setting and a seed, and return the results for all beta levels in quantile_levels (all beta levels for the largest r, hence the results can be used for all r)
    set.seed(seed)
    data_fit <- generate_one_dataset(setting, n_train, beta_data, exp_rate)
    data_test <- generate_one_dataset(setting, n_test, beta_data, exp_rate)

    xnames <- grep("^X[0-9]+$", names(data_fit), value = TRUE)
    xtest <- data_test[, xnames, drop = FALSE]

    fmla <- as.formula(paste(
        "Surv(censored_T, event) ~", paste(xnames, collapse = " + ")
    ))
    fitted <- fit_survival_model_with_baseline(fmla, data_fit, fitting_survival_model)
    fitted$censoring_forest <- fit_censoring_cap(data_fit, xnames, seed)

    p_dim <- length(xnames)
    n_oracle <- 10000
    xoracle <- as.data.frame(matrix(
        runif(n_oracle * p_dim, min = 0, max = 4),
        ncol = p_dim
    ))
    names(xoracle) <- xnames

    if (p_dim == 1) {
        xeval <- data.frame(X1 = seq(0, 4, length.out = 10000))
    } else {
        xeval <- xtest
    }

    out <- evaluate_oracle_quantile_errors(
        fitted = fitted,
        xoracle = xoracle,
        xeval = xeval,
        xtest = xtest,
        setting = setting,
        quantile_levels = quantile_levels,
        beta_data = beta_data
    )
    out$setting <- setting
    out$seed <- seed
    out$rep_id <- rep_id
    out
}

B_values <- c(
    ld_setting1 = exp(2) / (2 * sqrt(2 * pi)),
    ld_setting2 = 2 * exp(1 / 8) / sqrt(2 * pi),
    ld_setting3 = 2 * exp(1 / 8) / sqrt(2 * pi),
    ld_setting4 = 2 * exp(1 / 8) / sqrt(2 * pi),
    hd_homosc = exp(-1 / 2) / sqrt(2 * pi),
    hd_heterosc = 2 * exp(-7 / 8) / sqrt(2 * pi)
)

all_oracle_results <- vector("list", length(settings) * n_rep)
counter <- 1

for (setting in settings) {
    # run for an r for all settings and seeds
    cat("\nSetting:", setting, "\n")
    for (rep_id in seq_len(n_rep)) {
        seed_r <- start_seed + rep_id - 1
        all_oracle_results[[counter]] <- run_model_oracle_r(
            setting = setting, seed = seed_r, rep_id = rep_id
        )
        counter <- counter + 1
        if (rep_id %% 50 == 0) {
            cat("\nCompleted", rep_id, "of", n_rep, "\n")
        }
    }
}

oracle_results_r <- do.call(rbind, all_oracle_results)
rownames(oracle_results_r) <- NULL
oracle_results_r$B <- unname(B_values[oracle_results_r$setting])
oracle_results_r$scaled_sup_error <- pmax(oracle_results_r$B, 1) * oracle_results_r$max_absolute_error # pmax: elementwise maximum (max between B and 1 for each B value)

saveRDS(oracle_results_r, output_file)

all_r <- vector("list", length(r_values))
for (j in seq_along(r_values)) {
    # for each r, approximate max(B,1) sup_{beta in [alpha, alpha+r]} sup_{x in X} |fhat_{a(beta)}(x) - q_beta(x)|
    r <- r_values[j]
    sub <- oracle_results_r[
        oracle_results_r$beta_level >= alpha - 1e-9 &
            oracle_results_r$beta_level <= alpha + r + 1e-9,
    ] # the terms -1e-9 and +1e-9 are included to account for floating-point rounding errors
    agg <- aggregate(
        scaled_sup_error ~ setting + seed + rep_id,
        data = sub,
        FUN = function(z) if (anyNA(z)) NA_real_ else max(z),
        na.action = na.pass
    )
    agg$r <- r
    all_r[[j]] <- agg
}

uniform_r <- do.call(rbind, all_r)
rownames(uniform_r) <- NULL
uniform_r <- uniform_r[, c("setting", "seed", "rep_id", "r", "scaled_sup_error")]

saveRDS(uniform_r, file.path(results_dir, paste0(fitting_survival_model, "_oracle_uniform_errors_r.rds")))

print("Done")
