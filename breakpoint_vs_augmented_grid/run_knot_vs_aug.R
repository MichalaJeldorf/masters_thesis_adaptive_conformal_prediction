library(writexl)

# Set a wd with setwd()

source("generate_data.R")
source("utils.R")

# Set an output dir
# output_dir <- "/outputdirexample"

# Note: this script only works for the adaptive-T method

n_rep <- 100
n_train_values <- c(50, 100, 500, 1000)
n_calib_values <- c(50, 100, 500, 1000)
n_test_values <- c(5000)

overwrite <- FALSE

start_seed <- 1

rds_output_file <- paste0("results_knot_aug_seed", start_seed, "-", start_seed + n_rep - 1, ".rds")
xlsx_output_file <- paste0("results_knot_aug_seed", start_seed, "-", start_seed + n_rep - 1, ".xlsx")

configurations <- expand.grid(
    n_rep = n_rep,
    n_train = n_train_values,
    n_calib = n_calib_values,
    n_test = n_test_values
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_files <- file.path(
    output_dir,
    c(rds_output_file, xlsx_output_file)
)

if (any(file.exists(output_files)) && !overwrite) {
    stop("Results file already exists. Set overwrite = TRUE to rerun.")
}

make_knot_grid <- function(obj, lower = 0, upper = 1) {
    # get knots for adaptive-T method (faster function than v_pts_qt from Gui et al. (2024))
    # recall that qT_a <= C iff a <= F_{T|X}(C|X), so F_{T|X}(C|X)=atilde
    atilde <- weibull_cdf(obj$C, obj$eta, obj$scale)
    abar <- weibull_cdf(obj$censored_T, obj$eta, obj$scale)

    make_adaptive_knot_grid(atilde, abar, obj$C, obj$censored_T, qC = NULL, lower, upper)
}

est_params_C <- function(setting, seed = 1, n_train = 1000,
                         n_calib = 1000, n_test = 5000,
                         xmin = 0, xmax = 4, exp_rate = 0.1) {
    # calculate estimated muhat and sigmahat (estimated parameters for C|X) used to calculate conditional retention probabilities later
    # (faster function (together with pnorm() in est_miscoverage_T()) below than cens_prob from Gui et al. (2024))

    set.seed(seed)
    p <- if (setting %in% c("hd_homosc", "hd_heterosc")) 10 else 1
    xnames <- paste0("X", seq_len(p))
    data <- generate_data_knot_vs_aug(
        n_train = n_train, n_calib = n_calib,
        n_test = n_test, setting = setting,
        beta_data = 20 / sqrt(n_calib), xnames = xnames,
        xmin = xmin, xmax = xmax, exp_rate = exp_rate
    )

    data_fit <- data$data_fit
    data_calib <- data$data_calib

    gp <- GauPro::gpkm(
        X = as.matrix(data_fit[, xnames, drop = FALSE]),
        Z = -data_fit$C, kernel = "gauss"
    )
    fmla <- as.formula(paste(
        "Surv(censored_T, event) ~",
        paste(xnames, collapse = " + ")
    ))
    mdl <- survival::survreg(fmla, data = data_fit, dist = "weibull")
    eta <- as.numeric(predict(mdl, newdata = data_calib, type = "lp"))
    eta_test <- as.numeric(predict(mdl, newdata = data$data_test, type = "lp"))

    gp_pred <- gp_predict_parameters(gp, data_calib[, xnames, drop = FALSE])
    gp_mu <- gp_pred$mean
    gp_sd <- gp_pred$sd

    list(
        setting = setting,
        seed = seed,
        scale = mdl$scale,
        eta = eta,
        eta_test = eta_test,
        gp_mu = gp_mu,
        gp_sd = gp_sd,
        C = data_calib$C,
        censored_T = data_calib$censored_T,
        T_test = data$T_test
    )
}

est_miscoverage_T <- function(a, obj) {
    # estimated miscoverage rate for adaptive-T method for a given a (faster function than est_alpha_qt from Gui et al. (2024))

    if (a == 0) {
        return(0)
    }
    if (a == 1) {
        return(1)
    }

    cutoff <- weibull_lpb(a, obj$eta, obj$scale)

    retention_prob <- function(t, retained) {
        gp_prob(t, obj$gp_mu[retained], obj$gp_sd[retained])
    }

    adaptive_weighted_miscoverage(cutoff, obj, retention_prob)
}

results_knot_aug <- function(obj, alpha = 0.1, lower = 0,
                             upper = 1, interior = 3,
                             uniform_n = 10000) {
    knot_grid <- make_knot_grid(obj, lower, upper)
    aug_grid <- make_aug_grid(knot_grid, interior, uniform_n)
    est_mis_rates_aug <- vapply(aug_grid, est_miscoverage_T, numeric(1), obj = obj) # estimated miscoverage rate for each a in aug_grid
    knot_idx <- match(knot_grid, aug_grid)
    est_mis_rates_knot <- est_mis_rates_aug[knot_idx]
    a_knot <- largest_a_by_running_sup(knot_grid, est_mis_rates_knot, alpha)
    a_aug <- largest_a_by_running_sup(aug_grid, est_mis_rates_aug, alpha)

    evaluate_lpb <- function(a) {
        lpb <- weibull_lpb(a, obj$eta_test, obj$scale)
        c(coverage = mean(obj$T_test >= lpb), mean_lpb = mean(lpb))
    }

    lpb_and_cov_knot <- evaluate_lpb(a_knot)
    lpb_and_cov_aug <- evaluate_lpb(a_aug)

    data.frame(
        setting = obj$setting, seed = obj$seed,
        a_knot = a_knot, a_aug = a_aug,
        coverage_knot = lpb_and_cov_knot["coverage"],
        coverage_augmented = lpb_and_cov_aug["coverage"],
        mean_lpb_knot = lpb_and_cov_knot["mean_lpb"],
        mean_lpb_augmented = lpb_and_cov_aug["mean_lpb"]
    )
}

run_analysis_knot_aug <- function(
  n_rep = 100,
  start_seed = 1,
  settings = c(
      "ld_setting1", "ld_setting2", "ld_setting3",
      "ld_setting4", "hd_homosc", "hd_heterosc"
  ),
  n_train = 1000,
  n_calib = 1000,
  n_test = 5000,
  interior = 3,
  uniform_n = 10000,
  save_file = "knot_aug_results.rds"
) {
    res <- vector("list", length(settings) * n_rep)
    k <- 0

    for (s in settings) {
        for (rep in seq_len(n_rep)) {
            k <- k + 1
            seed <- start_seed + rep - 1

            result <- tryCatch(
                {
                    obj <- est_params_C(
                        s,
                        seed = seed,
                        n_train = n_train,
                        n_calib = n_calib,
                        n_test = n_test
                    )

                    out <- results_knot_aug(
                        obj,
                        interior = interior,
                        uniform_n = uniform_n
                    )

                    out$status <- "success"
                    out$error_message <- NA_character_

                    out
                },
                error = function(e) {
                    cat(
                        "FAILED:", s,
                        "| Seed:", seed,
                        "| Reason:", conditionMessage(e),
                        "\n"
                    )

                    # Preserve failed replication in results
                    data.frame(
                        setting = s,
                        seed = seed,
                        a_knot = NA_real_,
                        a_aug = NA_real_,
                        coverage_knot = NA_real_,
                        coverage_augmented = NA_real_,
                        mean_lpb_knot = NA_real_,
                        mean_lpb_augmented = NA_real_,
                        status = "failed",
                        error_message = conditionMessage(e)
                    )
                }
            )

            result$n_train <- n_train
            result$n_calib <- n_calib
            result$n_test <- n_test

            res[[k]] <- result

            current_results <- dplyr::bind_rows(
                res[seq_len(k)]
            )

            saveRDS(current_results, save_file)
        }
    }

    results <- dplyr::bind_rows(res)

    return(results)
}

results_list <- vector("list", nrow(configurations))

for (i in seq_len(nrow(configurations))) {
    config <- configurations[i, ]

    res <- run_analysis_knot_aug(
        n_rep = config$n_rep,
        start_seed = start_seed,
        n_train = config$n_train,
        n_calib = config$n_calib,
        n_test = config$n_test,
        interior = 3,
        uniform_n = 10000,
        save_file = file.path(output_dir, paste0("knot_aug_checkpoint_", i, ".rds"))
    )

    results_list[[i]] <- res

    results <- do.call(rbind, results_list[seq_len(i)])

    rownames(results) <- NULL

    saveRDS(results, file.path(output_dir, rds_output_file))

    write_xlsx(results, file.path(output_dir, xlsx_output_file))

    print(paste("Completed configuration", i, "of", nrow(configurations)))
}

print("Done")
