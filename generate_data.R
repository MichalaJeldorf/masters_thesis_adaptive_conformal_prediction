## used for censoring_model_misspecification folder and survival_model_misspecification folder

true_t_params <- function(X, setting, beta_data) {
    X <- as.data.frame(X)
    n <- nrow(X)

    if (setting == "ld_setting1") {
        mu <- beta_data * X$X1
        sigma <- rep(2, n)
    } else if (setting == "ld_setting2") {
        mu <- 3 * (X$X1 > 2) + X$X1 * (X$X1 <= 2)
        sigma <- rep(0.5, n)
    } else if (setting == "ld_setting3") {
        mu <- 2 * (X$X1 > 2) + X$X1 * (X$X1 <= 2)
        sigma <- rep(0.5, n)
    } else if (setting == "ld_setting4") {
        mu <- 3 * (X$X1 > 2) + 1.5 * X$X1 * (X$X1 <= 2)
        sigma <- rep(0.5, n)
    } else if (setting %in% c("hd_homosc", "hd_heterosc")) {
        mu <- (beta_data * X$X1 + beta_data * sqrt(X$X3 * X$X5)) / 5 + 1
        sigma <- if (setting == "hd_homosc") rep(1, n) else (X$X2 + 2) / 4
    }

    list(mu = as.numeric(mu), sigma = as.numeric(sigma))
}

generate_one_dataset <- function(setting, n, beta_data, exp_rate) {
    p <- if (grepl("^hd_", setting)) 10 else 1
    X <- matrix(runif(n * p, min = 0, max = 4), nrow = n, ncol = p)
    colnames(X) <- paste0("X", seq_len(p))
    X_df <- as.data.frame(X)
    params <- true_t_params(X_df, setting, beta_data)

    T <- exp(params$mu + params$sigma * rnorm(n))
    if (setting %in% c("ld_setting1", "ld_setting2")) {
        C <- rexp(n, rate = exp_rate)
    } else if (setting == "ld_setting3") {
        C <- rexp(n, rate = exp_rate * (2.5 + (6 + X_df$X1) / 10))
    } else if (setting == "ld_setting4") {
        C <- exp(2 + (2 - X_df$X1) / 50 + 0.5 * rnorm(n))
    } else {
        C <- rexp(n, rate = exp_rate * (X_df$X10 + 0.5))
    }

    data.frame(X_df,
        C = C,
        censored_T = pmin(T, C),
        event = (T <= C),
        T = T
    )
}

## used for breakpoint_vs_augmented_grid folder

generate_data_knot_vs_aug <- function(n_train, n_calib, n_test, setting, beta_data,
                                      xnames, xmin, xmax, exp_rate) {
    # specify the data-generating models

    if (setting == "ld_setting1") {
        gen_t <- function(x) exp(beta_data * x + 2 * rnorm(length(x)))
        gen_c <- function(x) rexp(length(x), rate = exp_rate)
    } else if (setting == "ld_setting2") {
        gen_t <- function(x) exp(3 * (x > 2) + x * (x <= 2) + 0.5 * rnorm(length(x)))
        gen_c <- function(x) rexp(length(x), rate = exp_rate)
    } else if (setting == "ld_setting3") {
        gen_t <- function(x) exp(2 * (x > 2) + x * (x <= 2) + 0.5 * rnorm(length(x)))
        gen_c <- function(x) rexp(length(x), rate = exp_rate * (2.5 + (6 + x) / 10))
    } else if (setting == "ld_setting4") {
        gen_t <- function(x) exp(3 * (x > 2) + 1.5 * x * (x <= 2) + 0.5 * rnorm(length(x)))
        gen_c <- function(x) exp(2 + (2 - x) / 50 + 0.5 * rnorm(length(x)))
    } else if (setting == "hd_homosc") {
        gen_t <- function(x) {
            exp((beta_data * x[, 1] + beta_data * sqrt(x[, 3] * x[, 5])) / 5 + 1 + rnorm(nrow(x)))
        }
        gen_c <- function(x) rexp(nrow(x), rate = exp_rate * (x[, 10] + 0.5))
    } else if (setting == "hd_heterosc") {
        mu_x <- function(x) {
            (beta_data * x[, 1] + beta_data * sqrt(x[, 3] * x[, 5])) / 5 + 1
        }
        sigma_x <- function(x) (x[, 2] + 2) / 4
        gen_t <- function(x) {
            exp(mu_x(x) + sigma_x(x) * rnorm(nrow(x)))
        }
        gen_c <- function(x) rexp(nrow(x), rate = exp_rate * (x[, 10] + 0.5))
    } else {
        stop("Invalid setting: ", setting)
    }

    # generate a dataset of size n

    make_split <- function(n) {
        if (setting %in% c("hd_homosc", "hd_heterosc")) {
            p <- length(xnames)
            X <- matrix(
                runif(n * p, min = xmin, max = xmax),
                nrow = n, ncol = p
            )
            colnames(X) <- xnames
            X_df <- as.data.frame(X)
        } else {
            X <- runif(n, min = xmin, max = xmax)
            X_df <- data.frame(X1 = X)
        }

        T <- gen_t(X)
        C <- gen_c(X)

        event <- (T <= C)
        censored_T <- pmin(T, C)

        df <- data.frame(
            X_df,
            C = C,
            censored_T = censored_T,
            event = event
        )

        list(data = df, T = T)
    }

    data_fit <- make_split(n_train)
    data_calib <- make_split(n_calib)
    data_test <- make_split(n_test)

    list(
        data_fit = data_fit$data,
        data_calib = data_calib$data,
        data_test = data_test$data,
        data = rbind(data_fit$data, data_calib$data),
        T_test = data_test$T
    )
}

## used for simulation_studies folder

generate_data_exp123 <- function(n_train, n_calib, n_test, experiment, setting,
                                 xmin = 0, xmax = 4, gui_setting = NULL) {
    beta_data <- 20 / sqrt(n_calib)

    if (experiment == 1) {
        if (is.null(gui_setting) || !gui_setting %in% c(3, 4)) {
            stop("Invalid gui_setting")
        }
        data_setting <- gui_setting
    } else if (experiment %in% c(2, 3)) {
        data_setting <- setting
    } else {
        stop("Invalid experiment")
    }

    p <- if (data_setting %in% c(5, 6)) 10 else 1
    covariate_names <- paste0("X", seq_len(p))

    if (data_setting == 1) {
        gen_t <- function(x) exp(beta_data * x[, 1] + 2 * rnorm(nrow(x)))
        gen_c <- function(x) rexp(nrow(x), rate = 0.1)
    } else if (data_setting == 2) {
        gen_t <- function(x) exp(3 * (x[, 1] > 2) + x[, 1] * (x[, 1] <= 2) + 0.5 * rnorm(nrow(x)))
        gen_c <- function(x) rexp(nrow(x), rate = 0.1)
    } else if (data_setting == 3) {
        gen_t <- function(x) exp(2 * (x[, 1] > 2) + x[, 1] * (x[, 1] <= 2) + 0.5 * rnorm(nrow(x)))
        gen_c <- function(x) rexp(nrow(x), rate = 0.31 + 0.01 * x[, 1])
    } else if (data_setting == 4) {
        gen_t <- function(x) exp(3 * (x[, 1] > 2) + 1.5 * x[, 1] * (x[, 1] <= 2) + 0.5 * rnorm(nrow(x)))
        gen_c <- function(x) exp(2 + (2 - x[, 1]) / 50 + 0.5 * rnorm(nrow(x)))
    } else if (data_setting == 5) {
        gen_t <- function(x) {
            exp(0.2 * beta_data * (x[, 1] + sqrt(x[, 3] * x[, 5])) + 1 + rnorm(nrow(x)))
        }
        gen_c <- function(x) rexp(nrow(x), rate = 0.05 + 0.1 * x[, 10])
    } else if (data_setting == 6) {
        mu_x <- function(x) {
            0.2 * beta_data * (x[, 1] + sqrt(x[, 3] * x[, 5])) + 1
        }
        sigma_x <- function(x) (x[, 2] + 2) / 4
        gen_t <- function(x) exp(mu_x(x) + sigma_x(x) * rnorm(nrow(x)))
        gen_c <- function(x) rexp(nrow(x), rate = 0.05 + 0.1 * x[, 10])
    } else {
        stop("Invalid setting")
    }

    # generate a dataset of size n

    make_split <- function(n) {
        X <- matrix(
            runif(n * p, min = xmin, max = xmax),
            nrow = n, ncol = p
        )

        colnames(X) <- covariate_names

        T <- gen_t(X)
        C <- gen_c(X)

        event <- (T <= C)
        censored_T <- pmin(T, C)

        df <- data.frame(
            as.data.frame(X),
            C = C,
            censored_T = censored_T,
            event = event,
            check.names = FALSE
        )

        list(data = df, T = T)
    }

    data_fit <- make_split(n_train)
    data_calib <- make_split(n_calib)
    data_test <- make_split(n_test)

    list(
        experiment = experiment,
        setting = setting,
        data_fit = data_fit$data,
        data_calib = data_calib$data,
        data_test = data_test$data,
        data = rbind(data_fit$data, data_calib$data),
        T_test = data_test$T
    )
}
