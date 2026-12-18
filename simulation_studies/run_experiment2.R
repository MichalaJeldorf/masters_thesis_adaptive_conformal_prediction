library(survival)
library(GauPro)
library(grf)
library(quantreg)
library(dplyr)

# Set a wd with setwd()

source("generate_data.R")
source("utils.R")
source("simulation_studies/experiment2_adaptive.R")
source("simulation_studies/fixed_conformal.R")
source("simulation_studies/baseline_conformal.R")
source("simulation_studies/no_conformal_benchmark.R")

fitting_survival_model <- "weibull" # "cox" or "weibull"
settings <- 1:6

# Set an output dir
# output_dir <- "/outputdirexample"

overwrite <- FALSE

seed <- 1234
alpha <- 0.1
n_train <- 1000
n_calib <- 1000
n_test <- 5000
n_rep <- 100
xmin <- 0
xmax <- 4

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_file <- file.path(output_dir, sprintf(
    "adaptive_comparison_results_exp2_seed%d-%d_%s.rds",
    seed, seed + n_rep - 1,
    fitting_survival_model
))

if (file.exists(output_file) && !overwrite) {
    stop("Results file already exists. Set overwrite = TRUE to rerun.")
}

results <- vector("list", length(settings) * n_rep)
k <- 0
for (setting in settings) {
    for (rep in seq_len(n_rep)) {
        current_seed <- seed + rep - 1

        cat("Current seed:", current_seed, "\n")
        cat(sprintf(
            "\nExperiment 2 | Setting %d | Rep %d | %s\n",
            setting, rep, fitting_survival_model
        ))

        set.seed(current_seed)

        data_obj <- generate_data_exp123(
            n_train = n_train, n_calib = n_calib, n_test = n_test,
            experiment = 2, setting = setting,
            xmin = xmin, xmax = xmax
        )

        censoring_rate <- mean(!data_obj$data_test$event)

        res_adaptive <- run_exp2_adaptive(data_obj, alpha, fitting_survival_model)

        res_fixed <- run_fixed(data_obj, alpha, fitting_survival_model = fitting_survival_model)

        res_baseline <- run_baseline(data_obj, alpha)

        res_no_conformal <- run_standalone_weibull_or_cox_results(data_obj, alpha, fitting_survival_model)

        res <- dplyr::bind_rows(res_adaptive, res_fixed, res_baseline, res_no_conformal)
        res$experiment <- 2
        res$setting <- setting
        res$rep <- rep
        res$seed <- current_seed
        res$censoring_rate <- censoring_rate
        res$fitting_survival_model <- fitting_survival_model
        res$grid <- "breakpoint"
        k <- k + 1
        results[[k]] <- res
    }
    saveRDS(dplyr::bind_rows(results[seq_len(k)]), output_file)
    cat("Checkpoint saved:", output_file, "\n")
}
print("Done")
