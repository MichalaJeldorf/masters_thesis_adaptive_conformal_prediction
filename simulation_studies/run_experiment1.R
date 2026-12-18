library(survival)
library(GauPro)
library(grf)
library(dplyr)

# Set a wd with setwd()

source("generate_data.R")
source("utils.R")
source("simulation_studies/experiment1_functions.R")

fitting_survival_model <- "weibull" # "cox" or "weibull" (weibull used in thesis)
grid <- "fine" # "breakpoint" or "fine"
gui_settings <- c(4) # 3 or 4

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

use_augmented_grid <- (grid == "fine")

for (gui_setting in gui_settings) {
    output_file <- file.path(output_dir, sprintf(
        "adaptive_comparison_results_exp1_gui%d_seed%d-%d_%s_%s.rds",
        gui_setting,
        seed, seed + n_rep - 1,
        fitting_survival_model, grid
    ))

    if (file.exists(output_file) && !overwrite) {
        stop("Results file already exists. Set overwrite = TRUE to rerun.")
    }

    results <- vector("list", 4 * n_rep)
    k <- 0
    for (scenario in 1:4) {
        for (rep in seq_len(n_rep)) {
            current_seed <- seed + rep - 1

            cat("Current seed:", current_seed, "\n")
            cat(sprintf(
                "\nExperiment 1 | Scenario %d | Rep %d | %s\n",
                scenario, rep, fitting_survival_model
            ))

            set.seed(current_seed)
            data_obj <- generate_data_exp123(
                n_train = n_train, n_calib = n_calib, n_test = n_test,
                experiment = 1, setting = scenario,
                xmin = xmin, xmax = xmax, gui_setting = gui_setting
            )

            censoring_rate <- mean(!data_obj$data_test$event)

            set.seed(current_seed)
            res <- run_exp1(data_obj, alpha,
                use_augmented_grid = use_augmented_grid,
                fitting_survival_model = fitting_survival_model,
                gui_setting = gui_setting
            )

            res$experiment <- 1
            res$scenario <- scenario
            res$rep <- rep
            res$seed <- current_seed
            res$censoring_rate <- censoring_rate
            res$fitting_survival_model <- fitting_survival_model
            res$grid <- grid
            k <- k + 1
            results[[k]] <- res
        }
        saveRDS(dplyr::bind_rows(results[seq_len(k)]), output_file)
        cat("Checkpoint saved:", output_file, "\n")
    }
    print("Done")
}
