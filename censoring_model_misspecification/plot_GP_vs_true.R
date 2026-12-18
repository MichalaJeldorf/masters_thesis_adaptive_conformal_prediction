library(ggplot2)
library(dplyr)
library(tidyr)

fitting_survival_model <- "weibull" # "cox" or "weibull"
adaptive_method <- "adaptive_T" # "adaptive_T" or "adaptive_CT"

# Select an input directory (the directory where the results from run_GP_vs_true.R are saved)
# input_dir <- "inputdirexample"

# Select a plot directory (the directory where you want the results from this script to be saved)
# plot_dir <- "plotdirexample"

results_dir <- file.path(input_dir, paste0("GP_diagnostic_results_", fitting_survival_model))

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

labels <- c(
    ld_setting1 = "Setting 1",
    ld_setting2 = "Setting 2",
    ld_setting3 = "Setting 3",
    ld_setting4 = "Setting 4",
    hd_homosc = "Setting 5",
    hd_heterosc = "Setting 6"
)

n_rep_expected <- 100

if (adaptive_method == "adaptive_CT") {
    results_dir <- file.path(results_dir, "adaptive_CT")
    plot_dir <- file.path(plot_dir, "adaptive_CT")
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
}

output_name <- function(name) {
    if (fitting_survival_model == "cox") {
        name
    } else {
        paste0("weibull_", name)
    }
}

metrics_file <- file.path(
    results_dir,
    sprintf(
        "gp_%s_weights_setting1-6_seed1-100_metrics.rds",
        fitting_survival_model
    )
)

metrics <- readRDS(metrics_file)

cutoff_cols <- c(
    "n_infinite_fitted_cutoffs",
    paste0("n_infinite_", fitting_survival_model, "_cutoffs"),
    "n_infinite_cox_cutoffs"
)

has_cutoff_diagnostic <- !all(is.na(metrics$n_infinite_fitted_cutoffs))

theme_axes_14 <- theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 14),
    strip.text = element_text(size = 14, face = "plain"),
    legend.text = element_text(size = 14),
    legend.title = element_text(size = 14)
)

# All simulated a-values
a_levels <- sort(unique(round(c(seq(0.01, 0.99, by = 0.01), 0), 3)))

# Selected a-values for display in boxplots
a_keep <- c(0.10, 0.25, 0.50, 0.75, 0.90)

if (adaptive_method == "adaptive_CT") a_levels <- sort(unique(c(a_levels, 1)))

plot_data <- metrics %>%
    mutate(a = round(a, 3)) %>%
    filter(a %in% a_keep) %>%
    mutate(
        setting = factor(
            as.character(setting),
            levels = names(labels),
            labels = unname(labels)
        ),
        a_label = factor(a, a_keep)
    ) %>%
    select(
        setting, seed, a_label,
        mean_true_weight,
        mean_estimated_weight,
        log_mean_true_weight,
        log_mean_estimated_weight
    ) %>%
    pivot_longer(
        cols = c(
            mean_true_weight,
            mean_estimated_weight,
            log_mean_true_weight,
            log_mean_estimated_weight
        ),
        names_to = "Variable",
        values_to = "Value"
    ) %>%
    mutate(
        Method = if_else(
            grepl("true", Variable),
            "Oracle weights",
            "Estimated weights"
        ),
        Method = factor(
            Method,
            levels = c("Oracle weights", "Estimated weights")
        ),
        Scale = if_else(
            grepl("^log_", Variable),
            "log_mean",
            "mean"
        )
    )

make_weight_plot <- function(data, scale_type, filename, ylab) {
    selected_scale <- if (scale_type %in% c("log_mean", "log_mean_log_axis")) {
        "log_mean"
    } else {
        "mean"
    }

    df <- data %>%
        filter(
            Scale == selected_scale,
            is.finite(Value)
        )

    if (scale_type %in% c("log_axis", "log_mean_log_axis")) {
        df <- df %>% filter(Value > 0)
    }

    p <- ggplot(
        df,
        aes(x = a_label, y = Value)
    ) +
        geom_boxplot(
            data = function(d) {
                filter(d, Method == "Oracle weights")
            },
            aes(fill = Method),
            width = 0.72,
            alpha = 0.20,
            colour = "firebrick",
            outlier.alpha = 0.25
        ) +
        geom_boxplot(
            data = function(d) {
                filter(d, Method == "Estimated weights")
            },
            aes(fill = Method),
            width = 0.48,
            alpha = 0.45,
            colour = "#244A62",
            outlier.alpha = 0.35
        ) +
        facet_wrap(
            ~setting,
            ncol = 3,
            scales = "free_y"
        ) +
        scale_fill_manual(
            values = c(
                "Oracle weights" = "firebrick",
                "Estimated weights" = "#8FB3C9"
            )
        ) +
        labs(
            x = expression(a),
            y = ylab,
            fill = ""
        ) +
        theme_bw() +
        theme_axes_14 +
        theme(
            panel.grid.minor = element_blank(),
            legend.position = "bottom"
        )

    if (scale_type %in% c("log_axis", "log_mean_log_axis")) {
        p <- p + scale_y_log10()
    }

    ggsave(
        file.path(plot_dir, output_name(filename)),
        plot = p,
        width = 12,
        height = 7
    )

    return(invisible(p))
}

dataset_status <- metrics %>%
    group_by(setting, rep_id) %>%
    summarise(
        grid_complete =
            n() == length(a_levels) &&
                all(abs(sort(a) - a_levels) < 1e-8),
        all_weights_finite = all(
            is.finite(max_log_weight) &
                !is.na(n_infinite_estimated_weights) &
                n_infinite_estimated_weights == 0
        ),
        no_infinite_cutoffs = if (has_cutoff_diagnostic) {
            all(
                !is.na(n_infinite_fitted_cutoffs) &
                    n_infinite_fitted_cutoffs == 0
            )
        } else {
            NA
        },
        any_infinite_estimated = any(
            n_infinite_estimated_weights > 0,
            na.rm = TRUE
        ),
        any_infinite_cutoff = any(
            n_infinite_fitted_cutoffs > 0,
            na.rm = TRUE
        ),
        .groups = "drop"
    )

expected_datasets <- expand_grid(
    setting = names(labels),
    rep_id = seq_len(n_rep_expected)
)

dataset_status <- expected_datasets %>%
    left_join(
        dataset_status,
        by = c("setting", "rep_id")
    ) %>%
    mutate(
        grid_complete = coalesce(grid_complete, FALSE),
        all_weights_finite = coalesce(all_weights_finite, FALSE),
        no_infinite_cutoffs = coalesce(no_infinite_cutoffs, FALSE),
        satisfies_grid =
            grid_complete &
                all_weights_finite &
                (if (has_cutoff_diagnostic) no_infinite_cutoffs else TRUE),
        setting = factor(
            setting,
            levels = names(labels),
            labels = unname(labels)
        )
    )

boundedness_summary <- dataset_status %>%
    group_by(setting) %>%
    summarise(
        N = n(),
        N_complete = sum(grid_complete),
        N_satisfied = sum(satisfies_grid),
        N_not_satisfied = sum(
            grid_complete & !satisfies_grid
        ),
        N_incomplete = sum(!grid_complete),
        .groups = "drop"
    )

boundedness_summary <- boundedness_summary %>%
    arrange(setting)

adaptive_label <- if (adaptive_method == "adaptive_CT") {
    "adaptive-CT"
} else {
    "adaptive-T"
}

latex_table <- c(
    "\\begin{table}[H]",
    "    \\centering",
    "    \\begin{tabular}{lcccccc}",
    "        \\hline",
    "        Setting & 1 & 2 & 3 & 4 & 5 & 6 \\\\",
    "        \\hline",
    paste0(
        "    All finite weights & ",
        paste(boundedness_summary$N_satisfied, collapse = " & "),
        " \\\\"
    ),
    "    \\hline",
    "    \\end{tabular}",
    paste0(
        "    \\caption{Number of simulated datasets (out of 100) ",
        "for which the estimated weights are finite ",
        "and strictly positive on all evaluated test covariates ",
        "for every ",
        if (adaptive_method == "adaptive_CT") {
            "$a \\in \\mathcal{A}_{\\text{weight}} \\cup \\{1\\}$, using the "
        } else {
            "$a \\in \\mathcal{A}_{\\text{weight}}$, using the "
        },
        adaptive_label,
        " method.}"
    ),
    sprintf(
        "    \\label{tab:gp_weight_boundedness_%s%s}",
        if (adaptive_method == "adaptive_CT") "adaptive_CT_" else "",
        fitting_survival_model
    ),
    "\\end{table}"
)

writeLines(
    latex_table,
    file.path(plot_dir, output_name("gp_weight_boundedness_table.tex"))
)

fig_log_mean_log_axis <- make_weight_plot(
    data = plot_data,
    scale_type = "log_mean_log_axis",
    filename = "gp_oracle_vs_estimated_log_mean_weights_log_axis.pdf",
    ylab = "Logarithm of mean weight (log scale)"
)

error_summary <- metrics %>%
    group_by(setting, rep_id, seed) %>%
    summarise(
        max_weight_error = if (n() == length(a_levels) &&
            all(is.finite(theorem6_weight_error))) {
            max(theorem6_weight_error)
        } else {
            NA_real_
        },
        .groups = "drop"
    )

error_summary$setting <- factor(error_summary$setting, levels = names(labels), labels = labels)

p_error <- ggplot(
    error_summary,
    aes(setting, max_weight_error)
) +
    geom_boxplot(
        fill = "#8FB3C9",
        colour = "#244A62",
        na.rm = TRUE
    ) +
    labs(
        x = NULL,
        y = "Maximum weight estimation error"
    ) +
    theme_bw() +
    theme_axes_14 +
    theme(
        axis.text.x = element_text(
            angle = 30,
            hjust = 1
        )
    )

ggsave(
    file.path(
        plot_dir,
        output_name("weight_error_max_by_setting.pdf")
    ),
    p_error,
    width = 10,
    height = 6
)

print("Done")
