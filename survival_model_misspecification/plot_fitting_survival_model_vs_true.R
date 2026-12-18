library(ggplot2)
library(dplyr)
library(tidyr)

fitting_survival_model <- "weibull" # "weibull" or "cox"
adaptive_method <- "adaptive_T" # "adaptive_T" or "adaptive_CT"

# Select an input directory (the directory where the results from run_fitting_survival_model_vs_true.R are saved)
# input_dir <- "inputdirexample"

# Select a plot directory (the directory where you want the results from this script to be saved)
# plot_dir <- "plotdirexample"

results_dir <- file.path(
    input_dir,
    if (fitting_survival_model == "cox") {
        "Cox_diagnostic_results"
    } else {
        "Weibull_diagnostic_results"
    }
)

if (adaptive_method == "adaptive_CT") results_dir <- file.path(results_dir, "adaptive_CT")

model_file <- function(suffix) paste0(fitting_survival_model, "_", suffix)

read_result <- function(suffix) {
    path <- file.path(results_dir, model_file(suffix))
    readRDS(path)
}

if (adaptive_method == "adaptive_CT") plot_dir <- file.path(plot_dir, "adaptive_CT")

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

beta_keep <- c(0.10, 0.125, 0.15, 0.175, 0.20)

setting_labels <- c(
    ld_setting1 = "Setting 1",
    ld_setting2 = "Setting 2",
    ld_setting3 = "Setting 3",
    ld_setting4 = "Setting 4",
    hd_homosc = "Setting 5",
    hd_heterosc = "Setting 6"
)

oracle_data_raw <- read_result("oracle_quantile_errors_r.rds")
uniform_errors_r <- read_result("oracle_uniform_errors_r.rds")

oracle_data_abeta <- oracle_data_raw

oracle_data_abeta$setting <- factor(
    as.character(oracle_data_abeta$setting),
    levels = names(setting_labels),
    labels = unname(setting_labels)
)

plot_data_abeta <- oracle_data_abeta[
    round(oracle_data_abeta$beta_level, 8) %in% beta_keep,
]

plot_data_abeta$beta_label <- factor(
    round(plot_data_abeta$beta_level, 8),
    levels = beta_keep,
    labels = beta_keep
)

fig_quantiles_abeta_box <- ggplot(
    plot_data_abeta,
    aes(x = beta_label)
) +
    geom_boxplot(
        aes(
            y = mean_fitted_quantile,
            fill = "Fitted quantiles",
            colour = "Fitted quantiles"
        ),
        width = 0.60,
        outlier.alpha = 0.35
    ) +
    geom_boxplot(
        aes(
            y = mean_true_quantile,
            fill = "True quantiles",
            colour = "True quantiles"
        ),
        alpha = 0.20,
        width = 0.48,
        outlier.alpha = 0.25
    ) +
    scale_fill_manual(
        name = "",
        values = c(
            "Fitted quantiles" = "#8FB3C9",
            "True quantiles" = "firebrick"
        )
    ) +
    scale_colour_manual(
        name = "",
        values = c(
            "Fitted quantiles" = "#244A62",
            "True quantiles" = "firebrick"
        )
    ) +
    guides(
        colour = "none"
    ) +
    facet_wrap(
        ~setting,
        ncol = 3,
        scales = "free_y"
    ) +
    labs(
        x = expression(beta),
        y = "Mean quantile"
    ) +
    theme_bw(base_size = 14) +
    theme(
        strip.text = element_text(face = "plain"),
        panel.grid.minor = element_blank(),
        legend.position = "bottom"
    )

ggsave(
    file.path(
        plot_dir,
        model_file("abeta_fitted_vs_true_quantiles_boxplots.pdf")
    ),
    plot = fig_quantiles_abeta_box,
    width = 12,
    height = 7
)

plot_data_B <- oracle_data_raw

plot_data_B <- plot_data_B[
    round(plot_data_B$beta_level, 8) %in% beta_keep,
]

plot_data_B$setting <- factor(
    as.character(plot_data_B$setting),
    levels = names(setting_labels),
    labels = unname(setting_labels)
)

plot_data_B$beta_label <- factor(
    round(plot_data_B$beta_level, 8),
    levels = beta_keep,
    labels = beta_keep
)

fig_sup_B <- ggplot(
    plot_data_B,
    aes(
        x = beta_label,
        y = scaled_sup_error
    )
) +
    geom_boxplot(
        fill = "#8FB3C9",
        colour = "#244A62",
        width = 0.6,
        outlier.alpha = 0.35
    ) +
    facet_wrap(
        ~setting,
        ncol = 3,
        scales = "free_y"
    ) +
    labs(
        x = expression(beta),
        y = "B-scaled supremum absolute quantile error"
    ) +
    theme_bw(base_size = 14) +
    theme(
        strip.text = element_text(face = "plain"),
        panel.grid.minor = element_blank()
    )

ggsave(
    file.path(
        plot_dir,
        model_file("abeta_B_scaled_supremum_errors.pdf")
    ),
    plot = fig_sup_B,
    width = 12,
    height = 7
)

# Filter out results for r=0.1
summary_B <- uniform_errors_r %>%
    filter(abs(r - 0.1) < 1e-8) %>%
    group_by(setting) %>%
    summarise(
        Min = min(scaled_sup_error),
        Mean = mean(scaled_sup_error),
        Max = max(scaled_sup_error),
        .groups = "drop"
    ) %>%
    mutate(Setting = match(as.character(setting), names(setting_labels))) %>%
    arrange(Setting)

table_rows <- sprintf(
    "%d & %s & %s & %s \\\\",
    summary_B$Setting,
    sprintf("%.3f", summary_B$Min),
    sprintf("%.3f", summary_B$Mean),
    sprintf("%.3f", summary_B$Max)
)

latex_table <- c(
    "\\begin{table}[H]",
    "    \\centering",
    "    \\begin{tabular}{lccc}",
    "        \\hline",
    "        Setting & Min & Mean & Max \\\\",
    "        \\hline",
    table_rows,
    "        \\hline",
    "    \\end{tabular}",
    paste0(
        "    \\caption{Summary of the B-scaled uniform quantile estimation error estimated as ",
        if (adaptive_method == "adaptive_CT") {
            "\\eqref{eq:estimated_q_error_CT}"
        } else {
            "\\eqref{eq:estimated_q_error}"
        }, paste0(" across 100 simulated datasets for each setting"),
        if (adaptive_method == "adaptive_CT") {
            ", using the adaptive-CT method."
        } else {
            "."
        },
        "}"
    ),
    paste0("\\label{tab:", if (adaptive_method == "adaptive_CT") "adaptive_CT_" else "", fitting_survival_model, "_abeta_B_scaled_uniform_errors}"),
    "\\end{table}"
)

tex_path <- file.path(
    plot_dir,
    model_file("abeta_B_scaled_uniform_errors_table.tex")
)

writeLines(latex_table, tex_path)

condition_results <- uniform_errors_r %>%
    mutate(
        setting = factor(
            as.character(setting),
            levels = names(setting_labels),
            labels = unname(setting_labels)
        ),
        satisfied = !is.na(scaled_sup_error) &
            scaled_sup_error <= r
    ) %>%
    group_by(setting, r) %>%
    summarise(
        N_satisfied = sum(satisfied),
        .groups = "drop"
    )

table_wide <- condition_results %>%
    mutate(
        setting = sub("Setting ", "", as.character(setting)),
        result = N_satisfied
    ) %>%
    select(r, setting, result) %>%
    pivot_wider(
        names_from = setting,
        values_from = result
    ) %>%
    arrange(as.numeric(r))

table_wide <- table_wide %>%
    select(r, all_of(as.character(1:6)))

table_rows <- apply(
    table_wide,
    1,
    function(row) {
        paste0(
            paste(row, collapse = " & "),
            " \\\\"
        )
    }
)

latex_table <- c(
    "\\begin{table}[H]",
    "    \\centering",
    "    \\begin{tabular}{lcccccc}",
    "        \\hline",
    "        $r$ & Setting 1 & Setting 2 & Setting 3 & Setting 4 & Setting 5 & Setting 6 \\\\",
    "        \\hline",
    paste0("        ", table_rows),
    "        \\hline",
    "    \\end{tabular}",
    paste0(
        paste0("    \\caption{Number of simulated datasets (out of 100) satisfying "),
        if (adaptive_method == "adaptive_CT") {
            "\\eqref{eq:estimated_q_error_CT}"
        } else {
            "\\eqref{eq:estimated_q_error}"
        },
        " $\\leq r$ for each simulation setting",
        if (adaptive_method == "adaptive_CT") {
            ", using the adaptive-CT method."
        } else {
            "."
        },
        "}"
    ),
    paste0("    \\label{tab:", if (adaptive_method == "adaptive_CT") "adaptive_CT_" else "", fitting_survival_model, "_quantile_error_condition_r}"),
    "\\end{table}"
)

tex_path <- file.path(
    plot_dir,
    model_file("quantile_error_condition_r_table.tex")
)

writeLines(latex_table, tex_path)

print("Done")
