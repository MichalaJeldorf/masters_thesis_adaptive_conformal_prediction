library(ggplot2)
library(dplyr)
library(patchwork)
library(writexl)

fitting_survival_model <- "weibull" # "cox" or "weibull"
experiment <- 1 # 1 or 2

grid <- "breakpoint" # "breakpoint" or "fine" (only relevant for Experiment 1)
gui_setting <- 4 # 3 or 4 (only relevant for Experiment 1)

# Select an input directory (the directory where the results used for these plots are saved)
# input_dir <- "inputdirexample"

# Select a plot directory (the directory where you want the results from this script to be saved)
# plot_dir <- "plotdirexample"

start_seed <- 1234
n_rep <- 100
alpha <- 0.1

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

if (experiment == 1) {
    file <- sprintf(
        "adaptive_comparison_results_exp1_gui%d_seed%d-%d_%s_%s",
        gui_setting,
        start_seed, start_seed + n_rep - 1,
        fitting_survival_model, grid
    )
} else {
    file <- sprintf(
        "adaptive_comparison_results_exp2_seed%d-%d_%s",
        start_seed, start_seed + n_rep - 1,
        fitting_survival_model
    )
}

input_file <- file.path(input_dir, paste0(file, ".rds"))
results <- readRDS(input_file)
writexl::write_xlsx(results, file.path(input_dir, paste0(file, ".xlsx")))

no_conformal_method <- if (fitting_survival_model == "weibull") "Weibull" else "Cox"

method_order <- if (experiment == 1) {
    c("Adaptive-CT", "Adaptive-T")
} else {
    c("Adaptive-CT", "Adaptive-T", "Fixed", "Baseline", no_conformal_method)
}

setting_levels <- if (experiment == 1) 1:4 else 1:6

setting_prefix <- if (experiment == 1) "Scenario" else "Setting"

if (experiment == 1 && "scenario" %in% names(results)) {
    results$setting <- results$scenario
}

results <- results %>%
    mutate(
        method = recode(
            method,
            "fixed-conformal" = "Fixed",
            "baseline-conformal" = "Baseline"
        )
    )

results <- results %>%
    mutate(
        setting_lab = factor(
            setting,
            levels = setting_levels,
            labels = paste(setting_prefix, setting_levels)
        ),
        method = factor(method, levels = method_order)
    ) %>%
    filter(!is.na(method))

gui_theme <- theme_bw(base_size = 14) +
    theme(
        strip.background = element_rect(fill = "grey85", colour = "black"),
        strip.text = element_text(size = 14),
        panel.grid.major = element_line(colour = "grey85", linewidth = 0.4),
        panel.grid.minor = element_line(colour = "grey92", linewidth = 0.25),
        axis.title.y = element_blank(), legend.position = "none"
    )

make_gui_figure <- function(data, settings, filename,
                            width = 14, height = 8,
                            layout = "vertical") {
    plot_data <- data %>%
        filter(setting %in% settings) %>%
        mutate(
            setting_lab = factor(
                setting,
                levels = settings,
                labels = paste(setting_prefix, settings)
            )
        )

    plot_lpb <- plot_data %>%
        filter(is.finite(mean_lpb))

    # Coverage plot
    p_cov <- ggplot(plot_data, aes(x = coverage, y = method)) +
        geom_vline(
            xintercept = 1 - alpha,
            colour = "red",
            linetype = "dashed"
        ) +
        geom_boxplot(
            fill = "white",
            colour = "black",
            width = 0.6,
            outlier.shape = 16,
            outlier.size = 1.5
        ) +
        facet_wrap(~setting_lab, nrow = 1) +
        labs(x = "Empirical coverage.", y = NULL) +
        gui_theme

    # Mean LPB plot
    p_lpb <- ggplot(plot_lpb, aes(x = mean_lpb, y = method)) +
        geom_boxplot(
            fill = "white",
            colour = "black",
            width = 0.6,
            outlier.shape = 16,
            outlier.size = 1.5
        ) +
        facet_wrap(~setting_lab, nrow = 1) +
        labs(x = "Mean LPB.", y = NULL) +
        gui_theme

    if (layout == "horizontal") {
        figure <- p_lpb | p_cov
    } else {
        figure <- p_lpb / p_cov
    }

    ggsave(
        file.path(plot_dir, filename),
        plot = figure,
        width = width,
        height = height,
        device = "pdf"
    )
}

if (experiment == 1) {
    make_gui_figure(
        data = results,
        settings = 1:4,
        filename = sprintf(
            "gui_style_exp1_gui%d_%d-%d_%s_%s.pdf",
            gui_setting,
            start_seed, start_seed + n_rep - 1,
            fitting_survival_model, grid
        )
    )
} else {
    make_gui_figure(
        data = results,
        settings = 1:4,
        filename = sprintf(
            "gui_style_exp2_settings1-4_%d-%d_%s.pdf",
            start_seed, start_seed + n_rep - 1,
            fitting_survival_model
        )
    )

    make_gui_figure(
        data = results,
        settings = 5:6,
        filename = sprintf(
            "gui_style_exp2_settings5-6_%d-%d_%s.pdf",
            start_seed, start_seed + n_rep - 1,
            fitting_survival_model
        ),
        height = 5,
        layout = "horizontal"
    )
}

print("Done")
