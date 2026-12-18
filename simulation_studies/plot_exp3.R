library(ggplot2)
library(dplyr)
library(patchwork)
library(writexl)

fitting_survival_model <- "weibull" # "cox" or "weibull"
fitting_censoring_model <- "weibull" # "cox" or "weibull"

# Select an input directory (the directory where the results used for these plots are saved)
# input_dir <- "inputdirexample"

# Select a plot directory (the directory where you want the results from this script to be saved)
# plot_dir <- "plotdirexample"

start_seed <- 1234
n_rep <- 100
alpha <- 0.1

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

input_file_exp2 <- file.path(input_dir, sprintf(
    "adaptive_comparison_results_exp2_seed%d-%d_%s.rds",
    start_seed, start_seed + n_rep - 1,
    fitting_survival_model
))

results_exp2 <- readRDS(input_file_exp2)

results_exp2 <- results_exp2 %>%
    filter(
        method %in% c(
            "Adaptive-T",
            "Adaptive-CT"
        )
    ) %>%
    mutate(
        method = as.character(method)
    )

input_file_exp3 <- file.path(input_dir, sprintf(
    "adaptive_comparison_results_exp3_HT_seed%d-%d_%s_%s.rds",
    start_seed, start_seed + n_rep - 1,
    fitting_survival_model, fitting_censoring_model
))

results_exp3 <- readRDS(input_file_exp3)

results_exp3 <- results_exp3 %>%
    filter(
        fitting_censoring_model == .env$fitting_censoring_model,
        method %in% c(
            "Adaptive-T-HT",
            "Adaptive-CT-HT"
        )
    ) %>%
    mutate(
        method = as.character(method)
    )

method_order <- c(
    "Adaptive-CT-HT",
    "Adaptive-CT",
    "Adaptive-T-HT",
    "Adaptive-T"
)

results <- bind_rows(
    results_exp2 %>%
        select(setting, method, mean_lpb, coverage),
    results_exp3 %>%
        select(setting, method, mean_lpb, coverage)
) %>%
    mutate(
        method = factor(
            method,
            levels = method_order
        ),
        setting_lab = factor(
            setting,
            levels = 1:6,
            labels = paste("Setting", 1:6)
        )
    )

results_check <- results %>%
    group_by(setting, method) %>%
    summarise(
        n_datasets = n(),
        n_finite_lpb = sum(is.finite(mean_lpb)),
        n_finite_coverage = sum(is.finite(coverage)),
        .groups = "drop"
    )

gui_theme <- theme_bw(base_size = 14) +
    theme(
        strip.background = element_rect(
            fill = "grey85",
            colour = "black"
        ),
        strip.text = element_text(size = 14),
        panel.grid.major = element_line(
            colour = "grey85",
            linewidth = 0.4
        ),
        panel.grid.minor = element_line(
            colour = "grey92",
            linewidth = 0.25
        ),
        axis.title.y = element_blank(),
        legend.position = "none"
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
                labels = paste("Setting", settings)
            )
        )

    plot_lpb <- plot_data %>%
        filter(is.finite(mean_lpb))

    # Mean LPB plot
    p_lpb <- ggplot(
        plot_lpb,
        aes(x = mean_lpb, y = method)
    ) +
        geom_boxplot(
            fill = "white",
            colour = "black",
            width = 0.6,
            outlier.shape = 16,
            outlier.size = 1.5
        ) +
        facet_wrap(~setting_lab, nrow = 1) +
        scale_y_discrete(drop = FALSE) +
        labs(x = "Mean LPB.") +
        gui_theme

    # Empirical coverage plot
    p_cov <- ggplot(
        plot_data,
        aes(x = coverage, y = method)
    ) +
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
        scale_y_discrete(drop = FALSE) +
        labs(x = "Empirical coverage.") +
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

    invisible(figure)
}

make_gui_figure(
    data = results,
    settings = 1:4,
    filename = sprintf(
        paste0("gui_style_exp2_exp3_comparison_settings1-4_T_%s_C_%s_%s.pdf"),
        fitting_survival_model,
        fitting_censoring_model,
        start_seed
    ),
    width = 14,
    height = 8,
    layout = "vertical"
)

make_gui_figure(
    data = results,
    settings = 5:6,
    filename = sprintf(
        paste0("gui_style_exp2_exp3_comparison_settings5-6_T_%s_C_%s_%s.pdf"),
        fitting_survival_model,
        fitting_censoring_model,
        start_seed
    ),
    width = 14,
    height = 5,
    layout = "horizontal"
)

write_xlsx(
    list(
        results = results %>%
            mutate(
                method = as.character(method),
                setting_lab = as.character(setting_lab)
            ),
        diagnostics = results_check %>%
            mutate(
                method = as.character(method)
            )
    ),
    file.path(
        input_dir,
        sprintf(
            paste0("simulation_results_exp2_exp3_comparison_T_%s_C_%s.xlsx"),
            fitting_survival_model,
            fitting_censoring_model
        )
    )
)

print("Done")
