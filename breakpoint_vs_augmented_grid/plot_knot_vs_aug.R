library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)

# Select an input directory (the directory where the results from run_knot_vs_aug.R are saved)
# input_dir <- "inputdirexample"

# Select a plot directory (the directory where you want the results from this script to be saved)
# plot_dir <- "plotdirexample"

file <- readRDS(file.path(input_dir, "results_knot_aug_seed1-100.rds"))

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

difference_tol <- 1e-10

setting_order <- c(
    "ld_setting1", "ld_setting2", "ld_setting3",
    "ld_setting4", "hd_homosc", "hd_heterosc"
)

setting_labels <- paste("Setting", 1:6)
all_train_sizes <- c(50, 100, 500, 1000)
all_calib_sizes <- c(50, 100, 500, 1000)
selected_train_sizes <- c(50, 1000)

if (!"status" %in% names(file)) file$status <- "success"

raw <- mutate(file, status = as.character(status))

key <- c("setting", "seed", "n_train", "n_calib", "n_test")
duplicate_runs <- raw %>%
    count(across(all_of(key))) %>%
    filter(n > 1)
if (nrow(duplicate_runs)) {
    raw <- raw %>% distinct(across(all_of(key)), .keep_all = TRUE)
}

data <- raw %>%
    mutate(
        setting = factor(setting, levels = setting_order, labels = setting_labels),
        valid_pair = status == "success" & is.finite(a_knot) & is.finite(a_aug) &
            is.finite(coverage_knot) & is.finite(coverage_augmented)
    )

make_actual_boxplot <- function(data, knot_var, augmented_var,
                                ylab, filename, setting_filter = NULL,
                                log_scale = FALSE, max_mean_lpb = 1000,
                                train_sizes = c(50, 100, 500, 1000)) {
    if (knot_var == "mean_lpb_knot") {
        data <- data %>%
            filter(
                is.finite(mean_lpb_knot),
                is.finite(mean_lpb_augmented),
                mean_lpb_knot <= max_mean_lpb,
                mean_lpb_augmented <= max_mean_lpb
            )
    }

    df <- data %>%
        filter(valid_pair) %>%
        select(
            setting, n_train, n_calib,
            all_of(c(knot_var, augmented_var))
        ) %>%
        pivot_longer(
            cols = all_of(c(knot_var, augmented_var)),
            names_to = "Method",
            values_to = "Value"
        ) %>%
        mutate(
            Method = factor(
                Method,
                levels = c(knot_var, augmented_var),
                labels = c("Breakpoint-grid", "Augmented-grid")
            ),
            n_train = factor(n_train, levels = train_sizes),
            n_calib = factor(n_calib, levels = all_calib_sizes)
        )

    if (!is.null(setting_filter)) {
        df <- df %>%
            filter(as.character(setting) == setting_filter)
        df <- df %>%
            filter(as.character(n_train) %in% as.character(train_sizes)) %>%
            mutate(n_train = droplevels(n_train))
    }

    df <- df %>% filter(
        is.finite(Value),
        if (log_scale) Value > 0 else TRUE
    )

    p <- ggplot(
        df,
        aes(
            x = n_calib,
            y = Value,
            fill = Method
        )
    ) +
        geom_boxplot(
            position = position_dodge(width = 0.8),
            width = 0.65,
            outlier.alpha = 0.35,
            outlier.size = 0.7
        ) +
        facet_grid(n_train ~ setting) +
        scale_fill_brewer(palette = "Set2") +
        labs(
            x = "Calibration sample size",
            y = if (log_scale) paste0(ylab, " (log scale)") else ylab,
            fill = "Method"
        ) +
        theme_bw(base_size = 14) +
        theme(
            strip.text = element_text(face = "plain"),
            legend.position = "bottom",
            legend.title = element_text(size = 14),
            legend.text = element_text(size = 14),
            legend.key.size = unit(1.2, "lines"),
            axis.title.x = element_text(size = 14),
            axis.title.y = element_text(size = 14),
            axis.text.x = element_text(size = 14),
            axis.text.y = element_text(size = 14),
            panel.grid.minor = element_blank()
        )
    if (log_scale) {
        p <- p + scale_y_log10()
    }

    if (knot_var == "coverage_knot" && !log_scale) {
        p <- p +
            geom_hline(
                yintercept = 0.9,
                linetype = "dashed",
                colour = "red",
                linewidth = 0.7
            )
    }

    if (!is.null(setting_filter)) {
        p <- p +
            theme(
                strip.text.x = element_blank(),
                strip.background.x = element_blank()
            )
    }

    p <- cowplot::ggdraw() +
        cowplot::draw_plot(
            p,
            x = 0,
            y = 0,
            width = 0.97,
            height = 1
        ) +
        cowplot::draw_label(
            "Training sample size",
            x = 0.98,
            y = 0.5,
            angle = 270,
            size = 14
        )

    ggsave(
        file.path(plot_dir, paste0(filename, ".pdf")),
        p,
        width = if (is.null(setting_filter)) 15 else 9,
        height = 8
    )

    return(p)
}

make_absolute_difference_boxplot <- function(
  data, knot_var, augmented_var,
  ylab, filename,
  setting_filter = NULL,
  log_scale = FALSE,
  max_mean_lpb = 1000,
  train_sizes = c(50, 100, 500, 1000)
) {
    df <- data %>%
        filter(valid_pair)

    if (knot_var == "mean_lpb_knot") {
        df <- df %>%
            filter(
                is.finite(mean_lpb_knot),
                is.finite(mean_lpb_augmented),
                mean_lpb_knot <= max_mean_lpb,
                mean_lpb_augmented <= max_mean_lpb
            )
    }

    df <- df %>%
        mutate(
            abs_difference = abs(.data[[knot_var]] - .data[[augmented_var]]),
            n_train = factor(n_train, levels = train_sizes),
            n_calib = factor(n_calib, levels = all_calib_sizes)
        )

    if (!is.null(setting_filter)) {
        df <- df %>%
            filter(as.character(setting) == setting_filter)
        df <- df %>%
            filter(as.character(n_train) %in% as.character(train_sizes)) %>%
            mutate(n_train = droplevels(n_train))
    }

    df <- df %>%
        filter(is.finite(abs_difference))

    df <- df %>%
        mutate(abs_difference = if_else(abs_difference < difference_tol, 0, abs_difference))

    if (log_scale) {
        df <- df %>%
            filter(abs_difference > 0)
    }

    p <- ggplot(
        df,
        aes(
            x = n_calib,
            y = abs_difference
        )
    ) +
        geom_boxplot(
            fill = "#8FB3C9",
            colour = "#244A62",
            width = 0.65,
            outlier.alpha = 0.35,
            outlier.size = 0.7
        ) +
        facet_grid(n_train ~ setting) +
        labs(
            x = "Calibration sample size",
            y = if (log_scale) {
                paste0(ylab, " (log scale)")
            } else {
                ylab
            }
        ) +
        theme_bw(base_size = 14) +
        theme(
            strip.text = element_text(face = "plain"),
            legend.position = "none",
            panel.grid.minor = element_blank(),
            axis.title.x = element_text(size = 14),
            axis.title.y = element_text(size = 14),
            axis.text.x = element_text(size = 14),
            axis.text.y = element_text(size = 14)
        )

    if (log_scale) {
        p <- p + scale_y_log10()
    }

    if (!is.null(setting_filter)) {
        p <- p +
            theme(
                strip.text.x = element_blank(),
                strip.background.x = element_blank()
            )
    }

    p <- cowplot::ggdraw() +
        cowplot::draw_plot(
            p,
            x = 0,
            y = 0,
            width = 0.94,
            height = 1
        ) +
        cowplot::draw_label(
            "Training sample size",
            x = 0.95,
            y = 0.5,
            angle = 270,
            size = 14
        )

    # Save
    ggsave(
        file.path(plot_dir, paste0(filename, ".pdf")),
        p,
        width = if (is.null(setting_filter)) 15 else 9,
        height = 8
    )

    return(p)
}

metrics <- list(
    list(
        name = "cutoff",
        knot = "a_knot",
        augmented = "a_aug",
        ylab = "Selected adaptive cutoff",
        absolute_ylab = "Absolute difference in selected adaptive cutoff",
        description = "selected adaptive cutoff parameter",
        symbol = "\\widehat a",
        actual_filename = "03_actual_cutoff",
        absolute_filename = "03_absolute_cutoff",
        figure_label = "fig:03_piecewise_alpha_investigation_comparison"
    ),
    list(
        name = "coverage",
        knot = "coverage_knot",
        augmented = "coverage_augmented",
        ylab = "Empirical coverage",
        absolute_ylab = "Absolute difference in empirical coverage",
        description = "empirical coverage",
        symbol = "\\widehat{\\mathrm{Cov}}",
        actual_filename = "07a_actual_coverage",
        absolute_filename = "07a_absolute_coverage",
        figure_label = "fig:07a_piecewise_alpha_investigation_comparison"
    ),
    list(
        name = "mean_lpb",
        knot = "mean_lpb_knot",
        augmented = "mean_lpb_augmented",
        ylab = "Mean LPB",
        absolute_ylab = "Absolute difference in mean LPB",
        description = "mean LPB",
        symbol = "\\overline L",
        actual_filename = "07b_actual_mean_lpb",
        absolute_filename = "07b_absolute_mean_lpb",
        figure_label = "fig:07b_piecewise_alpha_investigation_comparison"
    )
)

for (metric in metrics) {
    use_log <- metric$knot == "mean_lpb_knot"
    make_actual_boxplot(
        data,
        knot_var = metric$knot,
        augmented_var = metric$augmented,
        ylab = metric$ylab,
        filename = paste0(metric$actual_filename, "_all_settings_", if (use_log) "log" else "linear"),
        log_scale = use_log
    )
    make_actual_boxplot(
        data,
        knot_var = metric$knot,
        augmented_var = metric$augmented,
        ylab = metric$ylab,
        filename = paste0(metric$actual_filename, "_setting3_linear"),
        setting_filter = "Setting 3",
        train_sizes = selected_train_sizes,
        log_scale = FALSE
    )
}

for (metric in metrics) {
    make_absolute_difference_boxplot(
        data,
        knot_var = metric$knot,
        augmented_var = metric$augmented,
        ylab = metric$absolute_ylab,
        filename = paste0(metric$absolute_filename, "_all_settings_log"),
        log_scale = TRUE
    )
    make_absolute_difference_boxplot(
        data,
        knot_var = metric$knot,
        augmented_var = metric$augmented,
        ylab = metric$absolute_ylab,
        filename = paste0(metric$absolute_filename, "_setting3_log"),
        setting_filter = "Setting 3",
        train_sizes = selected_train_sizes,
        log_scale = TRUE
    )
}

make_nonzero_summary <- function(
  data, knot_var, augmented_var,
  setting_filter = NULL,
  max_mean_lpb = 1000
) {
    df <- data %>%
        filter(valid_pair)

    if (knot_var == "mean_lpb_knot") {
        df <- df %>%
            filter(
                is.finite(mean_lpb_knot),
                is.finite(mean_lpb_augmented),
                mean_lpb_knot <= max_mean_lpb,
                mean_lpb_augmented <= max_mean_lpb
            )
    }

    if (!is.null(setting_filter)) {
        df <- df %>%
            filter(as.character(setting) == setting_filter, n_train %in% selected_train_sizes)
    }

    df %>%
        mutate(
            abs_difference = abs(
                .data[[knot_var]] - .data[[augmented_var]]
            ),
            abs_difference = if_else(abs_difference < difference_tol, 0, abs_difference)
        ) %>%
        filter(is.finite(abs_difference)) %>%
        group_by(setting, n_train, n_calib) %>%
        summarise(
            n_nonzero = sum(abs_difference > 0),
            .groups = "drop"
        )
}

save_nonzero_tex <- function(
  summary_df, filename, caption, label
) {
    single_setting <- n_distinct(summary_df$setting) == 1

    df <- summary_df %>%
        mutate(
            setting = as.character(setting),
            cell = as.character(n_nonzero)
        )

    if (single_setting) {
        wide <- df %>%
            select(n_train, n_calib, cell) %>%
            pivot_wider(
                names_from = n_calib,
                values_from = cell,
                names_prefix = "calib_"
            ) %>%
            arrange(n_train)

        calib_cols <- paste0(
            "calib_", all_calib_sizes
        )

        for (col in calib_cols) {
            if (!col %in% names(wide)) {
                wide[[col]] <- NA_character_
            }
        }

        lines <- c(
            "\\begin{table}[H]",
            "\\centering",
            "\\small",
            "\\begin{tabular}{lcccc}",
            "\\hline",
            paste0(
                "$|\\mathcal I_1| \\backslash |\\mathcal I_2|$ & ",
                paste(all_calib_sizes, collapse = " & "),
                " \\\\"
            ),
            "\\hline"
        )

        for (i in seq_len(nrow(wide))) {
            values <- vapply(
                calib_cols,
                function(col) {
                    value <- wide[[col]][i]
                    if (is.na(value)) "--" else value
                },
                character(1)
            )

            row <- paste(
                c(wide$n_train[i], values),
                collapse = " & "
            )

            lines <- c(
                lines,
                paste0(row, " \\\\")
            )
        }
    } else {
        wide <- df %>%
            select(n_train, n_calib, setting, cell) %>%
            pivot_wider(
                names_from = setting,
                values_from = cell
            ) %>%
            arrange(n_train, n_calib)

        setting_cols <- paste("Setting", 1:6)

        for (col in setting_cols) {
            if (!col %in% names(wide)) {
                wide[[col]] <- NA_character_
            }
        }

        lines <- c(
            "\\begin{table}[H]",
            "\\centering",
            "\\small",
            "\\begin{tabular}{llcccccc}",
            "\\hline",
            paste0(
                "$|\\mathcal I_1|$ & ",
                "$|\\mathcal I_2|$ & ",
                paste(setting_cols, collapse = " & "),
                " \\\\"
            ),
            "\\hline"
        )

        previous_n_train <- NA_integer_

        for (i in seq_len(nrow(wide))) {
            if (!is.na(previous_n_train) &&
                wide$n_train[i] != previous_n_train) {
                lines <- c(lines, "\\hline")
            }

            values <- vapply(
                setting_cols,
                function(col) {
                    value <- wide[[col]][i]
                    if (is.na(value)) "--" else value
                },
                character(1)
            )

            row <- paste(
                c(
                    wide$n_train[i],
                    wide$n_calib[i],
                    values
                ),
                collapse = " & "
            )

            lines <- c(
                lines,
                paste0(row, " \\\\")
            )

            previous_n_train <- wide$n_train[i]
        }
    }

    lines <- c(
        lines,
        "\\hline",
        "\\end{tabular}",
        paste0("\\caption{", caption, "}"),
        paste0("\\label{", label, "}"),
        "\\end{table}"
    )

    writeLines(
        lines,
        con = file.path(
            plot_dir,
            paste0(filename, ".tex")
        )
    )
}

for (metric in metrics) {
    summary_all <- make_nonzero_summary(
        data,
        knot_var = metric$knot,
        augmented_var = metric$augmented
    )

    save_nonzero_tex(
        summary_all,
        filename = paste0("nonzero_absolute_", metric$name, "_all_settings"),
        caption = paste0(
            "Number of datasets (out of 100) exhibiting a nonzero absolute difference ",
            "in ", metric$description,
            " between the breakpoint-grid and augmented-grid approaches, for the adaptive-T method. "
        ),
        label = paste0("tab:nonzero_", metric$name, "_all")
    )

    summary_setting3 <- make_nonzero_summary(
        data,
        knot_var = metric$knot,
        augmented_var = metric$augmented,
        setting_filter = "Setting 3"
    )

    save_nonzero_tex(
        summary_setting3,
        filename = paste0("nonzero_absolute_", metric$name, "_setting3"),
        caption = paste0(
            "Number of datasets (out of 100) exhibiting a nonzero absolute difference ",
            "in ", metric$description,
            " for Setting 3, for the adaptive-T method."
        ),
        label = paste0("tab:nonzero_", metric$name, "_setting3")
    )
}

find_extreme_datasets <- function(
  data,
  knot_var,
  augmented_var,
  setting3_only = FALSE,
  max_mean_lpb = 1000
) {
    df <- data %>%
        filter(
            valid_pair,
            is.finite(.data[[knot_var]]),
            is.finite(.data[[augmented_var]])
        )

    if (knot_var == "mean_lpb_knot") {
        df <- df %>%
            filter(
                mean_lpb_knot <= max_mean_lpb,
                mean_lpb_augmented <= max_mean_lpb
            )
    }

    if (setting3_only) {
        df <- df %>%
            filter(
                as.character(setting) == "Setting 3",
                n_train %in% selected_train_sizes
            )
    }

    df <- df %>%
        mutate(
            abs_difference = abs(.data[[knot_var]] - .data[[augmented_var]]),
            abs_difference = if_else(abs_difference < difference_tol, 0, abs_difference)
        )

    group_vars <- if (setting3_only) {
        c("n_train", "n_calib")
    } else {
        c("setting", "n_train", "n_calib")
    }

    df %>%
        group_by(across(all_of(group_vars))) %>%
        arrange(desc(abs_difference), seed, .by_group = TRUE) %>%
        slice_head(n = 1) %>%
        ungroup() %>%
        transmute(
            setting = as.character(setting),
            n_train,
            n_calib,
            seed,
            knot = .data[[knot_var]],
            augmented = .data[[augmented_var]],
            abs_difference
        ) %>%
        arrange(setting, n_train, n_calib)
}

save_extreme_tex <- function(
  df,
  filename,
  caption,
  label,
  metric_symbol,
  setting3_only = FALSE
) {
    fmt <- function(x) {
        sprintf("%.4f", x)
    }

    headers <- c(
        "$|\\mathcal I_1|$",
        "$|\\mathcal I_2|$",
        "Seed",
        paste0("$", metric_symbol, "_{\\mathrm{knot}}$"),
        paste0("$", metric_symbol, "_{\\mathrm{aug}}$"),
        paste0(
            "$|", metric_symbol, "_{\\mathrm{knot}}",
            "-", metric_symbol, "_{\\mathrm{aug}}|$"
        )
    )

    if (!setting3_only) {
        headers <- c("Setting", headers)
    }

    alignment <- if (setting3_only) {
        "lllrrr"
    } else {
        "llllrrr"
    }

    if (setting3_only) {
        lines <- c(
            "\\begin{table}[H]",
            "\\centering",
            "\\small",
            paste0("\\begin{tabular}{", alignment, "}"),
            "\\hline",
            paste0(paste(headers, collapse = " & "), " \\\\"),
            "\\hline"
        )
    } else {
        lines <- c(
            "{\\small",
            paste0("\\begin{longtable}{", alignment, "}"),
            paste0("\\caption{", caption, "}"),
            paste0("\\label{", label, "}\\\\"),
            "\\hline",
            paste0(paste(headers, collapse = " & "), " \\\\"),
            "\\hline",
            "\\endfirsthead",
            "\\endhead"
        )
    }

    previous_setting <- NA_character_
    previous_train <- NA_integer_

    for (i in seq_len(nrow(df))) {
        current_setting <- df$setting[i]
        current_train <- df$n_train[i]

        if (i > 1) {
            if ((!setting3_only &&
                current_setting != previous_setting) ||
                current_train != previous_train) {
                lines <- c(lines, "\\hline")
            }
        }

        row_values <- c(
            df$n_train[i],
            df$n_calib[i],
            df$seed[i],
            fmt(df$knot[i]),
            fmt(df$augmented[i]),
            fmt(df$abs_difference[i])
        )

        if (!setting3_only) {
            row_values <- c(current_setting, row_values)
        }

        lines <- c(lines, paste0(paste(row_values, collapse = " & "), " \\\\"))

        previous_setting <- current_setting
        previous_train <- current_train
    }

    if (setting3_only) {
        lines <- c(
            lines,
            "\\hline",
            "\\end{tabular}",
            paste0("\\caption{", caption, "}"),
            paste0("\\label{", label, "}"),
            "\\end{table}"
        )
    } else {
        lines <- c(
            lines,
            "\\hline",
            "\\end{longtable}",
            "}"
        )
    }

    writeLines(lines, con = file.path(plot_dir, paste0(filename, ".tex")))
}

for (metric in metrics) {
    for (setting3_only in c(TRUE, FALSE)) {
        suffix <- if (setting3_only) {
            "setting3"
        } else {
            "all_settings"
        }

        extreme_df <- find_extreme_datasets(
            data = data,
            knot_var = metric$knot,
            augmented_var = metric$augmented,
            setting3_only = setting3_only
        )

        caption <- paste0(
            "Datasets exhibiting the largest absolute difference ",
            "in the ",
            metric$description,
            " between the breakpoint-grid and augmented-grid ",
            "approaches for each combination of training and ",
            "calibration sample sizes",
            if (setting3_only) {
                paste0(
                    " considered in Figure \\ref{",
                    metric$figure_label,
                    "} for Setting 3, for the adaptive-T method."
                )
            } else {
                " across all six settings, for the adaptive-T method."
            }
        )

        filename <- paste0("extreme_absolute_", metric$name, "_", suffix)

        save_extreme_tex(
            df = extreme_df,
            filename = filename,
            caption = caption,
            label = paste0("tab:", filename),
            metric_symbol = metric$symbol,
            setting3_only = setting3_only
        )
    }
}

print("Done")
