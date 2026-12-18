library(ggplot2)
library(dplyr)
library(tidyr)

# Select a plot directory (the directory where you want the results from this script to be saved)
# plot_dir <- "plotdirexample"

set.seed(1235)
n <- 500
n_train <- 1000
xmin <- 0
xmax <- 4
beta_dgp <- 20 / sqrt(n_train)

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

generate_illustration_data <- function(setting, n) {
    X <- runif(n, min = xmin, max = xmax)

    if (setting == 1) {
        mu <- beta_dgp * X
        sigma <- 2

        C <- rexp(n, rate = 0.1)
    } else if (setting == 2) {
        mu <- ifelse(X > 2, 3, X)
        sigma <- 0.5

        C <- rexp(n, rate = 0.1)
    } else if (setting == 3) {
        mu <- ifelse(X > 2, 2, X)
        sigma <- 0.5

        C <- rexp(n, rate = 0.31 + 0.01 * X)
    } else if (setting == 4) {
        mu <- ifelse(X > 2, 3, 1.5 * X)
        sigma <- 0.5

        C <- exp(
            2 + (2 - X) / 50 + 0.5 * rnorm(n)
        )
    } else {
        stop("Invalid setting.")
    }

    T <- exp(mu + sigma * rnorm(n))

    data.frame(
        X = X,
        T = T,
        C = C,
        setting = setting
    )
}

plot_data <- bind_rows(
    lapply(
        1:4,
        function(s) {
            generate_illustration_data(
                setting = s,
                n = n
            )
        }
    )
)

plot_data$setting <- factor(
    plot_data$setting,
    levels = 1:4,
    labels = paste("Setting", 1:4)
)

plot_data_long <- plot_data %>%
    pivot_longer(
        cols = c(T, C),
        names_to = "type",
        values_to = "time"
    ) %>%
    mutate(
        log_time = log(time),
        type = factor(
            type,
            levels = c("T", "C"),
            labels = c(
                "Survival time",
                "Censoring time"
            )
        )
    ) %>%
    arrange(desc(type))

# figure with log scale

fig <- ggplot(
    plot_data_long,
    aes(
        x = X,
        y = log_time,
        colour = type
    )
) +
    geom_point(
        size = 1.2,
        alpha = 0.7
    ) +
    facet_wrap(
        ~setting,
        nrow = 1,
        scales = "free_y"
    ) +
    scale_colour_manual(
        values = c(
            "Survival time" = "#2878B5",
            "Censoring time" = "#E69F00"
        )
    ) +
    guides(
        colour = guide_legend(
            override.aes = list(size = 4)
        )
    ) +
    scale_x_continuous(
        breaks = seq(0, 4, by = 1)
    ) +
    labs(
        x = expression(X),
        y = "Log-time",
        colour = NULL
    ) +
    theme_bw(base_size = 14) +
    theme(
        legend.position = "bottom",
        legend.text = element_text(size = 14),
        legend.box.spacing = grid::unit(0, "pt"),
        legend.margin = margin(t = 0, b = 0),
        strip.background = element_rect(
            fill = "grey80",
            colour = "grey40"
        ),
        strip.text = element_text(
            size = 14,
            face = "plain"
        ),
        panel.grid.major = element_line(
            colour = "grey88"
        ),
        panel.grid.minor = element_line(
            colour = "grey94"
        ),
        panel.spacing = grid::unit(0.8, "lines")
    )

ggsave(
    filename = file.path(
        plot_dir,
        "gui_figure2_survival_censoring_times_logscale.pdf"
    ),
    plot = fig,
    width = 12,
    height = 3.5,
    device = grDevices::cairo_pdf
)

# figure without log transformation
fig_no_log <- fig +
    aes(y = time) +
    labs(y = "Time")

ggsave(
    filename = file.path(
        plot_dir,
        "gui_figure2_survival_censoring_times.pdf"
    ),
    plot = fig_no_log,
    width = 12,
    height = 3.5,
    device = grDevices::cairo_pdf
)

print("Done")
