library(ggplot2)

resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  file_idx <- grep(file_arg, args)
  if (length(file_idx) > 0) {
    return(dirname(normalizePath(sub(file_arg, "", args[file_idx[1]]))))
  }
  normalizePath(getwd())
}

SCRIPT_DIR <- resolve_script_dir()
OUTPUT_DIR <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs_sparse"))
METRICS_FILE <- Sys.getenv(
  "PAPER_METRICS_FILE",
  unset = file.path(OUTPUT_DIR, "solver_targeted_final_metrics_seed20260321.csv")
)

if (!file.exists(METRICS_FILE)) {
  stop(sprintf("Metrics file not found: %s", METRICS_FILE))
}

load_targeted_metrics <- function(path) {
  metrics_df <- read.csv(path, stringsAsFactors = FALSE)
  metrics_df$curve_label <- metrics_df$method_curve
  metrics_df$curve_label[metrics_df$method_curve == "new_PN"] <- "new_PN"
  metrics_df$curve_label[grepl("^super_aggressive_PN", metrics_df$method_curve)] <- "super_aggressive_PN"
  metrics_df$curve_label[metrics_df$method_curve == "PG_new_1000_200_1e-4"] <- "new_PG"
  metrics_df$curve_label[metrics_df$method_curve == "PG_aggressive_5000_1_1e-4"] <- "aggressive_PG"
  metrics_df <- metrics_df[
    metrics_df$curve_label %in% c("new_PN", "super_aggressive_PN", "new_PG", "aggressive_PG"),
    ,
    drop = FALSE
  ]

  metrics_df$display_solver <- metrics_df$curve_label
  metrics_df$display_solver[metrics_df$curve_label == "new_PN"] <- "Legacy_PN"
  metrics_df$display_solver[metrics_df$curve_label == "super_aggressive_PN"] <- "Agressive_PN"
  metrics_df$display_solver[metrics_df$curve_label == "new_PG"] <- "Legacy_PG"
  metrics_df$display_solver[metrics_df$curve_label == "aggressive_PG"] <- "Agressive_PG"
  metrics_df$display_solver <- factor(
    metrics_df$display_solver,
    levels = c("Legacy_PN", "Agressive_PN", "Legacy_PG", "Agressive_PG")
  )

  metrics_df
}

separate_kappa_plot_theme <- function() {
  theme_minimal(base_size = 18, base_family = "Times New Roman") +
    theme(
      text = element_text(family = "Times New Roman"),
      plot.title = element_text(size = 32, face = "bold"),
      axis.title = element_text(size = 28),
      axis.text = element_text(size = 24, color = "black"),
      legend.title = element_text(size = 24),
      legend.text = element_text(size = 22),
      legend.position = "none",
      panel.grid.minor = element_blank()
    )
}

legend_only_plot_theme <- function() {
  theme_void(base_size = 18, base_family = "Times New Roman") +
    theme(
      text = element_text(family = "Times New Roman"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(size = 24),
      legend.text = element_text(size = 22),
      legend.key.width = unit(1.3, "cm"),
      legend.key.height = unit(0.8, "cm"),
      plot.margin = margin(4, 4, 4, 4)
    )
}

write_separate_kappa_legend <- function(output_dir, solver_colors, solver_shapes) {
  legend_df <- data.frame(
    display_solver = factor(
      c("Legacy_PN", "Agressive_PN", "Legacy_PG", "Agressive_PG"),
      levels = c("Legacy_PN", "Agressive_PN", "Legacy_PG", "Agressive_PG")
    ),
    x = seq_len(4),
    y = rep(1, 4)
  )

  p <- ggplot(
    legend_df,
    aes(x = x, y = y, color = display_solver, shape = display_solver)
  ) +
    geom_point(size = 5, stroke = 1.5) +
    scale_color_manual(values = solver_colors, drop = FALSE) +
    scale_shape_manual(values = solver_shapes, drop = FALSE) +
    guides(
      color = guide_legend(
        title = "Solver",
        nrow = 1,
        byrow = TRUE,
        override.aes = list(size = 5, stroke = 1.5)
      ),
      shape = "none"
    ) +
    labs(color = "Solver", shape = "Solver") +
    legend_only_plot_theme()

  ggsave(
    file.path(output_dir, "solver_targeted_final_separate_kappa_legend_seed20260321.png"),
    p,
    width = 10.5,
    height = 1.8,
    dpi = 400,
    bg = "white"
  )
}

write_separate_kappa_plots <- function(metrics_df, output_dir) {
  solver_colors <- c(
    "Legacy_PN" = "#ff8c00",
    "Agressive_PN" = "#1f77b4",
    "Legacy_PG" = "#d62728",
    "Agressive_PG" = "#1b7f3b"
  )
  solver_shapes <- c(
    "Legacy_PN" = 19,
    "Agressive_PN" = 1,
    "Legacy_PG" = 3,
    "Agressive_PG" = 4
  )

  write_separate_kappa_legend(output_dir, solver_colors, solver_shapes)

  metric_specs <- list(
    list(
      y_col = "penalized_objective_profiled",
      title_prefix = "Terminate penalized training loss",
      y_lab = "Terminate penalized training loss",
      file_prefix = "solver_targeted_final_all_loss"
    ),
    list(
      y_col = "elapsed_time_sec",
      title_prefix = "Elapsed time",
      y_lab = "Elapsed time (seconds)",
      file_prefix = "solver_targeted_final_all_time"
    ),
    list(
      y_col = "outer_iters",
      title_prefix = "Outer iterations",
      y_lab = "Outer iterations",
      file_prefix = "solver_targeted_final_all_outer"
    )
  )

  for (kappa_value in sort(unique(metrics_df$kappa_target))) {
    kappa_df <- metrics_df[metrics_df$kappa_target == kappa_value, , drop = FALSE]
    for (spec in metric_specs) {
      p <- ggplot(
        kappa_df,
        aes(
          x = log(lambda_gamma),
          y = .data[[spec$y_col]],
          color = display_solver,
          shape = display_solver,
          group = display_solver
        )
      ) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 2.2, stroke = 1.1) +
        scale_color_manual(values = solver_colors, drop = FALSE) +
        scale_shape_manual(values = solver_shapes, drop = FALSE) +
        labs(
          title = sprintf("%s (\u03ba = %s)", spec$title_prefix, kappa_value),
          x = expression(log(lambda[gamma])),
          y = spec$y_lab,
          color = "Solver",
          shape = "Solver"
        ) +
        separate_kappa_plot_theme()

      out_file <- file.path(
        output_dir,
        sprintf("%s_kappa_%s_seed20260321.png", spec$file_prefix, kappa_value)
      )
      ggsave(out_file, p, width = 11, height = 8, dpi = 400)
    }
  }
}

metrics_df <- load_targeted_metrics(METRICS_FILE)
write_separate_kappa_plots(metrics_df, OUTPUT_DIR)
