library(ggplot2)

resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  file_idx <- grep(file_arg, args)
  if (length(file_idx) > 0L) {
    return(dirname(normalizePath(sub(file_arg, "", args[file_idx[1L]]))))
  }
  normalizePath(getwd())
}

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

SCRIPT_DIR <- resolve_script_dir()
INPUT_METRICS <- Sys.getenv(
  "PAPER_INPUT_METRICS",
  unset = file.path(SCRIPT_DIR, "inputs", "simulation", "solver_targeted_final_metrics_seed20260321.csv")
)
OUTPUT_BASE <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs"))
OUTPUT_DIR <- file.path(OUTPUT_BASE, "fig_solver_benchmark_grid")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_METRICS)) {
  stop(sprintf("Missing simulation metrics file: %s", INPUT_METRICS))
}

load_targeted_metrics <- function(path) {
  metrics_df <- read.csv(path, stringsAsFactors = FALSE)
  metrics_df$curve_label <- metrics_df$method_curve
  metrics_df$curve_label[metrics_df$method_curve == "new_PN"] <- "new_PN"
  metrics_df$curve_label[grepl("^super_aggressive_PN", metrics_df$method_curve)] <- "super_aggressive_PN"
  metrics_df$curve_label[metrics_df$method_curve == "PG_new_1000_200_1e-4"] <- "new_PG"
  metrics_df$curve_label[metrics_df$method_curve == "PG_aggressive_5000_1_1e-4"] <- "aggressive_PG"
  keep <- c("new_PN", "super_aggressive_PN", "new_PG", "aggressive_PG")
  metrics_df <- metrics_df[metrics_df$curve_label %in% keep, , drop = FALSE]

  metrics_df$display_solver <- metrics_df$curve_label
  metrics_df$display_solver[metrics_df$curve_label == "new_PN"] <- "Legacy_PN"
  metrics_df$display_solver[metrics_df$curve_label == "super_aggressive_PN"] <- "Aggressive_PN"
  metrics_df$display_solver[metrics_df$curve_label == "new_PG"] <- "Legacy_PG"
  metrics_df$display_solver[metrics_df$curve_label == "aggressive_PG"] <- "Aggressive_PG"
  metrics_df$display_solver <- factor(
    metrics_df$display_solver,
    levels = c("Legacy_PN", "Aggressive_PN", "Legacy_PG", "Aggressive_PG")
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
      c("Legacy_PN", "Aggressive_PN", "Legacy_PG", "Aggressive_PG"),
      levels = c("Legacy_PN", "Aggressive_PN", "Legacy_PG", "Aggressive_PG")
    ),
    x = seq_len(4),
    y = rep(1, 4)
  )

  p <- ggplot(legend_df, aes(x = x, y = y, color = display_solver, shape = display_solver)) +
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
    file.path(output_dir, "fig_solver_benchmark_grid_legend.png"),
    p,
    width = 10.5,
    height = 1.8,
    dpi = 400,
    bg = "white"
  )
}

write_figure_2_panels <- function(metrics_df, output_dir) {
  solver_colors <- c(
    "Legacy_PN" = "#ff8c00",
    "Aggressive_PN" = "#1f77b4",
    "Legacy_PG" = "#d62728",
    "Aggressive_PG" = "#1b7f3b"
  )
  solver_shapes <- c(
    "Legacy_PN" = 19,
    "Aggressive_PN" = 1,
    "Legacy_PG" = 3,
    "Aggressive_PG" = 4
  )

  write_separate_kappa_legend(output_dir, solver_colors, solver_shapes)

  metric_specs <- list(
    list(
      y_col = "penalized_objective_profiled",
      title_prefix = "Terminate penalized training loss",
      y_lab = "Terminate penalized training loss",
      slug = "loss"
    ),
    list(
      y_col = "elapsed_time_sec",
      title_prefix = "Elapsed time",
      y_lab = "Elapsed time (seconds)",
      slug = "time"
    ),
    list(
      y_col = "outer_iters",
      title_prefix = "Outer iterations",
      y_lab = "Outer iterations",
      slug = "outer"
    )
  )

  written <- list()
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
          title = sprintf("%s (kappa = %s)", spec$title_prefix, kappa_value),
          x = expression(log(lambda[gamma])),
          y = spec$y_lab,
          color = "Solver",
          shape = "Solver"
        ) +
        separate_kappa_plot_theme()

      out_file <- file.path(
        output_dir,
        sprintf("fig_solver_benchmark_grid_%s_kappa_%s.png", spec$slug, kappa_value)
      )
      ggsave(out_file, p, width = 11, height = 8, dpi = 400)
      written[[length(written) + 1L]] <- data.frame(
        metric = spec$slug,
        kappa = as.character(kappa_value),
        png_path = basename(out_file),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, written)
}

write_figure_2_index_html <- function(manifest_df, out_html) {
  blocks <- c(
    "<section><h2>Legend</h2><img src='fig_solver_benchmark_grid_legend.png' alt='Figure 2 legend' /></section>"
  )
  for (metric_key in c("loss", "time", "outer")) {
    pretty_name <- c(loss = "Loss", time = "Elapsed time", outer = "Outer iterations")[[metric_key]]
    rows <- manifest_df[manifest_df$metric == metric_key, , drop = FALSE]
    rows <- rows[order(as.numeric(rows$kappa)), , drop = FALSE]
    imgs <- paste(
      sprintf(
        "<figure><img src='%s' alt='Figure 2 %s kappa %s' /><figcaption>%s, kappa = %s</figcaption></figure>",
        html_escape(rows$png_path), html_escape(pretty_name), html_escape(rows$kappa),
        html_escape(pretty_name), html_escape(rows$kappa)
      ),
      collapse = ""
    )
    blocks <- c(blocks, sprintf("<section><h2>%s</h2><div class='grid'>%s</div></section>", html_escape(pretty_name), imgs))
  }

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "  <meta charset='utf-8' />",
    "  <title>fig:solver_benchmark_grid</title>",
    "  <style>",
    "    body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; }",
    "    .grid { display: grid; grid-template-columns: repeat(3, 1fr); gap: 16px; }",
    "    img { max-width: 100%; border: 1px solid #d8d1c4; background: white; }",
    "    figure { margin: 0; }",
    "    figcaption { margin-top: 6px; font-size: 13px; }",
    "  </style>",
    "</head>",
    "<body>",
    "  <h1>fig:solver_benchmark_grid</h1>",
    "  <p>This script contains only the plotting code for the Figure 2 simulation panels and legend.</p>",
    blocks,
    "</body>",
    "</html>"
  )
  writeLines(lines, out_html)
}

metrics_df <- load_targeted_metrics(INPUT_METRICS)
manifest_df <- write_figure_2_panels(metrics_df, OUTPUT_DIR)
write.csv(manifest_df, file.path(OUTPUT_DIR, "fig_solver_benchmark_grid_manifest.csv"), row.names = FALSE)
write_figure_2_index_html(manifest_df, file.path(OUTPUT_DIR, "fig_solver_benchmark_grid_index.html"))

message("Wrote Figure 2 outputs to: ", OUTPUT_DIR)
