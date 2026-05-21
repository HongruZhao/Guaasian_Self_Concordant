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

format_sci <- function(x) {
  formatC(as.numeric(x), format = "e", digits = 2L)
}

primary_axis_label_expr <- function(method_label) {
  if (identical(method_label, "MRCE")) {
    return(expression(lambda[beta]))
  }
  expression(lambda[gamma])
}

build_heatmap_plot <- function(df, metric_col, fill_label, selected_point = NULL,
                               method_label = NA_character_, show_legend = TRUE,
                               low_color = "#f7fbff", high_color = "#08306b",
                               value_limits = NULL) {
  plot_df <- df
  plot_df$lambda_omega_label <- factor(
    format_sci(plot_df$lambda_omega),
    levels = format_sci(sort(unique(plot_df$lambda_omega), decreasing = FALSE))
  )
  plot_df$lambda_primary_label <- factor(
    format_sci(plot_df$lambda_primary),
    levels = format_sci(sort(unique(plot_df$lambda_primary), decreasing = FALSE))
  )
  if (!is.null(selected_point) && nrow(selected_point)) {
    selected_point$lambda_omega_label <- factor(
      format_sci(selected_point$lambda_omega),
      levels = levels(plot_df$lambda_omega_label)
    )
    selected_point$lambda_primary_label <- factor(
      format_sci(selected_point$lambda_primary),
      levels = levels(plot_df$lambda_primary_label)
    )
  }

  p <- ggplot(plot_df, aes(x = lambda_omega_label, y = lambda_primary_label, fill = .data[[metric_col]])) +
    geom_tile(color = "white") +
    scale_fill_gradient(
      low = low_color,
      high = high_color,
      na.value = "grey90",
      limits = value_limits
    ) +
    labs(
      title = NULL,
      x = expression(lambda[Omega]),
      y = primary_axis_label_expr(method_label),
      fill = fill_label
    ) +
    theme_minimal(base_size = 15) +
    theme(
      plot.title = element_blank(),
      axis.text.x = element_text(angle = 35, hjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      axis.title.x = element_text(size = 20),
      axis.title.y = element_text(size = 20),
      legend.position = if (isTRUE(show_legend)) "right" else "none",
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 13)
    )

  if (!is.null(selected_point) && nrow(selected_point)) {
    p <- p +
      geom_point(
        data = selected_point,
        aes(x = lambda_omega_label, y = lambda_primary_label),
        inherit.aes = FALSE,
        shape = 23,
        size = 3.2,
        fill = "#c42020",
        color = "white",
        stroke = 0.8
      )
  }
  p
}

extract_legend_grob <- function(plot_obj) {
  gt <- ggplot2::ggplotGrob(plot_obj)
  idx <- which(vapply(gt$grobs, function(x) {
    nm <- if (!is.null(x$name)) x$name else ""
    grepl("^guide-box", nm)
  }, logical(1L)))
  if (!length(idx)) return(NULL)
  gt$grobs[[idx[1L]]]
}

draw_into_layout_cell <- function(obj, row, col) {
  vp <- grid::viewport(layout.pos.row = row, layout.pos.col = col)
  if (inherits(obj, "ggplot")) {
    print(obj, vp = vp)
  } else {
    grid::pushViewport(vp)
    grid::grid.draw(obj)
    grid::popViewport()
  }
}

SCRIPT_DIR <- resolve_script_dir()
INPUT_TUNE_GRID <- Sys.getenv(
  "PAPER_INPUT_TUNE_GRID",
  unset = file.path(SCRIPT_DIR, "inputs", "real_data", "ultimate_percival_3method_tune_grid_seed20260328.csv")
)
OUTPUT_BASE <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs"))
OUTPUT_DIR <- file.path(OUTPUT_BASE, "fig_realdata_validation")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_TUNE_GRID)) {
  stop(sprintf("Missing tune-grid file: %s", INPUT_TUNE_GRID))
}

example_seed <- as.integer(Sys.getenv("PAPER_EXAMPLE_SEED", unset = "390640"))
tune_grid_df <- read.csv(INPUT_TUNE_GRID, stringsAsFactors = FALSE)
seed_df <- tune_grid_df[tune_grid_df$seed == example_seed, , drop = FALSE]
if (!nrow(seed_df)) {
  stop(sprintf("No rows found for seed %d in %s", example_seed, INPUT_TUNE_GRID))
}

mrce_df <- seed_df[seed_df$method == "MRCE", , drop = FALSE]
legacy_df <- seed_df[seed_df$method == "Legacy_PG", , drop = FALSE]
aggressive_df <- seed_df[seed_df$method == "Aggressive_PG", , drop = FALSE]
pg_df <- seed_df[seed_df$method %in% c("Legacy_PG", "Aggressive_PG"), , drop = FALSE]

mrce_selected <- mrce_df[mrce_df$selected %in% 1L, c("lambda_primary", "lambda_omega"), drop = FALSE]
legacy_selected <- legacy_df[legacy_df$selected %in% 1L, c("lambda_primary", "lambda_omega"), drop = FALSE]
aggressive_selected <- aggressive_df[aggressive_df$selected %in% 1L, c("lambda_primary", "lambda_omega"), drop = FALSE]

mrce_red_low <- "#fff5f0"
mrce_red_high <- "#b30000"
pg_blue_low <- "#f7fbff"
pg_blue_high <- "#08306b"

mrce_validation_limits <- range(mrce_df$validation_mse, finite = TRUE)
pg_validation_limits <- range(pg_df$validation_mse, finite = TRUE)

mrce_plot <- build_heatmap_plot(
  mrce_df,
  metric_col = "validation_mse",
  fill_label = "Validation MSE",
  selected_point = mrce_selected,
  method_label = "MRCE",
  show_legend = FALSE,
  low_color = mrce_red_low,
  high_color = mrce_red_high,
  value_limits = mrce_validation_limits
)
legacy_plot <- build_heatmap_plot(
  legacy_df,
  metric_col = "validation_mse",
  fill_label = "Validation MSE",
  selected_point = legacy_selected,
  method_label = "Legacy_PG",
  show_legend = FALSE,
  low_color = pg_blue_low,
  high_color = pg_blue_high,
  value_limits = pg_validation_limits
)
aggressive_plot <- build_heatmap_plot(
  aggressive_df,
  metric_col = "validation_mse",
  fill_label = "Validation MSE",
  selected_point = aggressive_selected,
  method_label = "Aggressive_PG",
  show_legend = FALSE,
  low_color = pg_blue_low,
  high_color = pg_blue_high,
  value_limits = pg_validation_limits
)
mrce_legend <- extract_legend_grob(build_heatmap_plot(
  mrce_df,
  metric_col = "validation_mse",
  fill_label = "Validation MSE",
  selected_point = NULL,
  method_label = "MRCE",
  show_legend = TRUE,
  low_color = mrce_red_low,
  high_color = mrce_red_high,
  value_limits = mrce_validation_limits
))
pg_legend <- extract_legend_grob(build_heatmap_plot(
  legacy_df,
  metric_col = "validation_mse",
  fill_label = "Validation MSE",
  selected_point = NULL,
  method_label = "Legacy_PG",
  show_legend = TRUE,
  low_color = pg_blue_low,
  high_color = pg_blue_high,
  value_limits = pg_validation_limits
))

out_path <- file.path(OUTPUT_DIR, sprintf("fig_realdata_validation_seed%d.png", example_seed))
grDevices::png(out_path, width = 18.0, height = 5.8, units = "in", res = 240)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
  nrow = 1L,
  ncol = 4L,
  widths = grid::unit(c(1, 1, 1, 0.68), "null")
)))
draw_into_layout_cell(mrce_plot, 1L, 1L)
draw_into_layout_cell(legacy_plot, 1L, 2L)
draw_into_layout_cell(aggressive_plot, 1L, 3L)
grid::pushViewport(grid::viewport(layout.pos.row = 1L, layout.pos.col = 4L))
grid::pushViewport(grid::viewport(layout = grid::grid.layout(
  nrow = 2L,
  ncol = 1L,
  heights = grid::unit(c(1, 1), "null")
)))
draw_into_layout_cell(mrce_legend, 1L, 1L)
draw_into_layout_cell(pg_legend, 2L, 1L)
grid::popViewport(2L)
grDevices::dev.off()

message("Wrote fig:realdata_validation output to: ", out_path)
