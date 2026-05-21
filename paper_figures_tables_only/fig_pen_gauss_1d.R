#!/usr/bin/env Rscript

# Reproduce Figure 1 in main.tex:
#   fig:pen_gauss_1d
#   plot/fig_penalized_global.png
#   plot/fig_penalized_zoom.png

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L || is.na(x)) y else x
}

cmd_args <- commandArgs(trailingOnly = FALSE)
this_file <- sub("^--file=", "", grep("^--file=", cmd_args, value = TRUE)[1] %||% "")
SCRIPT_DIR <- if (nzchar(this_file)) {
  normalizePath(dirname(this_file), mustWork = TRUE)
} else {
  normalizePath(getwd(), mustWork = TRUE)
}

OUTPUT_DIR <- Sys.getenv(
  "PAPER_OUTPUT_DIR",
  unset = file.path(SCRIPT_DIR, "outputs", "fig_pen_gauss_1d")
)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

x_bar <- 0.5
S_stat <- 0.01
lambda_1 <- 2.8
lambda_2 <- 0.10

objective <- function(mu, omega) {
  -log(omega) + S_stat * omega + omega * (mu - x_bar)^2 +
    lambda_1 * abs(mu) + lambda_2 * omega
}

stationary_points <- function() {
  mu_kink <- 0
  omega_kink <- 1 / (S_stat + x_bar^2 + lambda_2)

  # Interior stationary point on the positive-mu branch, matching the notebook.
  mu_interior <- x_bar * 0.55
  for (iter in seq_len(20L)) {
    omega_interior <- 1 / (S_stat + (mu_interior - x_bar)^2 + lambda_2)
    grad_mu <- 2 * omega_interior * (mu_interior - x_bar) + lambda_1
    hess_mu <- 2 * omega_interior -
      4 * omega_interior^2 * (mu_interior - x_bar)^2
    mu_interior <- mu_interior - grad_mu / hess_mu
  }
  omega_interior <- 1 / (S_stat + (mu_interior - x_bar)^2 + lambda_2)

  data.frame(
    label = c("local min", "global min"),
    mu = c(mu_kink, mu_interior),
    omega = c(omega_kink, omega_interior),
    value = c(
      objective(mu_kink, omega_kink),
      objective(mu_interior, omega_interior)
    )
  )
}

power_breaks <- function(z, n = 101L, gamma = 0.5) {
  z_min <- min(z, na.rm = TRUE)
  z_max <- max(z, na.rm = TRUE)
  z_min + (z_max - z_min) * seq(0, 1, length.out = n)^(1 / gamma)
}

draw_landscape <- function(file, mu_range, omega_range, title, show_global = TRUE) {
  mu_vals <- seq(mu_range[1], mu_range[2], length.out = 500L)
  omega_vals <- seq(omega_range[1], omega_range[2], length.out = 600L)
  z <- outer(mu_vals, omega_vals, objective)
  pts <- stationary_points()

  png(file, width = 1800, height = 1300, res = 220, type = "quartz")
  on.exit(dev.off(), add = TRUE)

  filled.contour(
    x = mu_vals,
    y = omega_vals,
    z = z,
    levels = power_breaks(z, n = 101L, gamma = 0.5),
    color.palette = function(n) hcl.colors(n, palette = "viridis"),
    xlab = "mu",
    ylab = "omega (precision)",
    main = title,
    key.title = title(main = "F_old\nvalue", cex.main = 0.8),
    plot.axes = {
      axis(1)
      axis(2)
      contour(
        x = mu_vals,
        y = omega_vals,
        z = z,
        levels = pretty(range(z), n = 8L),
        add = TRUE,
        drawlabels = FALSE,
        col = adjustcolor("white", alpha.f = 0.35),
        lwd = 0.6
      )
      points(pts$mu[1], pts$omega[1], col = "red", pch = 4, lwd = 2.5, cex = 1.3)
      legend_labels <- "local min"
      legend_pch <- 4
      if (show_global) {
        points(pts$mu[2], pts$omega[2], col = "red", pch = 3, lwd = 2.5, cex = 1.3)
        legend_labels <- c(legend_labels, "global min")
        legend_pch <- c(legend_pch, 3)
      }
      legend(
        "topleft",
        legend = legend_labels,
        col = "red",
        pch = legend_pch,
        pt.lwd = 2.5,
        bty = "o",
        bg = adjustcolor("white", alpha.f = 0.85),
        cex = 0.9
      )
    }
  )
}

global_png <- file.path(OUTPUT_DIR, "fig_penalized_global.png")
zoom_png <- file.path(OUTPUT_DIR, "fig_penalized_zoom.png")

draw_landscape(
  file = global_png,
  mu_range = c(-0.02, 0.30),
  omega_range = c(2.4, 6.5),
  title = "Penalized objective F_old(mu, omega)",
  show_global = TRUE
)

draw_landscape(
  file = zoom_png,
  mu_range = c(-5e-6, 5e-4),
  omega_range = c(2.77, 2.785),
  title = "Zoomed F_old near a local minimum",
  show_global = FALSE
)

manifest <- data.frame(
  figure_label = "fig:pen_gauss_1d",
  latex_path = c("plot/fig_penalized_global.png", "plot/fig_penalized_zoom.png"),
  output_file = c(global_png, zoom_png),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(OUTPUT_DIR, "fig_pen_gauss_1d_manifest.csv"), row.names = FALSE)

cat("Generated Figure 1 files:\n")
cat(global_png, "\n")
cat(zoom_png, "\n")
