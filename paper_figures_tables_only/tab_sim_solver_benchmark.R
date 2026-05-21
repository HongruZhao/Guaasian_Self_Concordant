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

fmt_num <- function(x, digits = 4L) {
  formatC(as.numeric(x), format = "f", digits = digits)
}

SCRIPT_DIR <- resolve_script_dir()
INPUT_METRICS <- Sys.getenv(
  "PAPER_INPUT_METRICS",
  unset = file.path(SCRIPT_DIR, "inputs", "simulation", "solver_targeted_final_metrics_seed20260321.csv")
)
OUTPUT_BASE <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs"))
OUTPUT_DIR <- file.path(OUTPUT_BASE, "tab_sim_solver_benchmark")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_METRICS)) {
  stop(sprintf("Missing simulation metrics file: %s", INPUT_METRICS))
}

map_display_solver <- function(method_curve) {
  out <- method_curve
  out[method_curve == "new_PN"] <- "Legacy_PN"
  out[grepl("^super_aggressive_PN", method_curve)] <- "Aggressive_PN"
  out[method_curve == "PG_new_1000_200_1e-4"] <- "Legacy_PG"
  out[method_curve == "PG_aggressive_5000_1_1e-4"] <- "Aggressive_PG"
  factor(out, levels = c("Legacy_PN", "Aggressive_PN", "Legacy_PG", "Aggressive_PG"))
}

build_table_1 <- function(metrics_df) {
  metrics_df$display_solver <- map_display_solver(metrics_df$method_curve)
  rows <- lapply(split(metrics_df, metrics_df$display_solver), function(df) {
    data.frame(
      Solver = as.character(df$display_solver[1]),
      `Mean terminated penalized loss` = mean(df$penalized_objective_profiled, na.rm = TRUE),
      `Total elapsed time (sec)` = sum(df$elapsed_time_sec, na.rm = TRUE),
      `Mean outer iterations` = mean(df$outer_iters, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out$Solver <- factor(out$Solver, levels = levels(metrics_df$display_solver))
  out <- out[order(out$Solver), , drop = FALSE]
  out$Solver <- as.character(out$Solver)
  rownames(out) <- NULL
  out
}

write_table_1_html <- function(df, out_html) {
  header <- paste(sprintf("<th>%s</th>", html_escape(names(df))), collapse = "")
  body_rows <- lapply(seq_len(nrow(df)), function(i) {
    vals <- c(
      df$Solver[i],
      fmt_num(df$`Mean terminated penalized loss`[i], digits = 4L),
      fmt_num(df$`Total elapsed time (sec)`[i], digits = 2L),
      fmt_num(df$`Mean outer iterations`[i], digits = 2L)
    )
    sprintf(
      "<tr>%s</tr>",
      paste(sprintf("<td>%s</td>", html_escape(vals)), collapse = "")
    )
  })

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "  <meta charset='utf-8' />",
    "  <title>tab:sim_solver_benchmark</title>",
    "  <style>",
    "    body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; }",
    "    table { border-collapse: collapse; width: 100%; max-width: 1100px; }",
    "    th, td { border: 1px solid #d8d1c4; padding: 8px 10px; text-align: left; }",
    "    th { background: #efe5d6; }",
    "  </style>",
    "</head>",
    "<body>",
    "  <h1>tab:sim_solver_benchmark</h1>",
    "  <p>This table is built only from the fixed-data targeted simulation metrics used for the paper's Table 1 and Figure 2.</p>",
    sprintf("  <table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", header, paste(body_rows, collapse = "")),
    "</body>",
    "</html>"
  )
  writeLines(lines, out_html)
}

metrics_df <- read.csv(INPUT_METRICS, stringsAsFactors = FALSE)
table_1_df <- build_table_1(metrics_df)

write.csv(table_1_df, file.path(OUTPUT_DIR, "tab_sim_solver_benchmark.csv"), row.names = FALSE)
write_table_1_html(table_1_df, file.path(OUTPUT_DIR, "tab_sim_solver_benchmark.html"))

message("Wrote Table 1 outputs to: ", OUTPUT_DIR)
