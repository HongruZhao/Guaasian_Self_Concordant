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

fmt_pair <- function(mean_x, sd_x, digits = 6L) {
  sprintf(
    "%s (%s)",
    formatC(as.numeric(mean_x), format = "f", digits = digits),
    formatC(as.numeric(sd_x), format = "f", digits = digits)
  )
}

SCRIPT_DIR <- resolve_script_dir()
INPUT_AGGREGATE <- Sys.getenv(
  "PAPER_INPUT_AGGREGATE",
  unset = file.path(SCRIPT_DIR, "inputs", "real_data", "ultimate_percival_3method_aggregate_seed20260328.csv")
)
OUTPUT_BASE <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs"))
OUTPUT_DIR <- file.path(OUTPUT_BASE, "tab_realdata_summary")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_AGGREGATE)) {
  stop(sprintf("Missing real-data aggregate file: %s", INPUT_AGGREGATE))
}

write_table_2_html <- function(df, out_html) {
  header <- paste(sprintf("<th>%s</th>", html_escape(names(df))), collapse = "")
  body_rows <- apply(df, 1L, function(row) {
    sprintf(
      "<tr>%s</tr>",
      paste(sprintf("<td>%s</td>", html_escape(as.character(row))), collapse = "")
    )
  })

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "  <meta charset='utf-8' />",
    "  <title>tab:realdata_summary</title>",
    "  <style>",
    "    body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; }",
    "    table { border-collapse: collapse; width: 100%; max-width: 1100px; }",
    "    th, td { border: 1px solid #d8d1c4; padding: 8px 10px; text-align: left; }",
    "    th { background: #efe5d6; }",
    "  </style>",
    "</head>",
    "<body>",
    "  <h1>tab:realdata_summary</h1>",
    "  <p>This table is built only from the canonical 100-replica real-data aggregate CSV used for the paper.</p>",
    sprintf("  <table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", header, paste(body_rows, collapse = "")),
    "</body>",
    "</html>"
  )
  writeLines(lines, out_html)
}

aggregate_df <- read.csv(INPUT_AGGREGATE, stringsAsFactors = FALSE)
display_df <- data.frame(
  Method = aggregate_df$method,
  `Validation MSE` = fmt_pair(aggregate_df$mean_validation_mse_star, aggregate_df$sd_validation_mse_star),
  `Test MSE` = fmt_pair(aggregate_df$mean_test_mse, aggregate_df$sd_test_mse),
  `Test CMSE` = fmt_pair(aggregate_df$mean_test_cmse, aggregate_df$sd_test_cmse),
  `Elapsed time (sec)` = formatC(as.numeric(aggregate_df$mean_grid_fit_elapsed_time_sec), format = "f", digits = 3L),
  stringsAsFactors = FALSE
)

write.csv(display_df, file.path(OUTPUT_DIR, "tab_realdata_summary.csv"), row.names = FALSE)
write_table_2_html(display_df, file.path(OUTPUT_DIR, "tab_realdata_summary.html"))

message("Wrote Table 2 outputs to: ", OUTPUT_DIR)
