resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  file_idx <- grep(file_arg, args)
  if (length(file_idx) > 0L) {
    return(dirname(normalizePath(sub(file_arg, "", args[file_idx[1L]]))))
  }
  normalizePath(getwd())
}

SCRIPT_DIR <- resolve_script_dir()
LOCAL_ENGINE <- Sys.getenv(
  "PAPER_SPARSE_ENGINE",
  unset = file.path(SCRIPT_DIR, "sec_sim_sparse_engine.R")
)
OUTPUT_DIR <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs_sparse"))
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

load_sparse_env <- function(engine_path, output_dir) {
  lines <- readLines(engine_path, warn = FALSE)
  trim <- trimws(lines)
  last_nonempty <- max(which(nzchar(trim)))
  if (identical(trim[last_nonempty], "run_sparse_study()")) {
    lines <- lines[seq_len(last_nonempty - 1L)]
  }
  env <- new.env(parent = globalenv())
  eval(parse(text = lines), envir = env)
  env$OUTPUT_DIR <- output_dir
  env
}

map_display_solver <- function(method_curve) {
  out <- method_curve
  out[method_curve == "new_PN"] <- "Legacy_PN"
  out[grepl("^super_aggressive_PN", method_curve)] <- "Aggressive_PN"
  out[method_curve == "PG_new_1000_200_1e-4"] <- "Legacy_PG"
  out[method_curve == "PG_aggressive_5000_1_1e-4"] <- "Aggressive_PG"
  factor(out, levels = c("Legacy_PN", "Aggressive_PN", "Legacy_PG", "Aggressive_PG"))
}

build_table_1_summary <- function(metrics_df) {
  if (!nrow(metrics_df)) return(data.frame())
  metrics_df$display_solver <- map_display_solver(metrics_df$method_curve)
  pieces <- lapply(split(metrics_df, metrics_df$display_solver), function(df) {
    data.frame(
      solver = as.character(df$display_solver[1]),
      mean_terminated_penalized_loss = mean(df$penalized_objective_profiled, na.rm = TRUE),
      total_elapsed_time_sec = sum(df$elapsed_time_sec, na.rm = TRUE),
      mean_outer_iterations = mean(df$outer_iters, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, pieces)
  out$solver <- factor(out$solver, levels = levels(metrics_df$display_solver))
  out <- out[order(out$solver), , drop = FALSE]
  out$solver <- as.character(out$solver)
  rownames(out) <- NULL
  out
}

main <- function() {
  Sys.setenv(SPARSE_BENCHMARK_SEED = Sys.getenv("PAPER_BENCHMARK_SEED", unset = "20260321"))
  env <- load_sparse_env(LOCAL_ENGINE, OUTPUT_DIR)

  benchmark_cfg <- env$build_solver_benchmark_config()
  study_cfg <- env$build_sparse_study_config()
  solver_cfg <- env$build_solver_config(study_cfg)
  legacy_solver_cfg <- env$build_legacy_solver_config(study_cfg)
  bench_study_cfg <- list(
    K = benchmark_cfg$K,
    ratio_lambda = benchmark_cfg$ratio_lambda,
    support_thresh = 1e-8
  )

  solver_tasks <- c("new_PN", "super_PN", "new_PG", "aggressive_PG")
  requested_workers <- suppressWarnings(as.integer(Sys.getenv("PAPER_WORKERS", unset = "9")))
  if (!is.finite(requested_workers) || is.na(requested_workers) || requested_workers < 1L) {
    requested_workers <- 9L
  }
  cores <- min(
    length(benchmark_cfg$omega_kappa_grid) * length(solver_tasks),
    max(1L, requested_workers),
    max(1L, parallel::detectCores(logical = TRUE))
  )

  new_pn_cfg <- env$override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol
  )
  super_pn_cfg <- env$override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol,
    pn_sub_maxit = benchmark_cfg$pn_super_aggressive_sub_maxit,
    omega_maxit = benchmark_cfg$pn_super_aggressive_omega_maxit,
    omega_tol = benchmark_cfg$pn_super_aggressive_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  )
  new_pg_cfg <- env$override_pg_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pg_single_outer_maxit,
    min_iter = benchmark_cfg$pg_single_min_iter,
    omega_maxit = benchmark_cfg$pg_single_omega_maxit,
    omega_tol = benchmark_cfg$pg_single_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pg$stop_mode,
    solver_tol = benchmark_cfg$pg_single_solver_tol
  )
  aggressive_pg_cfg <- env$override_pg_benchmark_settings(
    legacy_solver_cfg,
    outer_maxit = benchmark_cfg$pg_aggressive_outer_maxit,
    min_iter = benchmark_cfg$pg_aggressive_min_iter,
    omega_maxit = benchmark_cfg$pg_aggressive_omega_maxit,
    omega_tol = benchmark_cfg$pg_aggressive_omega_tol,
    omega_stop_mode = "duality_gap",
    solver_tol = benchmark_cfg$pg_aggressive_solver_tol
  )

  compute_one_task <- function(task) {
    kappa_target <- task$kappa_target
    solver_name <- task$solver_name
    kappa_cfg <- benchmark_cfg
    kappa_cfg$omega_kappa <- as.numeric(kappa_target)
    truth <- env$generate_benchmark_truth(benchmark_cfg$seed + 1L, kappa_cfg)
    train <- env$generate_benchmark_dataset(
      benchmark_cfg$seed + 2L,
      truth,
      benchmark_cfg$n,
      benchmark_cfg$p,
      benchmark_cfg$q
    )
    common_lambda_path <- env$build_centered_scr_lambda_path(
      train$Xc,
      train$Yc,
      benchmark_cfg$K,
      benchmark_cfg$ratio_lambda
    )
    centered_data_list <- env$build_centered_scr_data_list(train, common_lambda_path, solver_cfg)

    if (identical(solver_name, "new_PN")) {
      fit <- env$fit_centered_scr_algorithm_path(
        train, new_pn_cfg, bench_study_cfg,
        algorithm = "pn", lambda_path_override = common_lambda_path
      )
      return(env$collect_kappa_tol_path_metrics(
        fit$est_path, centered_data_list,
        solver_generation = "new",
        algorithm = "PN",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pn_solver_tol,
        method_curve = "new_PN"
      ))
    }

    if (identical(solver_name, "super_PN")) {
      fit <- env$fit_centered_scr_algorithm_path(
        train, super_pn_cfg, bench_study_cfg,
        algorithm = "pn", lambda_path_override = common_lambda_path
      )
      return(env$collect_kappa_tol_path_metrics(
        fit$est_path, centered_data_list,
        solver_generation = "super_aggressive_PN",
        algorithm = "PN",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pn_solver_tol,
        method_curve = sprintf(
          "super_aggressive_PN_sub%d_omega%d",
          as.integer(benchmark_cfg$pn_super_aggressive_sub_maxit),
          as.integer(benchmark_cfg$pn_super_aggressive_omega_maxit)
        )
      ))
    }

    if (identical(solver_name, "new_PG")) {
      fit <- env$fit_centered_scr_algorithm_path(
        train, new_pg_cfg, bench_study_cfg,
        algorithm = "pg", lambda_path_override = common_lambda_path
      )
      return(env$collect_kappa_tol_path_metrics(
        fit$est_path, centered_data_list,
        solver_generation = "new",
        algorithm = "PG",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pg_single_solver_tol,
        method_curve = "PG_new_1000_200_1e-4"
      ))
    }

    fit <- env$fit_legacy_scr_algorithm_path(
      train, aggressive_pg_cfg, bench_study_cfg,
      algorithm = "pg", lambda_path_override = common_lambda_path
    )
    env$collect_kappa_tol_path_metrics(
      fit$est_path, centered_data_list,
      solver_generation = "aggressive",
      algorithm = "PG",
      kappa_target = kappa_target,
      solver_tol = benchmark_cfg$pg_aggressive_solver_tol,
      method_curve = "PG_aggressive_5000_1_1e-4"
    )
  }

  task_grid <- expand.grid(
    kappa_target = benchmark_cfg$omega_kappa_grid,
    solver_name = solver_tasks,
    stringsAsFactors = FALSE
  )

  task_results <- parallel::mclapply(
    split(task_grid, seq_len(nrow(task_grid))),
    compute_one_task,
    mc.cores = cores
  )

  metrics_df <- env$bind_rows_safe(task_results)
  table_1_df <- build_table_1_summary(metrics_df)

  write.csv(
    metrics_df,
    file.path(OUTPUT_DIR, "solver_targeted_final_metrics_seed20260321.csv"),
    row.names = FALSE
  )
  write.csv(
    table_1_df,
    file.path(OUTPUT_DIR, "table_1_simulation_summary_seed20260321.csv"),
    row.names = FALSE
  )

  message("Wrote targeted simulation metrics and Table 1 summary to: ", OUTPUT_DIR)
}

main()
