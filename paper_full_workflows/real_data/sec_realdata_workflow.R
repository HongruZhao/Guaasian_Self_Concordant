#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(readxl)
})

resolve_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
  }
  normalizePath(getwd())
}

SCRIPT_DIR <- normalizePath(resolve_script_dir(), mustWork = TRUE)
REPO_ROOT <- normalizePath(SCRIPT_DIR, mustWork = TRUE)
DATA_DIR <- Sys.getenv("PAPER_DATA_DIR", unset = file.path(SCRIPT_DIR, "data"))
OUTPUT_DIR <- Sys.getenv("PAPER_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs_final"))
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

set_single_thread_env <- function() {
  Sys.setenv(
    OMP_NUM_THREADS = "1",
    OPENBLAS_NUM_THREADS = "1",
    MKL_NUM_THREADS = "1",
    VECLIB_MAXIMUM_THREADS = "1"
  )
}
set_single_thread_env()

METHOD_ORDER <- c("MRCE", "Legacy_PG", "Aggressive_PG")
TUNING_RULE_ORDER <- c("validation_mse", "validation_nll", "validation_nll_no_logdet")
TUNING_RULE_LABELS <- c(
  validation_mse = "Original MSE",
  validation_nll = "Gaussian NLL",
  validation_nll_no_logdet = "Gaussian NLL (no logdet)"
)
TUNING_RULE_SCORE_NAMES <- c(
  validation_mse = "Validation MSE",
  validation_nll = "Gaussian NLL",
  validation_nll_no_logdet = "Gaussian NLL (no logdet)"
)
MASTER_SEED_DEFAULT <- 20260328L
GRID_SIZE_DEFAULT <- 7L
RATIO_LAMBDA_DEFAULT <- 1e-5
CMSE_CHECK_TOL <- 1e-8

get_env_integer <- function(name, default) {
  raw <- Sys.getenv(name, unset = NA_character_)
  if (is.na(raw) || !nzchar(raw)) return(as.integer(default))
  parsed <- suppressWarnings(as.integer(raw))
  if (!is.finite(parsed) || is.na(parsed)) as.integer(default) else as.integer(parsed)
}

get_env_numeric <- function(name, default) {
  raw <- Sys.getenv(name, unset = NA_character_)
  if (is.na(raw) || !nzchar(raw)) return(as.numeric(default))
  parsed <- suppressWarnings(as.numeric(raw))
  if (!is.finite(parsed) || is.na(parsed)) as.numeric(default) else as.numeric(parsed)
}

derive_run_seeds <- function(master_seed, n_seeds = 100L) {
  set.seed(as.integer(master_seed))
  sample.int(900000L, as.integer(n_seeds), replace = FALSE) + 99999L
}

read_seed_list <- function(master_seed, n_seeds = 100L) {
  path <- file.path(DATA_DIR, sprintf("run_seeds_seed%d.csv", as.integer(master_seed)))
  if (file.exists(path)) {
    df <- read.csv(path, stringsAsFactors = FALSE)
    return(as.integer(df$seed[seq_len(min(n_seeds, nrow(df)))]))
  }
  derive_run_seeds(master_seed, n_seeds = n_seeds)
}

bind_rows_safe_local <- function(parts) {
  parts <- Filter(function(x) !is.null(x) && is.data.frame(x) && nrow(x) > 0L, parts)
  if (!length(parts)) return(data.frame())
  cols <- unique(unlist(lapply(parts, names), use.names = FALSE))
  padded <- lapply(parts, function(df) {
    miss <- setdiff(cols, names(df))
    if (length(miss)) {
      for (nm in miss) df[[nm]] <- NA
    }
    df[, cols, drop = FALSE]
  })
  do.call(rbind, padded)
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

fmt_num <- function(x, digits = 6L) {
  ifelse(is.finite(x), format(round(x, digits), trim = TRUE, scientific = FALSE), "")
}

html_table <- function(df, digits = 6L) {
  if (is.null(df) || !nrow(df)) return("<p><em>No rows.</em></p>")
  fmt_df <- df
  for (nm in names(fmt_df)) {
    if (is.numeric(fmt_df[[nm]])) {
      fmt_df[[nm]] <- fmt_num(fmt_df[[nm]], digits = digits)
    } else if (is.logical(fmt_df[[nm]])) {
      fmt_df[[nm]] <- ifelse(is.na(fmt_df[[nm]]), "", ifelse(fmt_df[[nm]], "TRUE", "FALSE"))
    }
  }
  header <- paste(sprintf("<th>%s</th>", html_escape(names(fmt_df))), collapse = "")
  body <- apply(fmt_df, 1L, function(row) {
    paste0("<tr>", paste(sprintf("<td>%s</td>", html_escape(row)), collapse = ""), "</tr>")
  })
  paste0("<table><thead><tr>", header, "</tr></thead><tbody>", paste(body, collapse = ""), "</tbody></table>")
}

method_slug <- function(method_label) {
  slug <- tolower(gsub("[^A-Za-z0-9]+", "_", method_label))
  gsub("^_+|_+$", "", slug)
}

format_sci <- function(x) {
  format(x, scientific = TRUE, digits = 3, trim = TRUE)
}

safe_argmin <- function(x) {
  finite_idx <- which(is.finite(x))
  if (!length(finite_idx)) return(NA_integer_)
  finite_idx[which.min(x[finite_idx])]
}

load_local_mrce_fun <- function(pkg_dir) {
  r_dir <- file.path(pkg_dir, "R")
  if (!dir.exists(r_dir)) stop("Local MRCE R directory not found: ", r_dir)
  env <- new.env(parent = asNamespace("MRCE"))
  ordered_files <- c("rblasso.R", "compute.mrce.R", "compute.fixed.R", "mrce.cv.R", "mrce.R")
  for (fname in ordered_files) {
    fpath <- file.path(r_dir, fname)
    if (!file.exists(fpath)) stop("Missing MRCE source file: ", fpath)
    sys.source(fpath, envir = env)
  }
  if (!exists("mrce", envir = env, inherits = FALSE)) {
    stop("Failed to load local mrce() from ", r_dir)
  }
  get("mrce", envir = env, inherits = FALSE)
}

load_dependency_envs <- function(repo_root) {
  set_single_thread_env()
  merlin_script <- file.path(repo_root, "sec_realdata_merlin_dependency.R")
  old_merlin_autorun <- Sys.getenv("MERLIN_AUTO_RUN", unset = NA_character_)
  Sys.setenv(MERLIN_AUTO_RUN = "0")
  merlin <- new.env(parent = globalenv())
  source(merlin_script, local = merlin)
  if (is.na(old_merlin_autorun)) {
    Sys.unsetenv("MERLIN_AUTO_RUN")
  } else {
    Sys.setenv(MERLIN_AUTO_RUN = old_merlin_autorun)
  }

  local_mrce_dir <- normalizePath(file.path(repo_root, "MRCE"), mustWork = FALSE)
  if (dir.exists(local_mrce_dir)) {
    mrce_fun <- load_local_mrce_fun(local_mrce_dir)
  } else {
    mrce_fun <- MRCE::mrce
  }

  list(
    merlin = merlin,
    mrce_fun = mrce_fun,
    dataset_path = file.path(DATA_DIR, "Data_Cortex_Nuclear.xls")
  )
}

load_percival_dataset <- function(data_path) {
  if (!file.exists(data_path)) stop("Dataset not found: ", data_path)
  df <- as.data.frame(readxl::read_excel(data_path))
  for (nm in c("Genotype", "Treatment", "Behavior")) df[[nm]] <- factor(df[[nm]])

  stopifnot(ncol(df) >= 78)
  y_cols <- 2:78
  for (j in y_cols) {
    v <- as.numeric(df[[j]])
    v[!is.finite(v)] <- NA_real_
    med <- stats::median(v, na.rm = TRUE)
    if (!is.finite(med)) med <- 0
    v[is.na(v)] <- med
    df[[j]] <- v
  }

  df$MouseID_base <- sub("_.*$", "", as.character(df$MouseID))
  mouse_counts <- table(df$MouseID_base)
  if (!all(mouse_counts == 15L)) {
    stop("Each mouse must have exactly 15 rows. Counts observed: ", paste(sort(unique(mouse_counts)), collapse = ", "))
  }

  Y_full <- as.matrix(df[, y_cols, drop = FALSE])
  X_full <- model.matrix(~ Genotype + Treatment + Behavior - 1, data = df)
  stopifnot(all(is.finite(X_full)), all(is.finite(Y_full)))

  list(
    df = df,
    X_full = X_full,
    Y_full = Y_full,
    x_colnames = colnames(X_full),
    y_colnames = colnames(Y_full)
  )
}

draw_mouse_split_5_5_5 <- function(mouse_ids, seed) {
  set.seed(seed)
  uniq_ids <- sort(unique(mouse_ids))
  train_idx <- integer(0)
  val_idx <- integer(0)
  test_idx <- integer(0)
  split_rows <- vector("list", length(uniq_ids))

  for (i in seq_along(uniq_ids)) {
    id <- uniq_ids[i]
    rows <- which(mouse_ids == id)
    if (length(rows) != 15L) {
      stop("Mouse ", id, " has ", length(rows), " rows; expected exactly 15.")
    }
    rows <- sample(rows, length(rows), replace = FALSE)
    train_rows <- rows[1:5]
    val_rows <- rows[6:10]
    test_rows <- rows[11:15]
    train_idx <- c(train_idx, train_rows)
    val_idx <- c(val_idx, val_rows)
    test_idx <- c(test_idx, test_rows)
    split_rows[[i]] <- data.frame(
      MouseID_base = id,
      row_index = c(train_rows, val_rows, test_rows),
      split = c(rep("train", 5), rep("validation", 5), rep("test", 5)),
      stringsAsFactors = FALSE
    )
  }

  list(
    train_idx = sort(train_idx),
    val_idx = sort(val_idx),
    test_idx = sort(test_idx),
    split_df = bind_rows_safe_local(split_rows)
  )
}

build_shared_preprocessing <- function(X_full, Y_full, split_obj, x_colnames, y_colnames) {
  X_train_raw <- X_full[split_obj$train_idx, , drop = FALSE]
  Y_train_raw <- Y_full[split_obj$train_idx, , drop = FALSE]

  sd_x <- apply(X_train_raw, 2, stats::sd)
  keep_x <- which(is.finite(sd_x) & sd_x > 0)
  sd_y <- apply(Y_train_raw, 2, stats::sd)
  keep_y <- which(is.finite(sd_y) & sd_y > 0)
  if (!length(keep_x)) stop("No predictor columns remain after train-only variance filtering.")
  if (!length(keep_y)) stop("No response columns remain after train-only variance filtering.")

  X_train_keep <- X_train_raw[, keep_x, drop = FALSE]
  center_x <- colMeans(X_train_keep)
  scale_x <- apply(X_train_keep, 2, stats::sd)
  scale_x[!is.finite(scale_x) | scale_x <= 0] <- 1

  standardize_block <- function(X_block, Y_block) {
    list(
      X_std = scale(X_block[, keep_x, drop = FALSE], center = center_x, scale = scale_x),
      X_raw = X_block[, keep_x, drop = FALSE],
      Y_raw = Y_block[, keep_y, drop = FALSE]
    )
  }

  train_block <- standardize_block(X_full[split_obj$train_idx, , drop = FALSE], Y_full[split_obj$train_idx, , drop = FALSE])
  val_block <- standardize_block(X_full[split_obj$val_idx, , drop = FALSE], Y_full[split_obj$val_idx, , drop = FALSE])
  test_block <- standardize_block(X_full[split_obj$test_idx, , drop = FALSE], Y_full[split_obj$test_idx, , drop = FALSE])

  list(
    train = train_block,
    validation = val_block,
    test = test_block,
    keep_x = keep_x,
    keep_y = keep_y,
    x_colnames = x_colnames[keep_x],
    y_colnames = y_colnames[keep_y],
    center_x = center_x,
    scale_x = scale_x
  )
}

build_method_specs <- function(merlin, study_cfg) {
  centered_base_cfg <- merlin$build_solver_config(study_cfg)

  legacy_pg_cfg <- merlin$override_pg_benchmark_settings(
    centered_base_cfg,
    outer_maxit = 5000L,
    min_iter = 10L,
    omega_maxit = centered_base_cfg$omega_prox_admm_pg$max_iter,
    omega_tol = 1e-4,
    omega_stop_mode = centered_base_cfg$omega_prox_admm_pg$stop_mode,
    solver_tol = 1e-4
  )
  legacy_pg_cfg$final_omega_refine <- list(enabled = FALSE)

  aggressive_pg_cfg <- merlin$override_pg_benchmark_settings(
    centered_base_cfg,
    outer_maxit = 5000L,
    min_iter = 10L,
    omega_maxit = 1L,
    omega_tol = 1e-4,
    omega_stop_mode = centered_base_cfg$omega_prox_admm_pg$stop_mode,
    solver_tol = 1e-4
  )
  aggressive_pg_cfg$final_omega_refine <- list(enabled = FALSE)

  list(
    list(label = "MRCE", family = "mrce", algorithm = "mrce", solver_cfg = centered_base_cfg, omega_output_mode = "native"),
    list(label = "Legacy_PG", family = "scr", algorithm = "pg", solver_cfg = legacy_pg_cfg, omega_output_mode = "sparse"),
    list(label = "Aggressive_PG", family = "scr", algorithm = "pg", solver_cfg = aggressive_pg_cfg, omega_output_mode = "sparse")
  )
}

fit_mrce_single_original <- function(merlin, train, mrce_fun, lambda_primary, lambda_omega, method_label = "MRCE") {
  p <- ncol(train$X_raw)
  q <- ncol(train$Y_raw)
  fit_obj <- NULL
  fit_time <- system.time({
    fit_obj <- tryCatch(
      mrce_fun(
        X = train$Xc,
        Y = train$Y_raw,
        lam1 = lambda_omega,
        lam2 = lambda_primary,
        method = "single",
        cov.tol = 1e-4,
        cov.maxit = 1000L,
        maxit.out = 1000L,
        maxit.in = 1000L,
        tol.out = 1e-8,
        tol.in = 1e-8,
        eps = 1e-5,
        standardize = FALSE,
        silent = TRUE
      ),
      error = function(e) e
    )
  })[["elapsed"]]

  if (inherits(fit_obj, "error") || is.null(fit_obj$Bhat) || is.null(fit_obj$omega) || is.null(fit_obj$muhat)) {
    estimator <- merlin$make_estimator_record(
      alpha_hat = matrix(NA_real_, nrow = 1L, ncol = q),
      beta_hat = matrix(NA_real_, nrow = p, ncol = q),
      beta_work_hat = matrix(NA_real_, nrow = p, ncol = q),
      beta_raw_hat = matrix(NA_real_, nrow = p, ncol = q),
      Omega_hat = matrix(NA_real_, nrow = q, ncol = q),
      Omega_support_hat = matrix(NA_real_, nrow = q, ncol = q),
      method = method_label,
      path_index = 1L,
      lambda_primary = lambda_primary,
      lambda_omega = lambda_omega,
      gamma_hat = matrix(NA_real_, nrow = p, ncol = q),
      gamma_raw_hat = matrix(NA_real_, nrow = p, ncol = q),
      D_x = train$D_x,
      predictor_preprocess_mode = train$predictor_preprocess_mode,
      sanitize_numeric_omega = FALSE,
      diagnostics = list(
        converged = FALSE,
        stop_reason = if (inherits(fit_obj, "error")) conditionMessage(fit_obj) else "mrce_fit_incomplete",
        elapsed_time_sec = fit_time,
        outer_iters = if (!is.null(fit_obj$iter)) fit_obj$iter else NA_real_,
        pn_inner_admm_iters_total = NA_real_,
        omega_prox_admm_iters_total = NA_real_,
        omega_output_mode = "native"
      )
    )
    return(list(estimator = estimator, raw_fit = NULL, fit_elapsed_time_sec = fit_time))
  }

  Omega_native <- merlin$symmetrize(as.matrix(fit_obj$omega))
  D_x_inv <- diag(1 / diag(train$D_x), nrow(train$D_x))
  beta_work_hat <- as.matrix(fit_obj$Bhat)
  beta_raw_hat <- D_x_inv %*% beta_work_hat
  alpha_input <- matrix(as.numeric(fit_obj$muhat), nrow = 1L)
  alpha_raw_hat <- alpha_input - train$x_bar %*% beta_raw_hat
  gamma_work_hat <- beta_work_hat %*% Omega_native
  gamma_raw_hat <- beta_raw_hat %*% Omega_native

  estimator <- merlin$make_estimator_record(
    alpha_hat = alpha_raw_hat,
    beta_hat = beta_raw_hat,
    beta_work_hat = beta_work_hat,
    beta_raw_hat = beta_raw_hat,
    Omega_hat = Omega_native,
    Omega_support_hat = Omega_native,
    method = method_label,
    path_index = 1L,
    lambda_primary = lambda_primary,
    lambda_omega = lambda_omega,
    gamma_hat = gamma_work_hat,
    gamma_raw_hat = gamma_raw_hat,
    D_x = train$D_x,
    predictor_preprocess_mode = train$predictor_preprocess_mode,
    sanitize_numeric_omega = FALSE,
    diagnostics = list(
      converged = TRUE,
      stop_reason = "mrce_fit_completed",
      elapsed_time_sec = fit_time,
      outer_iters = if (!is.null(fit_obj$iter)) fit_obj$iter else NA_real_,
      pn_inner_admm_iters_total = NA_real_,
      omega_prox_admm_iters_total = NA_real_,
      omega_output_mode = "native"
    )
  )
  list(estimator = estimator, raw_fit = fit_obj, fit_elapsed_time_sec = fit_time)
}

fit_scr_single_sparse <- function(merlin, train, study_cfg, method_spec, lambda_primary, lambda_omega) {
  fit_time <- NA_real_
  estimator <- NULL
  fit_time <- system.time({
    estimator <- merlin$fit_merlin_scr_pg_single(
      train = train,
      merlin_cfg = study_cfg,
      solver_cfg = method_spec$solver_cfg,
      lambda_primary = lambda_primary,
      lambda_omega = lambda_omega,
      method_label = method_spec$label,
      omega_output_mode = "sparse"
    )
  })[["elapsed"]]
  list(estimator = estimator, raw_fit = NULL, fit_elapsed_time_sec = fit_time)
}

predict_raw_marginal_mean <- function(estimator, X_raw) {
  beta_use <- if (!is.null(estimator$beta_raw_hat)) estimator$beta_raw_hat else estimator$beta_hat
  matrix(1, nrow(X_raw), 1L) %*% as.matrix(estimator$alpha_hat) + as.matrix(X_raw) %*% as.matrix(beta_use)
}

raw_split_mse_from_estimator <- function(estimator, X_raw, Y_raw) {
  if (is.null(estimator) ||
      is.null(estimator$alpha_hat) ||
      is.null(estimator$beta_raw_hat) ||
      any(!is.finite(estimator$alpha_hat)) ||
      any(!is.finite(estimator$beta_raw_hat))) {
    return(Inf)
  }
  Y_hat <- tryCatch(
    predict_raw_marginal_mean(estimator, X_raw),
    error = function(e) NULL
  )
  if (is.null(Y_hat) || any(!is.finite(Y_hat))) return(Inf)
  mean((as.matrix(Y_raw) - Y_hat)^2)
}

score_holdout_validation_from_estimator <- function(merlin, estimator, X_raw, Y_raw) {
  validation_mse <- raw_split_mse_from_estimator(estimator, X_raw, Y_raw)
  validation_nll <- tryCatch(
    merlin$raw_gaussian_loss_from_estimator(
      estimator,
      X_raw,
      Y_raw,
      method = "centered_moments"
    ),
    error = function(e) Inf
  )
  omega_logdet <- tryCatch(
    merlin$safe_logdet_spd(merlin$sanitize_omega(estimator$Omega_hat)),
    error = function(e) Inf
  )
  validation_nll_no_logdet <- if (is.finite(validation_nll) && is.finite(omega_logdet)) {
    validation_nll + omega_logdet
  } else {
    Inf
  }
  c(
    validation_mse = validation_mse,
    validation_nll = validation_nll,
    validation_nll_no_logdet = validation_nll_no_logdet,
    omega_logdet = omega_logdet
  )
}

compute_natural_intercept <- function(estimator, x_bar_train, y_bar_train) {
  Omega_eval <- as.matrix(estimator$Omega_hat)
  gamma_raw <- if (!is.null(estimator$gamma_raw_hat)) {
    as.matrix(estimator$gamma_raw_hat)
  } else {
    as.matrix(estimator$beta_raw_hat) %*% Omega_eval
  }
  if (all(is.finite(Omega_eval)) &&
      !is.null(x_bar_train) &&
      !is.null(y_bar_train) &&
      all(is.finite(x_bar_train)) &&
      all(is.finite(y_bar_train)) &&
      all(is.finite(gamma_raw))) {
    return(as.matrix(y_bar_train) %*% Omega_eval - as.matrix(x_bar_train) %*% gamma_raw)
  }
  matrix(as.numeric(as.matrix(estimator$alpha_hat) %*% Omega_eval), nrow = 1L)
}

predict_raw_conditional_mean <- function(merlin, estimator, X_raw, Y_context, x_bar_train, y_bar_train) {
  if (is.null(estimator) ||
      is.null(estimator$alpha_hat) ||
      is.null(estimator$Omega_hat) ||
      is.null(estimator$gamma_raw_hat)) {
    return(matrix(NA_real_, nrow = nrow(X_raw), ncol = ncol(Y_context)))
  }
  Omega_eval <- merlin$symmetrize(as.matrix(estimator$Omega_hat))
  gamma_raw <- as.matrix(estimator$gamma_raw_hat)
  X_raw <- as.matrix(X_raw)
  Y_context <- as.matrix(Y_context)
  n <- nrow(X_raw)
  q <- ncol(Y_context)
  if (!all(dim(Omega_eval) == c(q, q))) {
    return(matrix(NA_real_, nrow = n, ncol = q))
  }
  if (ncol(X_raw) != nrow(gamma_raw) || ncol(gamma_raw) != q) {
    return(matrix(NA_real_, nrow = n, ncol = q))
  }
  if (any(!is.finite(Omega_eval)) || any(!is.finite(gamma_raw))) {
    return(matrix(NA_real_, nrow = n, ncol = q))
  }

  eta0_hat <- compute_natural_intercept(estimator, x_bar_train, y_bar_train)
  eta <- matrix(1, n, 1L) %*% eta0_hat + X_raw %*% gamma_raw
  mu <- matrix(NA_real_, nrow = n, ncol = q)

  for (j in seq_len(q)) {
    den <- Omega_eval[j, j]
    if (!is.finite(den) || abs(den) <= 1e-12) {
      return(matrix(NA_real_, nrow = n, ncol = q))
    }
    if (q == 1L) {
      mu[, j] <- eta[, j] / den
    } else {
      omega_row <- matrix(Omega_eval[j, -j, drop = TRUE], ncol = 1L)
      adj <- Y_context[, -j, drop = FALSE] %*% omega_row
      mu[, j] <- (eta[, j] - as.numeric(adj)) / den
    }
  }
  mu
}

raw_split_cmse_from_estimator <- function(merlin, estimator, X_raw, Y_raw, x_bar_train, y_bar_train) {
  mu_cond <- tryCatch(
    predict_raw_conditional_mean(merlin, estimator, X_raw, Y_raw, x_bar_train, y_bar_train),
    error = function(e) NULL
  )
  if (is.null(mu_cond) || any(!is.finite(mu_cond))) return(Inf)
  mean((as.matrix(Y_raw) - mu_cond)^2)
}

check_cmse_formula_consistency <- function(merlin, estimator, X_raw, Y_raw, x_bar_train, y_bar_train) {
  mu_fast <- predict_raw_conditional_mean(merlin, estimator, X_raw, Y_raw, x_bar_train, y_bar_train)
  if (any(!is.finite(mu_fast))) {
    return(list(max_abs_mu_diff = Inf, cmse_diff = Inf, passed = FALSE))
  }
  Omega_eval <- merlin$symmetrize(as.matrix(estimator$Omega_hat))
  gamma_raw <- as.matrix(estimator$gamma_raw_hat)
  eta0_hat <- compute_natural_intercept(estimator, x_bar_train, y_bar_train)
  X_raw <- as.matrix(X_raw)
  Y_raw <- as.matrix(Y_raw)
  n <- nrow(X_raw)
  q <- ncol(Y_raw)
  mu_loop <- matrix(NA_real_, nrow = n, ncol = q)
  for (i in seq_len(n)) {
    for (j in seq_len(q)) {
      den <- Omega_eval[j, j]
      if (!is.finite(den) || abs(den) <= 1e-12) {
        return(list(max_abs_mu_diff = Inf, cmse_diff = Inf, passed = FALSE))
      }
      idx <- setdiff(seq_len(q), j)
      x_part <- sum(X_raw[i, ] * gamma_raw[, j])
      y_part <- if (length(idx)) sum(Y_raw[i, idx] * Omega_eval[j, idx]) else 0
      mu_loop[i, j] <- (eta0_hat[1, j] + x_part - y_part) / den
    }
  }
  cmse_fast <- mean((Y_raw - mu_fast)^2)
  cmse_loop <- mean((Y_raw - mu_loop)^2)
  max_abs_mu_diff <- max(abs(mu_fast - mu_loop))
  cmse_diff <- abs(cmse_fast - cmse_loop)
  list(
    max_abs_mu_diff = max_abs_mu_diff,
    cmse_diff = cmse_diff,
    passed = is.finite(max_abs_mu_diff) && is.finite(cmse_diff) &&
      max_abs_mu_diff <= CMSE_CHECK_TOL && cmse_diff <= CMSE_CHECK_TOL
  )
}

aggregate_summary <- function(summary_df) {
  if (!nrow(summary_df)) return(data.frame())
  split_keys <- split(summary_df, summary_df$method)
  rows <- lapply(split_keys, function(df) {
    data.frame(
      method = df$method[1],
      runs_completed = nrow(df),
      mean_validation_mse_star = mean(df$validation_mse_star, na.rm = TRUE),
      sd_validation_mse_star = stats::sd(df$validation_mse_star, na.rm = TRUE),
      mean_validation_cmse_star = mean(df$validation_cmse_star, na.rm = TRUE),
      sd_validation_cmse_star = stats::sd(df$validation_cmse_star, na.rm = TRUE),
      mean_test_mse = mean(df$test_mse, na.rm = TRUE),
      sd_test_mse = stats::sd(df$test_mse, na.rm = TRUE),
      mean_test_cmse = mean(df$test_cmse, na.rm = TRUE),
      sd_test_cmse = stats::sd(df$test_cmse, na.rm = TRUE),
      mean_grid_fit_elapsed_time_sec = mean(df$grid_fit_elapsed_time_sec, na.rm = TRUE),
      mean_validation_eval_elapsed_time_sec = mean(df$validation_eval_elapsed_time_sec, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe_local(rows)
  for (nm in names(out)) {
    if (startsWith(nm, "sd_")) out[[nm]][!is.finite(out[[nm]])] <- 0
  }
  out$method <- factor(out$method, levels = METHOD_ORDER)
  out <- out[order(out$method), , drop = FALSE]
  out$method <- as.character(out$method)
  out
}

tuning_rule_specs <- function() {
  data.frame(
    tuning_rule = TUNING_RULE_ORDER,
    tuning_rule_label = unname(TUNING_RULE_LABELS[TUNING_RULE_ORDER]),
    validation_score_name = unname(TUNING_RULE_SCORE_NAMES[TUNING_RULE_ORDER]),
    score_col = TUNING_RULE_ORDER,
    selected_col = c(
      "selected_by_validation_mse",
      "selected_by_validation_nll",
      "selected_by_validation_nll_no_logdet"
    ),
    stringsAsFactors = FALSE
  )
}

build_tuning_compare_selected_summary <- function(tune_grid_df) {
  if (!nrow(tune_grid_df)) return(data.frame())
  rule_specs <- tuning_rule_specs()
  split_keys <- split(
    tune_grid_df,
    interaction(tune_grid_df$seed, tune_grid_df$method, drop = TRUE)
  )
  rows <- lapply(split_keys, function(df) {
    lapply(seq_len(nrow(rule_specs)), function(i) {
      spec <- rule_specs[i, , drop = FALSE]
      idx <- safe_argmin(df[[spec$score_col]])
      chosen <- if (is.na(idx)) df[1L, , drop = FALSE] else df[idx, , drop = FALSE]
      data.frame(
        seed = df$seed[1],
        method = df$method[1],
        tuning_rule = spec$tuning_rule,
        tuning_rule_label = spec$tuning_rule_label,
        validation_score_name = spec$validation_score_name,
        validation_score_star = if (is.na(idx)) NA_real_ else chosen[[spec$score_col]],
        test_mse = if (is.na(idx)) NA_real_ else chosen$test_mse,
        lambda_primary_star = if (is.na(idx)) NA_real_ else chosen$lambda_primary,
        lambda_omega_star = if (is.na(idx)) NA_real_ else chosen$lambda_omega,
        step_star = if (is.na(idx)) NA_integer_ else chosen$step,
        fit_elapsed_time_sec = if (is.na(idx)) NA_real_ else chosen$fit_elapsed_time_sec,
        stringsAsFactors = FALSE
      )
    })
  })
  out <- bind_rows_safe_local(unlist(rows, recursive = FALSE))
  out$method <- factor(out$method, levels = METHOD_ORDER)
  out$tuning_rule <- factor(out$tuning_rule, levels = TUNING_RULE_ORDER)
  out <- out[order(out$seed, out$method, out$tuning_rule), , drop = FALSE]
  out$method <- as.character(out$method)
  out$tuning_rule <- as.character(out$tuning_rule)
  out
}

aggregate_tuning_compare_summary <- function(summary_df) {
  if (!nrow(summary_df)) return(data.frame())
  split_keys <- split(
    summary_df,
    interaction(summary_df$method, summary_df$tuning_rule, drop = TRUE)
  )
  rows <- lapply(split_keys, function(df) {
    data.frame(
      method = df$method[1],
      tuning_rule = df$tuning_rule[1],
      tuning_rule_label = df$tuning_rule_label[1],
      validation_score_name = df$validation_score_name[1],
      runs_completed = nrow(df),
      mean_validation_score_star = mean(df$validation_score_star, na.rm = TRUE),
      sd_validation_score_star = stats::sd(df$validation_score_star, na.rm = TRUE),
      mean_test_mse = mean(df$test_mse, na.rm = TRUE),
      sd_test_mse = stats::sd(df$test_mse, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe_local(rows)
  for (nm in names(out)) {
    if (startsWith(nm, "sd_")) out[[nm]][!is.finite(out[[nm]])] <- 0
  }
  out$method <- factor(out$method, levels = METHOD_ORDER)
  out$tuning_rule <- factor(out$tuning_rule, levels = TUNING_RULE_ORDER)
  out <- out[order(out$method, out$tuning_rule), , drop = FALSE]
  out$method <- as.character(out$method)
  out$tuning_rule <- as.character(out$tuning_rule)
  out
}

build_heatmap_values <- function(tune_grid_df) {
  if (!nrow(tune_grid_df)) return(data.frame())
  keys <- split(
    tune_grid_df,
    interaction(
      tune_grid_df$method,
      tune_grid_df$primary_index,
      tune_grid_df$omega_index,
      drop = TRUE
    )
  )
  rows <- lapply(keys, function(df) {
    data.frame(
      method = df$method[1],
      primary_index = df$primary_index[1],
      omega_index = df$omega_index[1],
      lambda_primary = df$lambda_primary[1],
      lambda_omega = df$lambda_omega[1],
      mean_validation_mse = mean(df$validation_mse, na.rm = TRUE),
      mean_test_mse = mean(df$test_mse, na.rm = TRUE),
      mean_fit_elapsed_time_sec = mean(df$fit_elapsed_time_sec, na.rm = TRUE),
      selected_count = sum(df$selected %in% 1L, na.rm = TRUE),
      selected_rate = mean(df$selected %in% 1L, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe_local(rows)
  out$method <- factor(out$method, levels = METHOD_ORDER)
  out <- out[order(out$method, out$primary_index, out$omega_index), , drop = FALSE]
  out$method <- as.character(out$method)
  out
}

compute_heatmap_selected_points <- function(heatmap_df) {
  if (!nrow(heatmap_df)) return(data.frame())
  rows <- lapply(split(heatmap_df, heatmap_df$method), function(df) {
    sel_idx <- which.max(df$selected_count)
    if (!length(sel_idx) || !is.finite(df$selected_count[sel_idx])) {
      sel_idx <- which.min(df$mean_validation_mse)
    }
    chosen <- df[sel_idx[1], , drop = FALSE]
    data.frame(
      method = chosen$method,
      primary_index = chosen$primary_index,
      omega_index = chosen$omega_index,
      lambda_primary = chosen$lambda_primary,
      lambda_omega = chosen$lambda_omega,
      selected_count = chosen$selected_count,
      selected_rate = chosen$selected_rate,
      stringsAsFactors = FALSE
    )
  })
  bind_rows_safe_local(rows)
}

build_histogram_html <- function(summary_df, png_path, html_path) {
  df <- summary_df
  df$method <- factor(df$method, levels = METHOD_ORDER)

  summary_stats <- aggregate(
    test_cmse ~ method,
    data = df,
    FUN = function(x) c(
      mean = mean(x),
      sd = stats::sd(x),
      min = min(x),
      max = max(x)
    )
  )
  summary_stats <- data.frame(
    method = summary_stats$method,
    mean_test_cmse = summary_stats$test_cmse[, "mean"],
    sd_test_cmse = summary_stats$test_cmse[, "sd"],
    min_test_cmse = summary_stats$test_cmse[, "min"],
    max_test_cmse = summary_stats$test_cmse[, "max"],
    stringsAsFactors = FALSE
  )

  p <- ggplot(df, aes(x = test_cmse)) +
    geom_histogram(
      bins = 8,
      boundary = 0,
      color = "#8a3f14",
      fill = "#d98c3c",
      linewidth = 0.4
    ) +
    geom_vline(
      data = summary_stats,
      aes(xintercept = mean_test_cmse),
      linetype = "dashed",
      color = "#4b2a15",
      linewidth = 0.6,
      inherit.aes = FALSE
    ) +
    facet_wrap(~ method, scales = "free_y", ncol = 1) +
    labs(
      title = sprintf("Ultimate Percival: histogram of test CMSE across %d seeds", length(unique(df$seed))),
      subtitle = "Validation-MSE tuning only; dashed line marks the method mean",
      x = "Test CMSE",
      y = "Count"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
  ggsave(png_path, p, width = 10, height = 12, dpi = 180)

  fmt <- function(x) formatC(x, digits = 6, format = "fg", flag = "#")
  table_rows <- apply(summary_stats, 1L, function(row) {
    sprintf(
      "<tr><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>",
      row[["method"]],
      fmt(as.numeric(row[["mean_test_cmse"]])),
      fmt(as.numeric(row[["sd_test_cmse"]])),
      fmt(as.numeric(row[["min_test_cmse"]])),
      fmt(as.numeric(row[["max_test_cmse"]]))
    )
  })

  lines <- c(
    "<!DOCTYPE html>",
    "<html><head><meta charset='utf-8'>",
    "<title>Ultimate Percival: test CMSE histogram</title>",
    "<style>",
    "body { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; margin: 28px; color: #222; }",
    "img { max-width: 100%; height: auto; display: block; margin: 18px 0 26px; }",
    "table { border-collapse: collapse; width: 100%; max-width: 900px; }",
    "th, td { border: 1px solid #d8c9b1; padding: 8px 10px; text-align: left; }",
    "th { background: #efe1c8; }",
    ".note { background: #f7f4ee; border-left: 4px solid #b35a1f; padding: 12px 14px; margin: 12px 0 20px; }",
    "</style></head><body>",
    sprintf("<h1>Ultimate Percival: test CMSE histogram across %d seeds</h1>", length(unique(df$seed))),
    sprintf("<div class='note'>Validation-MSE tuning only. Each facet uses the %d selected test-CMSE values for one solver. The dashed vertical line marks that solver's mean test CMSE.</div>", length(unique(df$seed))),
    sprintf("<img src='%s' alt='Histogram of test CMSE across seeds'>", basename(png_path)),
    "<h2>Summary</h2>",
    "<table><thead><tr><th>Method</th><th>Mean test CMSE</th><th>SD</th><th>Min</th><th>Max</th></tr></thead><tbody>",
    table_rows,
    "</tbody></table>",
    "</body></html>"
  )
  writeLines(lines, html_path)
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

save_grob_png <- function(grob_obj, out_path, width, height, res = 220L) {
  grDevices::png(out_path, width = width, height = height, units = "in", res = res)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::grid.draw(grob_obj)
}

save_aggregate_heatmap <- function(df, metric_col, fill_label, title_txt, out_path,
                                   selected_point = NULL, method_label = NA_character_) {
  p <- build_heatmap_plot(
    df,
    metric_col = metric_col,
    fill_label = fill_label,
    selected_point = selected_point,
    method_label = method_label,
    show_legend = TRUE
  )
  ggsave(out_path, p, width = 7.2, height = 6.0, dpi = 200)
}

render_aggregate_heatmaps <- function(heatmap_df) {
  rows <- list()
  selected_points <- compute_heatmap_selected_points(heatmap_df)
  metric_specs <- list(
    list(col = "mean_validation_mse", slug = "validation_mse", label = "Mean validation MSE"),
    list(col = "mean_test_mse", slug = "test_mse", label = "Mean test MSE"),
    list(col = "mean_fit_elapsed_time_sec", slug = "fit_elapsed_time_sec", label = "Mean fit elapsed time (sec)")
  )
  for (method_label in METHOD_ORDER) {
    method_df <- heatmap_df[heatmap_df$method == method_label, , drop = FALSE]
    selected_point <- selected_points[selected_points$method == method_label, , drop = FALSE]
    for (spec in metric_specs) {
      out_path <- file.path(
        OUTPUT_DIR,
        sprintf("ultimate_percival_3method_heatmap_%s_%s.png", spec$slug, method_slug(method_label))
      )
      save_aggregate_heatmap(
        method_df,
        metric_col = spec$col,
        fill_label = spec$label,
        title_txt = sprintf("Ultimate Percival %s: %s", method_label, spec$label),
        out_path = out_path,
        selected_point = selected_point,
        method_label = method_label
      )
      rows[[length(rows) + 1L]] <- data.frame(
        method = method_label,
        metric = spec$slug,
        png_path = basename(out_path),
        selected_lambda_primary = if (nrow(selected_point)) selected_point$lambda_primary[1] else NA_real_,
        selected_lambda_omega = if (nrow(selected_point)) selected_point$lambda_omega[1] else NA_real_,
        selected_count = if (nrow(selected_point)) selected_point$selected_count[1] else NA_real_,
        selected_rate = if (nrow(selected_point)) selected_point$selected_rate[1] else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  bind_rows_safe_local(rows)
}

render_seed_example_heatmaps <- function(tune_grid_df, example_seed = 390640L) {
  rows <- list()
  seed_df <- tune_grid_df[tune_grid_df$seed == example_seed, , drop = FALSE]
  if (!nrow(seed_df)) return(data.frame())
  metric_specs <- list(
    list(col = "validation_mse", slug = "validation_mse", label = "Validation MSE"),
    list(col = "test_mse", slug = "test_mse", label = "Test MSE"),
    list(col = "fit_elapsed_time_sec", slug = "fit_elapsed_time_sec", label = "Fit elapsed time (sec)")
  )
  for (method_label in METHOD_ORDER) {
    method_df <- seed_df[seed_df$method == method_label, , drop = FALSE]
    if (!nrow(method_df)) next
    selected_point <- method_df[method_df$selected %in% 1L, c("lambda_primary", "lambda_omega"), drop = FALSE]
    for (spec in metric_specs) {
      out_path <- file.path(
        OUTPUT_DIR,
        sprintf(
          "ultimate_percival_3method_seed%d_%s_heatmap_%s.png",
          as.integer(example_seed),
          spec$slug,
          method_slug(method_label)
        )
      )
      save_aggregate_heatmap(
        method_df,
        metric_col = spec$col,
        fill_label = spec$label,
        title_txt = sprintf("Ultimate Percival seed %d %s: %s", as.integer(example_seed), method_label, spec$label),
        out_path = out_path,
        selected_point = if (identical(spec$slug, "validation_mse")) selected_point else NULL,
        method_label = method_label
      )
      rows[[length(rows) + 1L]] <- data.frame(
        seed = as.integer(example_seed),
        method = method_label,
        metric = spec$slug,
        png_path = basename(out_path),
        stringsAsFactors = FALSE
      )
    }
  }
  bind_rows_safe_local(rows)
}

render_seed_example_row_plots <- function(tune_grid_df, example_seed = 390640L) {
  seed_df <- tune_grid_df[tune_grid_df$seed == example_seed, , drop = FALSE]
  if (!nrow(seed_df)) return(data.frame())
  rows <- list()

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
  mrce_elapsed_limits <- range(mrce_df$fit_elapsed_time_sec, finite = TRUE)
  pg_elapsed_limits <- range(pg_df$fit_elapsed_time_sec, finite = TRUE)

  mrce_validation_plot <- build_heatmap_plot(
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
  legacy_validation_plot <- build_heatmap_plot(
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
  aggressive_validation_plot <- build_heatmap_plot(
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
  mrce_validation_legend <- extract_legend_grob(build_heatmap_plot(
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
  pg_validation_legend <- extract_legend_grob(build_heatmap_plot(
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
  validation_out <- file.path(
    OUTPUT_DIR,
    sprintf("ultimate_percival_3method_seed%d_validation_mse_row.png", as.integer(example_seed))
  )
  grDevices::png(validation_out, width = 18.0, height = 5.8, units = "in", res = 240)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1L,
    ncol = 4L,
    widths = grid::unit(c(1, 1, 1, 0.68), "null")
  )))
  draw_into_layout_cell(mrce_validation_plot, 1L, 1L)
  draw_into_layout_cell(legacy_validation_plot, 1L, 2L)
  draw_into_layout_cell(aggressive_validation_plot, 1L, 3L)
  grid::pushViewport(grid::viewport(layout.pos.row = 1L, layout.pos.col = 4L))
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 2L,
    ncol = 1L,
    heights = grid::unit(c(1, 1), "null")
  )))
  draw_into_layout_cell(mrce_validation_legend, 1L, 1L)
  draw_into_layout_cell(pg_validation_legend, 2L, 1L)
  grid::popViewport(2L)
  grDevices::dev.off()
  rows[[length(rows) + 1L]] <- data.frame(
    seed = as.integer(example_seed),
    metric = "validation_mse",
    png_path = basename(validation_out),
    stringsAsFactors = FALSE
  )

  mrce_elapsed_plot <- build_heatmap_plot(
    mrce_df,
    metric_col = "fit_elapsed_time_sec",
    fill_label = "Fit elapsed time (sec)",
    selected_point = NULL,
    method_label = "MRCE",
    show_legend = FALSE,
    low_color = mrce_red_low,
    high_color = mrce_red_high,
    value_limits = mrce_elapsed_limits
  )
  mrce_elapsed_legend <- extract_legend_grob(build_heatmap_plot(
    mrce_df,
    metric_col = "fit_elapsed_time_sec",
    fill_label = "Fit elapsed time (sec)",
    selected_point = NULL,
    method_label = "MRCE",
    show_legend = TRUE,
    low_color = mrce_red_low,
    high_color = mrce_red_high,
    value_limits = mrce_elapsed_limits
  ))
  mrce_elapsed_plot_out <- file.path(
    OUTPUT_DIR,
    sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_mrce_plot.png", as.integer(example_seed))
  )
  ggsave(mrce_elapsed_plot_out, mrce_elapsed_plot, width = 6.2, height = 5.8, dpi = 240)
  mrce_elapsed_legend_out <- file.path(
    OUTPUT_DIR,
    sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_mrce_legend.png", as.integer(example_seed))
  )
  save_grob_png(mrce_elapsed_legend, mrce_elapsed_legend_out, width = 2.9, height = 4.8, res = 240L)
  rows[[length(rows) + 1L]] <- data.frame(
    seed = as.integer(example_seed),
    metric = "fit_elapsed_time_mrce_legend",
    png_path = basename(mrce_elapsed_legend_out),
    stringsAsFactors = FALSE
  )
  rows[[length(rows) + 1L]] <- data.frame(
    seed = as.integer(example_seed),
    metric = "fit_elapsed_time_mrce_plot",
    png_path = basename(mrce_elapsed_plot_out),
    stringsAsFactors = FALSE
  )

  legacy_elapsed_plot <- build_heatmap_plot(
    legacy_df,
    metric_col = "fit_elapsed_time_sec",
    fill_label = "Fit elapsed time (sec)",
    selected_point = NULL,
    method_label = "Legacy_PG",
    show_legend = FALSE,
    low_color = pg_blue_low,
    high_color = pg_blue_high,
    value_limits = pg_elapsed_limits
  )
  aggressive_elapsed_plot <- build_heatmap_plot(
    aggressive_df,
    metric_col = "fit_elapsed_time_sec",
    fill_label = "Fit elapsed time (sec)",
    selected_point = NULL,
    method_label = "Aggressive_PG",
    show_legend = FALSE,
    low_color = pg_blue_low,
    high_color = pg_blue_high,
    value_limits = pg_elapsed_limits
  )
  pg_elapsed_legend <- extract_legend_grob(build_heatmap_plot(
    legacy_df,
    metric_col = "fit_elapsed_time_sec",
    fill_label = "Fit elapsed time (sec)",
    selected_point = NULL,
    method_label = "Legacy_PG",
    show_legend = TRUE,
    low_color = pg_blue_low,
    high_color = pg_blue_high,
    value_limits = pg_elapsed_limits
  ))
  pg_elapsed_legend_out <- file.path(
    OUTPUT_DIR,
    sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_pg_legend.png", as.integer(example_seed))
  )
  save_grob_png(pg_elapsed_legend, pg_elapsed_legend_out, width = 2.9, height = 4.8, res = 240L)
  pg_elapsed_row_out <- file.path(
    OUTPUT_DIR,
    sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_pg_row.png", as.integer(example_seed))
  )
  grDevices::png(pg_elapsed_row_out, width = 12.8, height = 5.8, units = "in", res = 240)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1L,
    ncol = 2L,
    widths = grid::unit(c(1, 1), "null")
  )))
  draw_into_layout_cell(legacy_elapsed_plot, 1L, 1L)
  draw_into_layout_cell(aggressive_elapsed_plot, 1L, 2L)
  grid::popViewport()
  grDevices::dev.off()
  rows[[length(rows) + 1L]] <- data.frame(
    seed = as.integer(example_seed),
    metric = "fit_elapsed_time_pg_legend",
    png_path = basename(pg_elapsed_legend_out),
    stringsAsFactors = FALSE
  )
  rows[[length(rows) + 1L]] <- data.frame(
    seed = as.integer(example_seed),
    metric = "fit_elapsed_time_pg_row",
    png_path = basename(pg_elapsed_row_out),
    stringsAsFactors = FALSE
  )

  elapsed_row_out <- file.path(
    OUTPUT_DIR,
    sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_row.png", as.integer(example_seed))
  )
  grDevices::png(elapsed_row_out, width = 18.0, height = 5.8, units = "in", res = 240)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 1L,
    ncol = 4L,
    widths = grid::unit(c(1, 1, 1, 0.68), "null")
  )))
  draw_into_layout_cell(mrce_elapsed_plot, 1L, 1L)
  draw_into_layout_cell(legacy_elapsed_plot, 1L, 2L)
  draw_into_layout_cell(aggressive_elapsed_plot, 1L, 3L)
  grid::pushViewport(grid::viewport(layout.pos.row = 1L, layout.pos.col = 4L))
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 2L,
    ncol = 1L,
    heights = grid::unit(c(1, 1), "null")
  )))
  draw_into_layout_cell(mrce_elapsed_legend, 1L, 1L)
  draw_into_layout_cell(pg_elapsed_legend, 2L, 1L)
  grid::popViewport(2L)
  grDevices::dev.off()
  rows[[length(rows) + 1L]] <- data.frame(
    seed = as.integer(example_seed),
    metric = "fit_elapsed_time",
    png_path = basename(elapsed_row_out),
    stringsAsFactors = FALSE
  )

  bind_rows_safe_local(rows)
}

convert_html_to_pdf <- function(html_path, pdf_path) {
  chrome <- "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
  if (!file.exists(chrome) || !file.exists(html_path)) return(invisible(FALSE))
  status <- tryCatch(
    system2(
      chrome,
      args = c(
        "--headless=new",
        "--disable-gpu",
        "--allow-file-access-from-files",
        sprintf("--print-to-pdf=%s", pdf_path),
        sprintf("file://%s", normalizePath(html_path))
      ),
      stdout = FALSE,
      stderr = FALSE
    ),
    error = function(e) 1L
  )
  invisible(identical(status, 0L) && file.exists(pdf_path))
}

write_report_html <- function(config_df, aggregate_df, summary_df, out_html,
                              row_manifest_df = data.frame(), example_seed = NA_integer_) {
  compact_df <- data.frame(
    method = aggregate_df$method,
    `mean_validation_MSE_star (sd)` = sprintf(
      "%s (%s)",
      fmt_num(aggregate_df$mean_validation_mse_star, digits = 6L),
      fmt_num(aggregate_df$sd_validation_mse_star, digits = 6L)
    ),
    `test MSE (sd)` = sprintf(
      "%s (%s)",
      fmt_num(aggregate_df$mean_test_mse, digits = 6L),
      fmt_num(aggregate_df$sd_test_mse, digits = 6L)
    ),
    `test CMSE (sd)` = sprintf(
      "%s (%s)",
      fmt_num(aggregate_df$mean_test_cmse, digits = 6L),
      fmt_num(aggregate_df$sd_test_cmse, digits = 6L)
    ),
    `elapsed time (sec)` = fmt_num(aggregate_df$mean_grid_fit_elapsed_time_sec, digits = 3L),
    stringsAsFactors = FALSE
  )
  summary_table <- html_table(compact_df, digits = 6L)

  row_sections <- character(0)
  if (nrow(row_manifest_df)) {
    get_png <- function(metric_key) {
      row <- row_manifest_df[row_manifest_df$metric == metric_key, , drop = FALSE]
      if (!nrow(row)) return(NA_character_)
      row$png_path[1]
    }
    validation_png <- get_png("validation_mse")
    elapsed_png <- get_png("fit_elapsed_time")
    mrce_legend_png <- get_png("fit_elapsed_time_mrce_legend")
    mrce_plot_png <- get_png("fit_elapsed_time_mrce_plot")
    pg_legend_png <- get_png("fit_elapsed_time_pg_legend")
    pg_row_png <- get_png("fit_elapsed_time_pg_row")

    if (is.character(validation_png) && nzchar(validation_png)) {
      row_sections <- c(
        row_sections,
        "  <section class='card'>",
        "    <h2>Validation MSE</h2>",
        paste0(
          "    <p>Seed <code>", as.integer(example_seed),
          "</code>. Left-to-right order is <code>MRCE</code>, <code>Legacy_PG</code>, <code>Aggressive_PG</code>. The right-side legend column stacks the MRCE red/white legend above the shared PG blue/white legend. The red marker identifies the selected validation-MSE model.</p>"
        ),
        paste0(
          "    <img src='", html_escape(validation_png),
          "' alt='Seed ", as.integer(example_seed), " validation MSE row plot' />"
        ),
        "  </section>"
      )
    }

    if (is.character(elapsed_png) && nzchar(elapsed_png)) {
      row_sections <- c(
        row_sections,
        "  <section class='card'>",
        "    <h2>Fit elapsed time</h2>",
        paste0(
          "    <p>Seed <code>", as.integer(example_seed),
          "</code>. Left-to-right order is <code>MRCE</code>, <code>Legacy_PG</code>, <code>Aggressive_PG</code>. The right-side legend column stacks the MRCE red/white legend above the shared PG blue/white legend. No red markers are shown.</p>"
        ),
        paste0(
          "    <img src='", html_escape(elapsed_png),
          "' alt='Seed ", as.integer(example_seed), " fit elapsed time row plot' />"
        ),
        "  </section>"
      )
    } else if (all(is.character(c(mrce_legend_png, mrce_plot_png, pg_legend_png, pg_row_png))) &&
               all(nzchar(c(mrce_legend_png, mrce_plot_png, pg_legend_png, pg_row_png)))) {
      row_sections <- c(
        row_sections,
        "  <section class='card'>",
        "    <h2>Fit elapsed time</h2>",
        paste0(
          "    <p>Seed <code>", as.integer(example_seed),
          "</code>. The first two PNGs are the MRCE legend and MRCE heatmap. The next two PNGs are the shared PG legend and the two-panel PG row ordered <code>Legacy_PG</code>, <code>Aggressive_PG</code>. No red markers are shown.</p>"
        ),
        paste0("    <img src='", html_escape(mrce_legend_png), "' alt='MRCE elapsed-time legend' />"),
        paste0("    <img src='", html_escape(mrce_plot_png), "' alt='MRCE elapsed-time heatmap' />"),
        paste0("    <img src='", html_escape(pg_legend_png), "' alt='PG elapsed-time legend' />"),
        paste0("    <img src='", html_escape(pg_row_png), "' alt='PG elapsed-time row plot' />"),
        "  </section>"
      )
    }
  }

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "  <meta charset='utf-8' />",
    "  <title>Ultimate Percival 3-Method Summary</title>",
    "  <style>",
    "    body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; background: #f7f2ea; line-height: 1.45; }",
    "    main { max-width: 1320px; margin: 0 auto; }",
    "    .card { background: #fffdfa; border: 1px solid #d9cfbf; padding: 18px 20px; margin: 18px 0; }",
    "    table { width: 100%; border-collapse: collapse; margin-top: 12px; font-size: 14px; }",
    "    th, td { border: 1px solid #d8d1c4; padding: 7px 8px; text-align: left; vertical-align: top; }",
    "    th { background: #efe5d6; }",
    "    code { background: #efe8df; padding: 1px 4px; border-radius: 3px; }",
    "    img { max-width: 100%; border: 1px solid #d8d1c4; background: white; display: block; }",
    "  </style>",
    "</head>",
    "<body>",
    "<main>",
    "  <h1>Ultimate Percival: concise real-data summary</h1>",
    "  <div class='card'>",
    "    <p>This concise report keeps only the paper-facing summary table and the seed-<code>390640</code> paper figures.</p>",
    "    <p>Axis mapping verified from code: the x-axis is always <code>\\lambda_\\Omega</code>; the y-axis is <code>\\lambda_\\beta</code> for <code>MRCE</code> and <code>\\lambda_\\gamma</code> for <code>Legacy_PG</code> and <code>Aggressive_PG</code>.</p>",
    "  </div>",
    "  <section class='card'><h2>Summary Table</h2>",
    summary_table,
    "  </section>",
    row_sections,
    "</main>",
    "</body>",
    "</html>"
  )
  writeLines(lines, out_html)
}

write_tuning_compare_report_html <- function(config_df, aggregate_df, out_html) {
  compact_df <- data.frame(
    method = aggregate_df$method,
    tuning_rule = aggregate_df$tuning_rule_label,
    runs_completed = aggregate_df$runs_completed,
    `validation score mean (sd)` = sprintf(
      "%s (%s)",
      fmt_num(aggregate_df$mean_validation_score_star, digits = 6L),
      fmt_num(aggregate_df$sd_validation_score_star, digits = 6L)
    ),
    `test MSE mean (sd)` = sprintf(
      "%s (%s)",
      fmt_num(aggregate_df$mean_test_mse, digits = 6L),
      fmt_num(aggregate_df$sd_test_mse, digits = 6L)
    ),
    stringsAsFactors = FALSE
  )
  summary_table <- html_table(compact_df, digits = 6L)
  seed_count <- config_df$value[config_df$setting == "seed_count"]
  if (!length(seed_count) || !nzchar(seed_count[1])) seed_count <- "100"

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "  <meta charset='utf-8' />",
    "  <title>Ultimate Percival Holdout Tuning Comparison</title>",
    "  <style>",
    "    body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; background: #f7f2ea; line-height: 1.45; }",
    "    main { max-width: 1100px; margin: 0 auto; }",
    "    .card { background: #fffdfa; border: 1px solid #d9cfbf; padding: 18px 20px; margin: 18px 0; }",
    "    table { width: 100%; border-collapse: collapse; margin-top: 12px; font-size: 14px; }",
    "    th, td { border: 1px solid #d8d1c4; padding: 7px 8px; text-align: left; vertical-align: top; }",
    "    th { background: #efe5d6; }",
    "    code { background: #efe8df; padding: 1px 4px; border-radius: 3px; }",
    "  </style>",
    "</head>",
    "<body>",
    "<main>",
    "  <h1>Ultimate Percival: holdout tuning-rule comparison</h1>",
    "  <div class='card'>",
    sprintf("    <p>This report compares three penalty-selection rules on the existing <code>%s</code> deterministic real-data splits.</p>", html_escape(seed_count[1])),
    "    <p>Validation uses the current holdout split only, not K-fold CV. All models are tuned on validation only, and the final comparison metric in this report is test MSE.</p>",
    "  </div>",
    "  <section class='card'><h2>Summary Table</h2>",
    summary_table,
    "  </section>",
    "</main>",
    "</body>",
    "</html>"
  )
  writeLines(lines, out_html)
}

build_paths <- function(master_seed) {
  list(
    summary_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_summary_seed%d.csv", master_seed)),
    aggregate_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_aggregate_seed%d.csv", master_seed)),
    status_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_status_seed%d.csv", master_seed)),
    tune_grid_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tune_grid_seed%d.csv", master_seed)),
    heatmap_values_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_aggregate_heatmap_values_seed%d.csv", master_seed)),
    heatmap_manifest_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_aggregate_heatmap_manifest_seed%d.csv", master_seed)),
    split_manifest_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_split_manifest_seed%d.csv", master_seed)),
    preprocessing_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_preprocessing_seed%d.csv", master_seed)),
    config_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_config_seed%d.csv", master_seed)),
    acceptance_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_acceptance_seed%d.csv", master_seed)),
    report_html = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_report_seed%d.html", master_seed)),
    report_pdf = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_report_seed%d.pdf", master_seed)),
    tuning_compare_summary_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tuning_compare_summary_seed%d.csv", master_seed)),
    tuning_compare_aggregate_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tuning_compare_aggregate_seed%d.csv", master_seed)),
    tuning_compare_tune_grid_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tuning_compare_tune_grid_seed%d.csv", master_seed)),
    tuning_compare_report_html = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tuning_compare_report_seed%d.html", master_seed)),
    tuning_compare_report_pdf = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tuning_compare_report_seed%d.pdf", master_seed)),
    tuning_compare_acceptance_csv = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_tuning_compare_acceptance_seed%d.csv", master_seed)),
    histogram_png = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_test_cmse_histogram_seed%d.png", master_seed)),
    histogram_html = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_test_cmse_histogram_seed%d.html", master_seed)),
    settings_md = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_paper_settings_seed%d.md", master_seed)),
    prompt_txt = file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_chatgpt_pro54_prompt_seed%d.txt", master_seed))
  )
}

run_psock_lapply <- function(task_ids, task_fun, worker_count) {
  worker_count <- as.integer(max(1L, worker_count))
  if (worker_count <= 1L || length(task_ids) <= 1L) {
    return(lapply(task_ids, task_fun))
  }
  export_env <- environment(task_fun)
  export_names <- unique(c(
    "task_fun",
    ls(envir = globalenv(), all.names = TRUE),
    ls(envir = export_env, all.names = TRUE)
  ))
  cl <- parallel::makePSOCKcluster(worker_count, outfile = "")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, {
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1"
    )
    NULL
  })
  parallel::clusterExport(cl, varlist = export_names, envir = export_env)
  parallel::parLapplyLB(cl, task_ids, task_fun)
}

fit_method_grid <- function(merlin, train, validation, test, method_spec, grid_df, mrce_fun,
                            study_cfg, run_seed, mrce_grid_n_cores = 1L) {
  method_fit_fun <- function(lambda_primary, lambda_omega) {
    if (identical(method_spec$family, "mrce")) {
      fit_mrce_single_original(
        merlin = merlin,
        train = train,
        mrce_fun = mrce_fun,
        lambda_primary = lambda_primary,
        lambda_omega = lambda_omega,
        method_label = method_spec$label
      )
    } else {
      fit_scr_single_sparse(
        merlin = merlin,
        train = train,
        study_cfg = study_cfg,
        method_spec = method_spec,
        lambda_primary = lambda_primary,
        lambda_omega = lambda_omega
      )
    }
  }

  task_fun <- function(i) {
    fit_out <- method_fit_fun(grid_df$lambda_primary[i], grid_df$lambda_omega[i])
    fit_out$grid_step <- grid_df$step[i]
    fit_out
  }

  method_worker_count <- if (identical(method_spec$family, "mrce")) mrce_grid_n_cores else 1L
  message(sprintf("[seed %d] Fitting %s grid (%d points, fit workers = %d)...",
                  run_seed, method_spec$label, nrow(grid_df), method_worker_count))
  grid_elapsed <- system.time({
    fit_results <- run_psock_lapply(seq_len(nrow(grid_df)), task_fun, method_worker_count)
  })[["elapsed"]]

  message(sprintf("[seed %d] Evaluating validation/test metrics for %s...", run_seed, method_spec$label))
  val_eval_elapsed <- system.time({
    validation_score_mat <- t(vapply(
      fit_results,
      function(res) score_holdout_validation_from_estimator(
        merlin,
        res$estimator,
        validation$X_raw,
        validation$Y_raw
      ),
      numeric(4)
    ))
  })[["elapsed"]]
  validation_score_mat <- as.matrix(validation_score_mat)
  colnames(validation_score_mat) <- c(
    "validation_mse",
    "validation_nll",
    "validation_nll_no_logdet",
    "omega_logdet"
  )
  validation_mse <- validation_score_mat[, "validation_mse"]
  validation_nll <- validation_score_mat[, "validation_nll"]
  validation_nll_no_logdet <- validation_score_mat[, "validation_nll_no_logdet"]
  omega_logdet <- validation_score_mat[, "omega_logdet"]
  test_mse <- vapply(
    fit_results,
    function(res) raw_split_mse_from_estimator(res$estimator, test$X_raw, test$Y_raw),
    numeric(1)
  )

  best_idx <- safe_argmin(validation_mse)
  if (is.na(best_idx)) stop("No finite validation MSE for method ", method_spec$label, ".")
  best_idx_nll <- safe_argmin(validation_nll)
  best_idx_nll_no_logdet <- safe_argmin(validation_nll_no_logdet)
  selected_fit <- fit_results[[best_idx]]$estimator
  selected_row <- grid_df[best_idx, , drop = FALSE]
  selected_val_cmse <- raw_split_cmse_from_estimator(
    merlin, selected_fit, validation$X_raw, validation$Y_raw, train$x_bar, train$y_bar
  )
  selected_test_cmse <- raw_split_cmse_from_estimator(
    merlin, selected_fit, test$X_raw, test$Y_raw, train$x_bar, train$y_bar
  )
  cmse_check <- check_cmse_formula_consistency(
    merlin, selected_fit, validation$X_raw, validation$Y_raw, train$x_bar, train$y_bar
  )

  selected_by_validation_mse <- integer(nrow(grid_df))
  selected_by_validation_nll <- integer(nrow(grid_df))
  selected_by_validation_nll_no_logdet <- integer(nrow(grid_df))
  selected_by_validation_mse[best_idx] <- 1L
  if (!is.na(best_idx_nll)) selected_by_validation_nll[best_idx_nll] <- 1L
  if (!is.na(best_idx_nll_no_logdet)) {
    selected_by_validation_nll_no_logdet[best_idx_nll_no_logdet] <- 1L
  }

  score_df_compare <- data.frame(
    seed = run_seed,
    method = method_spec$label,
    step = grid_df$step,
    primary_index = grid_df$primary_index,
    omega_index = grid_df$omega_index,
    lambda_primary = grid_df$lambda_primary,
    lambda_omega = grid_df$lambda_omega,
    validation_mse = validation_mse,
    validation_nll = validation_nll,
    validation_nll_no_logdet = validation_nll_no_logdet,
    omega_logdet = omega_logdet,
    test_mse = test_mse,
    fit_elapsed_time_sec = vapply(fit_results, function(res) res$fit_elapsed_time_sec, numeric(1)),
    selected = selected_by_validation_mse,
    selected_by_validation_mse = selected_by_validation_mse,
    selected_by_validation_nll = selected_by_validation_nll,
    selected_by_validation_nll_no_logdet = selected_by_validation_nll_no_logdet,
    stringsAsFactors = FALSE
  )
  score_df <- score_df_compare[, c(
    "seed",
    "method",
    "step",
    "primary_index",
    "omega_index",
    "lambda_primary",
    "lambda_omega",
    "validation_mse",
    "test_mse",
    "fit_elapsed_time_sec",
    "selected"
  ), drop = FALSE]

  summary_row <- data.frame(
    seed = run_seed,
    method = method_spec$label,
    lambda_primary_star = selected_row$lambda_primary,
    lambda_omega_star = selected_row$lambda_omega,
    validation_mse_star = validation_mse[best_idx],
    validation_cmse_star = selected_val_cmse,
    test_mse = test_mse[best_idx],
    test_cmse = selected_test_cmse,
    grid_fit_elapsed_time_sec = grid_elapsed,
    validation_eval_elapsed_time_sec = val_eval_elapsed,
    converged = if (!is.null(selected_fit$converged)) selected_fit$converged else TRUE,
    stop_reason = if (!is.null(selected_fit$stop_reason)) selected_fit$stop_reason else "fit_completed",
    outer_iters = if (!is.null(selected_fit$outer_iters)) selected_fit$outer_iters else NA_real_,
    pn_inner_admm_iters_total = if (!is.null(selected_fit$pn_inner_admm_iters_total)) selected_fit$pn_inner_admm_iters_total else NA_real_,
    omega_prox_admm_iters_total = if (!is.null(selected_fit$omega_prox_admm_iters_total)) selected_fit$omega_prox_admm_iters_total else NA_real_,
    omega_output_mode = if (!is.null(selected_fit$omega_output_mode)) selected_fit$omega_output_mode else if (identical(method_spec$family, "mrce")) "native" else "sparse",
    omega_delta_psd_ok = if (!is.null(selected_fit$omega_delta_psd_ok)) selected_fit$omega_delta_psd_ok else NA,
    cmse_formula_max_abs_diff = cmse_check$max_abs_mu_diff,
    cmse_formula_diff = cmse_check$cmse_diff,
    cmse_formula_check_passed = cmse_check$passed,
    stringsAsFactors = FALSE
  )

  status_row <- data.frame(
    seed = run_seed,
    method = method_spec$label,
    status = "completed",
    message = "",
    grid_fit_elapsed_time_sec = grid_elapsed,
    failed_grid_fits = sum(!is.finite(validation_mse) | !is.finite(test_mse)),
    stringsAsFactors = FALSE
  )

  list(
    summary = summary_row,
    status = status_row,
    tune_grid = score_df,
    tuning_compare_grid = score_df_compare
  )
}

run_single_seed <- function(repo_root, run_seed, grid_size, ratio_lambda, mrce_grid_n_cores) {
  deps <- load_dependency_envs(repo_root)
  merlin <- deps$merlin
  data_obj <- load_percival_dataset(deps$dataset_path)
  split_obj <- draw_mouse_split_5_5_5(data_obj$df$MouseID_base, seed = run_seed)
  prep <- build_shared_preprocessing(
    X_full = data_obj$X_full,
    Y_full = data_obj$Y_full,
    split_obj = split_obj,
    x_colnames = data_obj$x_colnames,
    y_colnames = data_obj$y_colnames
  )

  train <- merlin$attach_training_preprocess(
    list(X_raw = prep$train$X_raw, Y_raw = prep$train$Y_raw),
    predictor_preprocess_mode = "center_and_scale"
  )
  validation <- list(X_raw = prep$validation$X_raw, Y_raw = prep$validation$Y_raw)
  test <- list(X_raw = prep$test$X_raw, Y_raw = prep$test$Y_raw)

  study_cfg <- list(
    n_train = nrow(train$X_raw),
    p = ncol(train$X_raw),
    q = ncol(train$Y_raw),
    K = grid_size * grid_size,
    ratio_lambda = ratio_lambda
  )
  method_specs <- build_method_specs(merlin, study_cfg)

  mrce_maxima <- merlin$compute_mrce_lambda_max(train$Xc, train$Y_raw)
  scr_maxima <- merlin$compute_centered_scr_lambda_max(train$Xc, train$Yc)
  mrce_grid <- merlin$build_2d_lambda_grid_generic(
    mrce_maxima$lambda_primary_0,
    mrce_maxima$lambda_omega_0,
    grid_size,
    ratio_lambda
  )
  scr_grid <- merlin$build_2d_lambda_grid_generic(
    scr_maxima$lambda_primary_0,
    scr_maxima$lambda_omega_0,
    grid_size,
    ratio_lambda
  )

  summary_rows <- list()
  status_rows <- list()
  tune_rows <- list()
  tuning_compare_rows <- list()
  for (method_spec in method_specs) {
    method_grid <- if (identical(method_spec$family, "mrce")) mrce_grid else scr_grid
    method_result <- tryCatch(
      fit_method_grid(
        merlin = merlin,
        train = train,
        validation = validation,
        test = test,
        method_spec = method_spec,
        grid_df = method_grid,
        mrce_fun = deps$mrce_fun,
        study_cfg = study_cfg,
        run_seed = run_seed,
        mrce_grid_n_cores = mrce_grid_n_cores
      ),
      error = function(e) {
        list(
          summary = NULL,
          status = data.frame(
            seed = run_seed,
            method = method_spec$label,
            status = "failed",
            message = conditionMessage(e),
            grid_fit_elapsed_time_sec = NA_real_,
            failed_grid_fits = NA_real_,
            stringsAsFactors = FALSE
          ),
          tune_grid = NULL,
          tuning_compare_grid = NULL
        )
      }
    )
    summary_rows[[length(summary_rows) + 1L]] <- method_result$summary
    status_rows[[length(status_rows) + 1L]] <- method_result$status
    tune_rows[[length(tune_rows) + 1L]] <- method_result$tune_grid
    tuning_compare_rows[[length(tuning_compare_rows) + 1L]] <- method_result$tuning_compare_grid
  }

  preprocessing_row <- data.frame(
    seed = run_seed,
    train_rows = nrow(train$X_raw),
    validation_rows = nrow(validation$X_raw),
    test_rows = nrow(test$X_raw),
    predictors_kept = ncol(train$X_raw),
    responses_kept = ncol(train$Y_raw),
    predictor_preprocess_mode = train$predictor_preprocess_mode,
    dx_train_scale_match = isTRUE(all.equal(as.numeric(diag(train$D_x)), as.numeric(prep$scale_x), tolerance = 1e-10)),
    train_x_center_absmax = max(abs(colMeans(train$Xc))),
    train_y_center_absmax = max(abs(colMeans(train$Yc))),
    stringsAsFactors = FALSE
  )

  list(
    seed = run_seed,
    summary = bind_rows_safe_local(summary_rows),
    status = bind_rows_safe_local(status_rows),
    tune_grid = bind_rows_safe_local(tune_rows),
    tuning_compare_grid = bind_rows_safe_local(tuning_compare_rows),
    split_manifest = transform(split_obj$split_df, seed = run_seed),
    preprocessing = preprocessing_row
  )
}

run_seed_workers <- function(repo_root, run_seeds, grid_size, ratio_lambda, seed_workers, mrce_grid_n_cores) {
  seed_worker <- function(i) {
    run_seed <- run_seeds[i]
    message(sprintf("Starting seed %d (%d/%d)...", run_seed, i, length(run_seeds)))
    set_single_thread_env()
    tryCatch(
      run_single_seed(
        repo_root = repo_root,
        run_seed = run_seed,
        grid_size = grid_size,
        ratio_lambda = ratio_lambda,
        mrce_grid_n_cores = mrce_grid_n_cores
      ),
      error = function(e) {
        list(
          seed = run_seed,
          summary = data.frame(),
          status = data.frame(
            seed = run_seed,
            method = "(seed setup)",
            status = "failed",
            message = conditionMessage(e),
            grid_fit_elapsed_time_sec = NA_real_,
            failed_grid_fits = NA_real_,
            stringsAsFactors = FALSE
          ),
          tune_grid = data.frame(),
          tuning_compare_grid = data.frame(),
          split_manifest = data.frame(),
          preprocessing = data.frame(
            seed = run_seed,
            train_rows = NA_integer_,
            validation_rows = NA_integer_,
            test_rows = NA_integer_,
            predictors_kept = NA_integer_,
            responses_kept = NA_integer_,
            predictor_preprocess_mode = NA_character_,
            dx_train_scale_match = NA,
            train_x_center_absmax = NA_real_,
            train_y_center_absmax = NA_real_,
            stringsAsFactors = FALSE
          )
        )
      }
    )
  }

  worker_idx <- seq_along(run_seeds)
  worker_count <- min(length(run_seeds), as.integer(max(1L, seed_workers)))
  if (worker_count <= 1L) {
    return(lapply(worker_idx, seed_worker))
  }

  export_env <- environment(seed_worker)
  export_names <- unique(c(
    ls(envir = globalenv(), all.names = TRUE),
    ls(envir = export_env, all.names = TRUE)
  ))
  cl <- parallel::makePSOCKcluster(worker_count, outfile = "")
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, {
    Sys.setenv(
      OMP_NUM_THREADS = "1",
      OPENBLAS_NUM_THREADS = "1",
      MKL_NUM_THREADS = "1",
      VECLIB_MAXIMUM_THREADS = "1"
    )
    suppressPackageStartupMessages({
      library(ggplot2)
      library(readxl)
    })
    NULL
  })
  parallel::clusterExport(cl, varlist = export_names, envir = export_env)
  parallel::parLapplyLB(cl, worker_idx, seed_worker)
}

normalize_split_manifest <- function(df) {
  keep <- c("seed", "MouseID_base", "row_index", "split")
  df <- df[, keep, drop = FALSE]
  df <- df[order(df$seed, df$MouseID_base, df$row_index, df$split), , drop = FALSE]
  rownames(df) <- NULL
  df
}

compare_reference_split_manifest <- function(split_manifest_df, reference_path) {
  if (!file.exists(reference_path)) return(TRUE)
  ref <- read.csv(reference_path, stringsAsFactors = FALSE)
  target <- normalize_split_manifest(split_manifest_df)
  ref <- normalize_split_manifest(ref[ref$seed %in% unique(target$seed), , drop = FALSE])
  identical(ref, target)
}

write_readme <- function() {
  path <- file.path(SCRIPT_DIR, "README.md")
  lines <- c(
    "# Ultimate Percival",
    "",
    "This is the cleaned final 3-method package for the 77-protein real-data study.",
    "",
    "Kept methods:",
    "- `MRCE`",
    "- `Legacy_PG`",
    "- `Aggressive_PG`",
    "",
    "Study settings:",
    "- 100 archived seeds from master seed `20260328`",
    "- shared per-mouse `5/5/5` train/validation/test splits",
    "- train-only centering and scaling of `X`",
    "- train-only centering of `Y` for fitting",
    "- validation tuned by `validation_mse` only",
    "- test reporting includes both `test_mse` and `test_cmse`",
    "",
    "Run:",
    "```bash",
    "Rscript sec_realdata_workflow.R",
    "```",
    "",
    "Useful env vars:",
    "- `RUN_SEED` default `20260328`",
    "- `N_SEEDS` default `100`",
    "- `GRID_SIZE` fixed `7`",
    "- `RATIO_LAMBDA` fixed `1e-5`",
    "- `SEED_WORKERS`",
    "- `MRCE_GRID_N_CORES`",
    "",
    "Outputs are written into `outputs_final/`. The canonical per-grid matrix CSV includes only the kept methods and records `validation_mse`, `test_mse`, `fit_elapsed_time_sec`, and the selected grid point."
  )
  writeLines(lines, path)
}

describe_png_file <- function(fname) {
  if (grepl("_seed390640_validation_mse_row\\.png$", fname)) {
    return("Paper-facing combined validation-MSE PNG for seed 390640. Left-to-right plots are MRCE, Legacy_PG, and Aggressive_PG. The right-side legend column stacks the MRCE red/white legend above the shared PG blue/white legend. Red markers show the selected validation-MSE model.")
  }
  if (grepl("_seed390640_fit_elapsed_time_mrce_legend\\.png$", fname)) {
    return("Paper-facing standalone MRCE elapsed-time legend PNG using the red/white color scale.")
  }
  if (grepl("_seed390640_fit_elapsed_time_mrce_plot\\.png$", fname)) {
    return("Paper-facing standalone MRCE elapsed-time heatmap PNG using the red/white color scale and no red marker.")
  }
  if (grepl("_seed390640_fit_elapsed_time_pg_legend\\.png$", fname)) {
    return("Paper-facing standalone PG elapsed-time legend PNG using the shared blue/white color scale.")
  }
  if (grepl("_seed390640_fit_elapsed_time_pg_row\\.png$", fname)) {
    return("Paper-facing combined PG elapsed-time PNG for seed 390640. Left-to-right plots are Legacy_PG and Aggressive_PG. No red markers are shown.")
  }
  if (grepl("_seed390640_validation_mse_heatmap_", fname)) {
    return("Single-method seed-390640 validation-MSE heatmap with a red marker at the selected validation-MSE model.")
  }
  if (grepl("_seed390640_fit_elapsed_time_sec_heatmap_", fname)) {
    return("Single-method seed-390640 fit-elapsed-time heatmap without a red marker.")
  }
  if (grepl("_heatmap_validation_mse_", fname)) {
    return("Aggregate 100-seed mean validation-MSE heatmap for one method. These are auxiliary plots and are not used in the concise paper-facing HTML.")
  }
  if (grepl("_heatmap_test_mse_", fname)) {
    return("Aggregate 100-seed mean test-MSE heatmap for one method. These are auxiliary plots and are not used in the concise paper-facing HTML.")
  }
  if (grepl("_heatmap_fit_elapsed_time_sec_", fname)) {
    return("Aggregate 100-seed mean fit-elapsed-time heatmap for one method. These are auxiliary plots and are not used in the concise paper-facing HTML.")
  }
  if (grepl("_selection_index_heatmap_", fname)) {
    return("Selection-index-count heatmap over 100 seeds for one method, showing how often each discrete tuning-index pair was selected.")
  }
  if (grepl("_test_cmse_histogram_", fname)) {
    return("Histogram of test CMSE across the 100 seeds.")
  }
  "PNG produced by the final Ultimate Percival 3-method pipeline."
}

write_paper_settings_md <- function(paths, aggregate_df, example_seed = 390640L) {
  png_files <- c(
    basename(file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_seed%d_validation_mse_row.png", as.integer(example_seed)))),
    basename(file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_mrce_legend.png", as.integer(example_seed)))),
    basename(file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_mrce_plot.png", as.integer(example_seed)))),
    basename(file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_pg_legend.png", as.integer(example_seed)))),
    basename(file.path(OUTPUT_DIR, sprintf("ultimate_percival_3method_seed%d_fit_elapsed_time_pg_row.png", as.integer(example_seed))))
  )
  png_lines <- unlist(lapply(png_files, function(fname) {
    c(
      paste0("- `", fname, "`"),
      paste0("  ", describe_png_file(fname))
    )
  }), use.names = FALSE)

  aggregate_lines <- apply(aggregate_df, 1L, function(row) {
    paste0(
      "- `", row[["method"]], "`: validation MSE ",
      fmt_num(row[["mean_validation_mse_star"]], 6L), " (",
      fmt_num(row[["sd_validation_mse_star"]], 6L), "), test MSE ",
      fmt_num(row[["mean_test_mse"]], 6L), " (",
      fmt_num(row[["sd_test_mse"]], 6L), "), test CMSE ",
      fmt_num(row[["mean_test_cmse"]], 6L), " (",
      fmt_num(row[["sd_test_cmse"]], 6L), "), elapsed time ",
      fmt_num(row[["mean_grid_fit_elapsed_time_sec"]], 3L), " sec."
    )
  })

  lines <- c(
    "# Ultimate Percival 3-Method Real-Data Study",
    "",
    "This note is the canonical computation summary for the final 3-method real-data analysis package. It is intended as context for GPT-5.4 when drafting the real-data analysis section in the paper.",
    "",
    "## Study Design",
    "",
    "- Dataset: `Data_Cortex_Nuclear.xls` copied into `ultimate_percival/data/`.",
    "- Responses: the 77 protein measurements.",
    "- Predictors: `Genotype`, `Treatment`, and `Behavior`, expanded by `model.matrix(~ Genotype + Treatment + Behavior - 1)`.",
    "- Methods kept in the final package: `MRCE`, `Legacy_PG`, `Aggressive_PG`.",
    "- Seeds: 100 deterministic derived seeds from master seed `20260328`.",
    "- Split rule: per mouse, exactly `5/5/5` rows for train/validation/test.",
    "- Tuning rule: validation MSE only.",
    "- Test metrics reported: test MSE and test CMSE.",
    "",
    "## Preprocessing",
    "",
    "- Training predictors are centered and scaled using training-only statistics.",
    "- Let `xbar_train` be the training predictor mean and `D_x = diag(sd_train)` the training predictor scaling matrix.",
    "- Working-scale training predictors are",
    "  `X_train_work = (X_train_raw - 1 xbar_train) D_x^{-1}`.",
    "- Training responses are centered only:",
    "  `Y_train_work = Y_train_raw - 1 ybar_train`.",
    "- Validation and test evaluation use raw `X` and raw `Y`.",
    "",
    "## Tuning Grid",
    "",
    "- Grid size: `7 x 7`.",
    "- Ratio: `lambda_min = lambda_max * 1e-5` on both axes.",
    "- For every seed and method, 49 models are fit and scored on the validation split.",
    "",
    "## Axis Mapping Verified From Code",
    "",
    "- In `fit_mrce_single_original()`, the MRCE package call uses `lam1 = lambda_omega` and `lam2 = lambda_primary`, so for MRCE the primary penalty is the `beta` penalty.",
    "- In `fit_scr_single_sparse()`, the SCR solver is called with `lambda_primary` and `lambda_omega`, and the SCR natural-parameter block is `gamma`, so for the SCR methods the primary penalty is the `gamma` penalty.",
    "- In the plotting helper, the heatmap always maps x to `lambda_omega`, and y to `lambda_primary`.",
    "- Therefore, the correct plot labels are:",
    "  - MRCE: x-axis `lambda_Omega`, y-axis `lambda_beta`",
    "  - Legacy_PG and Aggressive_PG: x-axis `lambda_Omega`, y-axis `lambda_gamma`",
    "",
    "## Metric Definitions",
    "",
    "### Validation/Test MSE",
    "",
    "- Raw-scale prediction mean:",
    "  `Y_hat = 1 alpha_raw + X_raw beta_raw`.",
    "- MSE on a split with `n` rows and `q` responses:",
    "  `MSE = ||Y_raw - Y_hat||_F^2 / (n q)`.",
    "",
    "### Conditional Mean and CMSE",
    "",
    "- Define the raw natural-form intercept",
    "  `eta0_hat = (ybar_train - xbar_train beta_raw) Omega_hat = alpha_raw Omega_hat`.",
    "- For SCR methods, `gamma_raw = D_x^{-1} gamma_hat`.",
    "- For MRCE, `beta_raw` is estimated directly and `gamma_raw = beta_raw Omega_hat`.",
    "- The conditional mean for response `j` is",
    "  `mu_cond[i, j] = (eta0_hat[j] + x_i^T gamma_raw[, j] - sum_{l != j} Omega_hat[j, l] Y_raw[i, l]) / Omega_hat[j, j]`.",
    "- CMSE is",
    "  `CMSE = (1 / (n q)) sum_i sum_j (Y_raw[i, j] - mu_cond[i, j])^2`.",
    "",
    "## Solver Settings",
    "",
    "- MRCE uses the original package settings used in the final runner:",
    "  - `cov.tol = 1e-4`",
    "  - `cov.maxit = 1000`",
    "  - `maxit.out = 1000`",
    "  - `maxit.in = 1000`",
    "  - `tol.out = 1e-8`",
    "  - `tol.in = 1e-8`",
    "  - `eps = 1e-5`",
    "  - `standardize = FALSE`",
    "  - `silent = TRUE`",
    "- `Legacy_PG` uses `outer_maxit = 5000`, `min_iter = 10`, `solver_tol = 1e-4`, and the legacy/full Omega inner-iteration budget.",
    "- `Aggressive_PG` uses the same outer settings, but `omega_maxit = 1` for the Omega proximal inner step.",
    "- Both PG methods use sparse Omega output in the final package.",
    "",
    "## Paper-Facing Figures",
    "",
    paste0("- The concise HTML/PDF use only seed `", example_seed, "` paper-facing figures."),
    "- Validation-MSE PNG: one row with MRCE, Legacy_PG, and Aggressive_PG, plus a stacked right-side legend column. MRCE uses red/white; PG uses blue/white; validation panels keep the red selected-model marker.",
    "- Elapsed-time PNGs: four files total, namely MRCE legend, MRCE plot, PG legend, and the two-panel PG row. No elapsed-time panel uses a red selected-model marker.",
    "",
    "## Final 100-Seed Summary",
    "",
    aggregate_lines,
    "",
    "## PNG Files",
    "",
    png_lines,
    "",
    "## Main Output Files",
    "",
    paste0("- HTML report: `", basename(paths$report_html), "`"),
    paste0("- PDF report: `", basename(paths$report_pdf), "`"),
    paste0("- Aggregate CSV: `", basename(paths$aggregate_csv), "`"),
    paste0("- Summary CSV: `", basename(paths$summary_csv), "`"),
    paste0("- Full tuning-grid CSV: `", basename(paths$tune_grid_csv), "`"),
    paste0("- Histogram PNG: `", basename(paths$histogram_png), "`"),
    paste0("- Histogram HTML: `", basename(paths$histogram_html), "`"),
    "",
    "## Notes For GPT-5.4",
    "",
    "- Do not say tuning was performed by CMSE; it was validation-MSE only.",
    "- Do not say the report heatmaps are 100-seed averages; the concise report figures use only seed 390640.",
    "- When discussing axes, state that x is `lambda_Omega`; y is `lambda_beta` for MRCE and `lambda_gamma` for the SCR methods."
  )
  writeLines(lines, paths$settings_md)
}

write_chatgpt_prompt_txt <- function(paths) {
  lines <- c(
    "Use the markdown file `ultimate_percival_3method_paper_settings_seed20260328.md` and the concise report `ultimate_percival_3method_report_seed20260328.html` to draft the real-data analysis section in LaTeX.",
    "Please preserve the exact computation setting: 100 deterministic 5/5/5 splits, validation-MSE-only tuning, test MSE and test CMSE reporting, and seed-390640 paper figures.",
    "Use the PNG file names exactly as listed in the markdown file, and verify the formulas for MSE and CMSE from that markdown before writing."
  )
  writeLines(lines, paths$prompt_txt)
}

main <- function() {
  master_seed <- get_env_integer("RUN_SEED", MASTER_SEED_DEFAULT)
  n_seeds <- get_env_integer("N_SEEDS", 100L)
  grid_size <- get_env_integer("GRID_SIZE", GRID_SIZE_DEFAULT)
  ratio_lambda <- get_env_numeric("RATIO_LAMBDA", RATIO_LAMBDA_DEFAULT)
  seed_workers <- get_env_integer("SEED_WORKERS", 5L)
  mrce_grid_n_cores <- get_env_integer("MRCE_GRID_N_CORES", 2L)
  render_only <- identical(Sys.getenv("RENDER_ONLY", unset = "0"), "1")

  if (n_seeds < 1L) stop("N_SEEDS must be at least 1.")
  if (grid_size != 7L) stop("GRID_SIZE must be 7 for this study.")
  if (!is.finite(ratio_lambda) || ratio_lambda <= 0 || ratio_lambda >= 1) {
    stop("RATIO_LAMBDA must be in (0,1).")
  }

  run_seeds <- read_seed_list(master_seed, n_seeds = n_seeds)
  if (length(run_seeds) != n_seeds) stop("Seed list length does not match N_SEEDS.")
  paths <- build_paths(master_seed)

  if (render_only) {
    summary_df <- read.csv(paths$summary_csv, stringsAsFactors = FALSE)
    status_df <- read.csv(paths$status_csv, stringsAsFactors = FALSE)
    tune_grid_df <- read.csv(paths$tune_grid_csv, stringsAsFactors = FALSE)
    tuning_compare_tune_grid_df <- read.csv(paths$tuning_compare_tune_grid_csv, stringsAsFactors = FALSE)
    tuning_compare_summary_df <- read.csv(paths$tuning_compare_summary_csv, stringsAsFactors = FALSE)
    tuning_compare_aggregate_df <- read.csv(paths$tuning_compare_aggregate_csv, stringsAsFactors = FALSE)
    split_manifest_df <- read.csv(paths$split_manifest_csv, stringsAsFactors = FALSE)
    preprocessing_df <- read.csv(paths$preprocessing_csv, stringsAsFactors = FALSE)
    config_df <- read.csv(paths$config_csv, stringsAsFactors = FALSE)
  } else {
    message(sprintf(
      "Ultimate Percival 3-method run: master seed %d, seeds = %s",
      master_seed,
      paste(run_seeds, collapse = ", ")
    ))

    seed_results <- run_seed_workers(
      repo_root = REPO_ROOT,
      run_seeds = run_seeds,
      grid_size = grid_size,
      ratio_lambda = ratio_lambda,
      seed_workers = seed_workers,
      mrce_grid_n_cores = mrce_grid_n_cores
    )

    summary_df <- bind_rows_safe_local(lapply(seed_results, `[[`, "summary"))
    summary_df$method <- factor(summary_df$method, levels = METHOD_ORDER)
    summary_df <- summary_df[order(summary_df$seed, summary_df$method), , drop = FALSE]
    summary_df$method <- as.character(summary_df$method)

    status_df <- bind_rows_safe_local(lapply(seed_results, `[[`, "status"))
    status_df$method <- factor(status_df$method, levels = c(METHOD_ORDER, "(seed setup)"))
    status_df <- status_df[order(status_df$seed, status_df$method), , drop = FALSE]
    status_df$method <- as.character(status_df$method)

    tune_grid_df <- bind_rows_safe_local(lapply(seed_results, `[[`, "tune_grid"))
    tune_grid_df$method <- factor(tune_grid_df$method, levels = METHOD_ORDER)
    tune_grid_df <- tune_grid_df[order(tune_grid_df$seed, tune_grid_df$method, tune_grid_df$step), , drop = FALSE]
    tune_grid_df$method <- as.character(tune_grid_df$method)

    tuning_compare_tune_grid_df <- bind_rows_safe_local(lapply(seed_results, `[[`, "tuning_compare_grid"))
    tuning_compare_tune_grid_df$method <- factor(tuning_compare_tune_grid_df$method, levels = METHOD_ORDER)
    tuning_compare_tune_grid_df <- tuning_compare_tune_grid_df[order(
      tuning_compare_tune_grid_df$seed,
      tuning_compare_tune_grid_df$method,
      tuning_compare_tune_grid_df$step
    ), , drop = FALSE]
    tuning_compare_tune_grid_df$method <- as.character(tuning_compare_tune_grid_df$method)

    split_manifest_df <- bind_rows_safe_local(lapply(seed_results, `[[`, "split_manifest"))
    preprocessing_df <- bind_rows_safe_local(lapply(seed_results, `[[`, "preprocessing"))
    config_df <- data.frame(
      setting = c(
        "master_seed",
        "seed_count",
        "seeds",
        "grid_size",
        "ratio_lambda",
        "dataset_path",
        "methods",
        "train_split",
        "validation_split",
        "test_split",
        "training_X_preprocess",
        "training_Y_preprocess",
        "validation_test_scale",
        "mrce_package_settings",
        "scr_omega_output_mode",
        "seed_workers",
        "mrce_grid_n_cores",
        "heatmap_metrics",
        "tuning_compare_rules"
      ),
      value = c(
        as.character(master_seed),
        as.character(length(run_seeds)),
        paste(run_seeds, collapse = ","),
        as.character(grid_size),
        format(ratio_lambda, scientific = TRUE),
        file.path(DATA_DIR, "Data_Cortex_Nuclear.xls"),
        paste(METHOD_ORDER, collapse = ","),
        "5 per mouse",
        "5 per mouse",
        "5 per mouse",
        "center_and_scale from train only",
        "raw Y centered on train only for fitting",
        "raw X and raw Y for both MSE and CMSE",
        "cov.tol=1e-4,cov.maxit=1000,maxit.out=1000,maxit.in=1000,tol.out=1e-8,tol.in=1e-8,eps=1e-5,standardize=FALSE,silent=TRUE",
        "MRCE=native; PG=sparse",
        as.character(seed_workers),
        as.character(mrce_grid_n_cores),
        "validation_mse,test_mse,fit_elapsed_time_sec",
        paste(TUNING_RULE_ORDER, collapse = ",")
      ),
      stringsAsFactors = FALSE
    )

    tuning_compare_summary_df <- build_tuning_compare_selected_summary(tuning_compare_tune_grid_df)
    tuning_compare_aggregate_df <- aggregate_tuning_compare_summary(tuning_compare_summary_df)
  }

  aggregate_df <- aggregate_summary(summary_df)
  heatmap_values_df <- build_heatmap_values(tune_grid_df)
  heatmap_manifest_df <- render_aggregate_heatmaps(heatmap_values_df)
  seed_example_manifest_df <- render_seed_example_heatmaps(tune_grid_df, example_seed = 390640L)
  seed_example_row_manifest_df <- render_seed_example_row_plots(tune_grid_df, example_seed = 390640L)

  write.csv(summary_df, paths$summary_csv, row.names = FALSE)
  write.csv(aggregate_df, paths$aggregate_csv, row.names = FALSE)
  write.csv(status_df, paths$status_csv, row.names = FALSE)
  write.csv(tune_grid_df, paths$tune_grid_csv, row.names = FALSE)
  write.csv(tuning_compare_summary_df, paths$tuning_compare_summary_csv, row.names = FALSE)
  write.csv(tuning_compare_aggregate_df, paths$tuning_compare_aggregate_csv, row.names = FALSE)
  write.csv(tuning_compare_tune_grid_df, paths$tuning_compare_tune_grid_csv, row.names = FALSE)
  write.csv(split_manifest_df, paths$split_manifest_csv, row.names = FALSE)
  write.csv(preprocessing_df, paths$preprocessing_csv, row.names = FALSE)
  write.csv(config_df, paths$config_csv, row.names = FALSE)
  write.csv(heatmap_values_df, paths$heatmap_values_csv, row.names = FALSE)
  write.csv(heatmap_manifest_df, paths$heatmap_manifest_csv, row.names = FALSE)

  build_histogram_html(summary_df, paths$histogram_png, paths$histogram_html)
  write_report_html(
    config_df = config_df,
    aggregate_df = aggregate_df,
    summary_df = summary_df,
    out_html = paths$report_html,
    row_manifest_df = seed_example_row_manifest_df,
    example_seed = 390640L
  )
  convert_html_to_pdf(paths$report_html, paths$report_pdf)
  write_tuning_compare_report_html(
    config_df = config_df,
    aggregate_df = tuning_compare_aggregate_df,
    out_html = paths$tuning_compare_report_html
  )
  convert_html_to_pdf(paths$tuning_compare_report_html, paths$tuning_compare_report_pdf)
  write_readme()
  write_paper_settings_md(paths, aggregate_df, example_seed = 390640L)
  write_chatgpt_prompt_txt(paths)

  split_ok <- compare_reference_split_manifest(
    split_manifest_df,
    file.path(DATA_DIR, sprintf("reference_split_manifest_seed%d.csv", master_seed))
  )
  checks <- data.frame(
    check = c(
      "summary_rows",
      "tune_grid_rows",
      "aggregate_rows",
      "no_failed_status_rows",
      "dx_train_scale_match",
      "mrce_native_omega",
      "pg_sparse_omega",
      "cmse_formula_check",
      "split_manifest_matches_reference",
      "aggregate_heatmap_png_count",
      "report_pdf_exists"
    ),
    passed = c(
      nrow(summary_df) == length(run_seeds) * length(METHOD_ORDER),
      nrow(tune_grid_df) == length(run_seeds) * length(METHOD_ORDER) * (grid_size * grid_size),
      nrow(aggregate_df) == length(METHOD_ORDER),
      !nrow(status_df[status_df$status != "completed", , drop = FALSE]),
      all(preprocessing_df$dx_train_scale_match %in% TRUE, na.rm = TRUE),
      all(summary_df$omega_output_mode[summary_df$method == "MRCE"] == "native"),
      all(summary_df$omega_output_mode[summary_df$method != "MRCE"] == "sparse"),
      all(summary_df$cmse_formula_check_passed %in% TRUE, na.rm = TRUE),
      split_ok,
      nrow(heatmap_manifest_df) == 9L,
      file.exists(paths$report_pdf)
    ),
    detail = c(
      sprintf("observed=%d expected=%d", nrow(summary_df), length(run_seeds) * length(METHOD_ORDER)),
      sprintf("observed=%d expected=%d", nrow(tune_grid_df), length(run_seeds) * length(METHOD_ORDER) * (grid_size * grid_size)),
      sprintf("observed=%d expected=%d", nrow(aggregate_df), length(METHOD_ORDER)),
      sprintf("failed_rows=%d", nrow(status_df[status_df$status != "completed", , drop = FALSE])),
      sprintf("all_true=%s", all(preprocessing_df$dx_train_scale_match %in% TRUE, na.rm = TRUE)),
      sprintf("all_native=%s", all(summary_df$omega_output_mode[summary_df$method == "MRCE"] == "native")),
      sprintf("all_sparse=%s", all(summary_df$omega_output_mode[summary_df$method != "MRCE"] == "sparse")),
      sprintf("all_passed=%s", all(summary_df$cmse_formula_check_passed %in% TRUE, na.rm = TRUE)),
      sprintf("matches_reference=%s", split_ok),
      sprintf("observed=%d expected=9", nrow(heatmap_manifest_df)),
      sprintf("exists=%s", file.exists(paths$report_pdf))
    ),
    stringsAsFactors = FALSE
  )
  write.csv(checks, paths$acceptance_csv, row.names = FALSE)
  if (!all(checks$passed)) {
    stop("Acceptance checks failed. See: ", paths$acceptance_csv)
  }

  tuning_compare_mask <- is.finite(tuning_compare_tune_grid_df$validation_nll) &
    is.finite(tuning_compare_tune_grid_df$validation_nll_no_logdet) &
    is.finite(tuning_compare_tune_grid_df$omega_logdet)
  tuning_compare_relation_diff <- if (any(tuning_compare_mask)) {
    max(abs(
      tuning_compare_tune_grid_df$validation_nll_no_logdet[tuning_compare_mask] -
        tuning_compare_tune_grid_df$validation_nll[tuning_compare_mask] -
        tuning_compare_tune_grid_df$omega_logdet[tuning_compare_mask]
    ))
  } else {
    Inf
  }
  tuning_compare_checks <- data.frame(
    check = c(
      "summary_rows",
      "aggregate_rows",
      "tune_grid_rows",
      "nll_no_logdet_identity",
      "report_html_exists",
      "report_pdf_exists"
    ),
    passed = c(
      nrow(tuning_compare_summary_df) == length(run_seeds) * length(METHOD_ORDER) * length(TUNING_RULE_ORDER),
      nrow(tuning_compare_aggregate_df) == length(METHOD_ORDER) * length(TUNING_RULE_ORDER),
      nrow(tuning_compare_tune_grid_df) == length(run_seeds) * length(METHOD_ORDER) * (grid_size * grid_size),
      is.finite(tuning_compare_relation_diff) && tuning_compare_relation_diff <= 1e-8,
      file.exists(paths$tuning_compare_report_html),
      file.exists(paths$tuning_compare_report_pdf)
    ),
    detail = c(
      sprintf("observed=%d expected=%d", nrow(tuning_compare_summary_df), length(run_seeds) * length(METHOD_ORDER) * length(TUNING_RULE_ORDER)),
      sprintf("observed=%d expected=%d", nrow(tuning_compare_aggregate_df), length(METHOD_ORDER) * length(TUNING_RULE_ORDER)),
      sprintf("observed=%d expected=%d", nrow(tuning_compare_tune_grid_df), length(run_seeds) * length(METHOD_ORDER) * (grid_size * grid_size)),
      sprintf("max_abs_diff=%.3e", tuning_compare_relation_diff),
      sprintf("exists=%s", file.exists(paths$tuning_compare_report_html)),
      sprintf("exists=%s", file.exists(paths$tuning_compare_report_pdf))
    ),
    stringsAsFactors = FALSE
  )
  write.csv(tuning_compare_checks, paths$tuning_compare_acceptance_csv, row.names = FALSE)
  if (!all(tuning_compare_checks$passed)) {
    stop("Tuning-compare acceptance checks failed. See: ", paths$tuning_compare_acceptance_csv)
  }

  cat("Ultimate Percival 3-method final run complete.\n")
  cat(paths$summary_csv, "\n")
  cat(paths$aggregate_csv, "\n")
  cat(paths$tune_grid_csv, "\n")
  cat(paths$report_html, "\n")
  cat(paths$report_pdf, "\n")
  cat(paths$histogram_html, "\n")
  cat(paths$tuning_compare_summary_csv, "\n")
  cat(paths$tuning_compare_aggregate_csv, "\n")
  cat(paths$tuning_compare_tune_grid_csv, "\n")
  cat(paths$tuning_compare_report_html, "\n")
  cat(paths$tuning_compare_report_pdf, "\n")
}

main()
