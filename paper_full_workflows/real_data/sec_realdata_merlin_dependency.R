#!/usr/bin/env Rscript

# Merlin benchmark:
# Fair MRCE vs SCR-MRCE variants
#
# Required outputs are written to:
#   March12_simulation/merlin/outputs/

suppressPackageStartupMessages({
  library(MASS)
  library(ggplot2)
})

script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
if (length(file_arg)) {
  SCRIPT_PATH <- normalizePath(sub("^--file=", "", file_arg[1]))
} else {
  SCRIPT_PATH <- normalizePath("sec_realdata_merlin_dependency.R", mustWork = FALSE)
}
SCRIPT_DIR <- dirname(SCRIPT_PATH)
OUTPUT_DIR <- Sys.getenv("MERLIN_OUTPUT_DIR", unset = file.path(SCRIPT_DIR, "outputs"))
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

## =========================================================
##  Shared utilities
## =========================================================

symmetrize <- function(A) 0.5 * (A + t(A))

clip_eig <- function(A, eps = 0) {
  ea <- eigen(symmetrize(A), symmetric = TRUE)
  V  <- ea$vectors
  d  <- pmax(ea$values, eps)
  V %*% diag(d, length(d)) %*% t(V)
}

proj_psd <- function(A) clip_eig(A, eps = 0)

is_pd_by_chol_rank <- function(A, eps = 1e-8) {
  A_sym <- symmetrize(A)
  n <- nrow(A_sym)
  R <- tryCatch(
    suppressWarnings(chol(A_sym + diag(eps, n), pivot = TRUE)),
    error = function(e) NULL
  )
  if (is.null(R)) return(FALSE)
  attr(R, "rank") == n
}

soft_thresh <- function(A, tau) sign(A) * pmax(abs(A) - tau, 0)

soft_thresh_offdiag <- function(A, tau) {
  B <- symmetrize(A)
  idx <- matrix(TRUE, nrow(A), ncol(A)); diag(idx) <- FALSE
  B[idx] <- soft_thresh(B[idx], tau)
  B
}

safe_inv_psd <- function(A, eps = NULL, jitter_init = NULL, jitter_max = NULL) {
  if (is.null(eps)) eps <- GLOBAL_NUMERICS$safe_inv_eps
  if (is.null(jitter_init)) jitter_init <- GLOBAL_NUMERICS$safe_inv_jitter_init
  if (is.null(jitter_max)) jitter_max <- GLOBAL_NUMERICS$safe_inv_jitter_max
  A_sym <- symmetrize(A)
  n <- nrow(A_sym)
  jitter <- jitter_init
  while (jitter <= jitter_max) {
    chol_try <- tryCatch(
      suppressWarnings(chol(A_sym + diag(jitter, n))),
      error = function(e) NULL
    )
    if (!is.null(chol_try)) {
      invA <- chol2inv(chol_try)
      return(symmetrize(invA))
    }
    jitter <- if (jitter == 0) eps else jitter * 10
  }
  ea <- eigen(A_sym, symmetric = TRUE)
  V  <- ea$vectors
  d  <- pmax(ea$values, eps)
  symmetrize(V %*% (t(V) / d))
}

safe_logdet_spd <- function(A, jitter_init = NULL, jitter_max = NULL, eps = NULL) {
  if (is.null(jitter_init)) jitter_init <- GLOBAL_NUMERICS$safe_logdet_jitter_init
  if (is.null(jitter_max)) jitter_max <- GLOBAL_NUMERICS$safe_logdet_jitter_max
  if (is.null(eps)) eps <- GLOBAL_NUMERICS$safe_logdet_eps
  A_sym <- symmetrize(A)
  n <- nrow(A_sym)
  jitter <- jitter_init
  while (jitter <= jitter_max) {
    R <- tryCatch(
      suppressWarnings(chol(A_sym + diag(jitter, n))),
      error = function(e) NULL
    )
    if (!is.null(R)) {
      return(2 * sum(log(diag(R))))
    }
    jitter <- if (jitter == 0) eps else jitter * 10
  }
  ea <- eigen(A_sym, symmetric = TRUE, only.values = TRUE)$values
  sum(log(pmax(ea, eps)))
}

eig_max_symmetric <- function(A) {
  eigvals <- suppressWarnings(eigen(symmetrize(A), symmetric = TRUE, only.values = TRUE)$values)
  max(eigvals)
}

matrix_condition_stats <- function(A, eps = NULL) {
  if (is.null(eps)) eps <- GLOBAL_NUMERICS$matrix_condition_eps
  eigvals <- suppressWarnings(eigen(symmetrize(A), symmetric = TRUE, only.values = TRUE)$values)
  if (length(eigvals) == 0 || any(!is.finite(eigvals))) {
    return(list(min_eig = NA_real_, max_eig = NA_real_, kappa = NA_real_))
  }
  min_eig <- min(eigvals)
  max_eig <- max(eigvals)
  eig_clipped <- pmax(eigvals, eps)
  kappa <- max(eig_clipped) / min(eig_clipped)
  list(min_eig = min_eig, max_eig = max_eig, kappa = kappa)
}

matrix_sparsity_stats <- function(gamma, Omega, thresh = 1e-10) {
  nnz_gamma_total <- sum(abs(gamma) > thresh)
  nnz_gamma_pen <- if (nrow(gamma) >= 2) {
    sum(abs(gamma[-1, , drop = FALSE]) > thresh)
  } else {
    nnz_gamma_total
  }
  gamma_total_pen <- if (nrow(gamma) >= 2) (nrow(gamma) - 1) * ncol(gamma) else nrow(gamma) * ncol(gamma)
  off_upper <- upper.tri(Omega, diag = FALSE)
  nnz_omega_offdiag_upper <- sum(abs(Omega[off_upper]) > thresh)
  omega_offdiag_total_upper <- sum(off_upper)
  list(
    nnz_gamma_total = nnz_gamma_total,
    nnz_gamma_pen = nnz_gamma_pen,
    gamma_pen_sparsity = if (gamma_total_pen > 0) nnz_gamma_pen / gamma_total_pen else NA_real_,
    nnz_omega_offdiag_upper = nnz_omega_offdiag_upper,
    omega_offdiag_sparsity = if (omega_offdiag_total_upper > 0) nnz_omega_offdiag_upper / omega_offdiag_total_upper else NA_real_
  )
}

bind_rows_safe <- function(df_list) {
  df_list <- Filter(function(x) !is.null(x) && nrow(x) > 0, df_list)
  if (length(df_list) == 0) return(data.frame())
  row.names(df_list) <- NULL
  do.call(rbind, df_list)
}

## =========================================================
##  Shared simulation setup
## =========================================================

get_env_numeric <- function(name, default, integer = FALSE) {
  raw <- Sys.getenv(name, unset = NA_character_)
  if (is.na(raw) || !nzchar(raw)) return(default)
  parsed <- suppressWarnings(if (integer) as.integer(raw) else as.numeric(raw))
  if (!is.finite(parsed) || is.na(parsed)) return(default)
  parsed
}

flatten_named_list <- function(x, prefix = character()) {
  rows <- list()
  row_idx <- 0L

  recurse <- function(obj, path) {
    if (is.list(obj) && length(obj) > 0) {
      nms <- names(obj)
      if (is.null(nms)) nms <- rep("", length(obj))
      for (i in seq_along(obj)) {
        nm <- nms[[i]]
        if (!nzchar(nm)) nm <- sprintf("[%d]", i)
        recurse(obj[[i]], c(path, nm))
      }
      return(invisible(NULL))
    }
    row_idx <<- row_idx + 1L
    key <- paste(path, collapse = ".")
    value <- if (is.null(obj) || length(obj) == 0) {
      "NULL"
    } else if (length(obj) > 1) {
      paste(as.character(obj), collapse = ",")
    } else {
      as.character(obj)
    }
    rows[[row_idx]] <<- data.frame(
      parameter = key,
      value = value,
      stringsAsFactors = FALSE
    )
    invisible(NULL)
  }

  recurse(x, prefix)
  bind_rows_safe(rows)
}

print_sim_config <- function(cfg) {
  cat("=== Active SIM_CONFIG ===\n")
  print(cfg)
  cat("=========================\n")
  flush.console()
}

build_parameter_catalog <- function(cfg) {
  flat <- flatten_named_list(cfg)
  flat$timestamp_utc <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  flat
}

get_default_sim_config <- function() {
  solver_tol <- get_env_numeric("SOLVER_TOL", 1e-7)
  solver_maxit <- get_env_numeric("SOLVER_MAXIT", 5000L, integer = TRUE)
  pg_min_iter <- get_env_numeric("PG_MIN_ITER", 100L, integer = TRUE)
  if (!is.finite(pg_min_iter) || is.na(pg_min_iter)) pg_min_iter <- 100L
  pg_min_iter <- as.integer(pg_min_iter)
  if (pg_min_iter < 0L) pg_min_iter <- 0L
  if (pg_min_iter > solver_maxit) {
    warning(sprintf("PG_MIN_ITER (%d) exceeds SOLVER_MAXIT (%d); clipping to SOLVER_MAXIT.", pg_min_iter, solver_maxit))
    pg_min_iter <- as.integer(solver_maxit)
  }
  prox_max_admm <- get_env_numeric("PROX_MAX_ADMM", 1000L, integer = TRUE)
  prox_tol <- get_env_numeric("PROX_TOL", 1e-8)
  prox_eta <- get_env_numeric("PROX_ETA", 1e-8)
  pn_prox_eta <- get_env_numeric("PN_PROX_ETA", prox_eta)
  pn_tol_admm_base <- get_env_numeric("PN_TOL_ADMM_BASE", 1e-8)
  pn_tol_admm_floor <- get_env_numeric("PN_TOL_ADMM_FLOOR", 1e-10)
  omega_tol_floor <- get_env_numeric("OMEGA_TOL_FLOOR", 1e-10)
  pn_outer_progress_every <- get_env_numeric("PN_OUTER_PROGRESS_EVERY", 50L, integer = TRUE)
  pn_ls_max_halving <- get_env_numeric("PN_LS_MAX_HALVING", 3L, integer = TRUE)
  pn_ls_min_alpha <- get_env_numeric("PN_LS_MIN_ALPHA", 1e-8)
  oracle_fixed_iters <- get_env_numeric("ORACLE_FIXED_ITERS", 100L, integer = TRUE)
  oracle_run_flag <- get_env_numeric("ORACLE_RUN_FOR_EXPORTS", 1L, integer = TRUE)
  oracle_reuse_flag <- get_env_numeric("ORACLE_REUSE_EXISTING", 0L, integer = TRUE)
  oracle_reuse_file <- Sys.getenv("ORACLE_REUSE_FILE", unset = "")
  pg_omega_mode <- Sys.getenv("PG_OMEGA_STOP_MODE", unset = "current")
  pn_omega_mode <- Sys.getenv("PN_OMEGA_STOP_MODE", unset = "duality_gap")
  pn_sub_mode <- Sys.getenv("PN_SUB_ADMM_STOP_MODE", unset = "residual_plus_proxy")
  pg_target_mode <- Sys.getenv("PG_TARGET_MODE", unset = "pn_final_loss")
  pg_target_maxit <- get_env_numeric("PG_TARGET_MAXIT", 10000L, integer = TRUE)
  pg_target_eps <- get_env_numeric("PG_TARGET_EPS", 1e-12)
  pg_target_use_stop <- get_env_numeric("PG_TARGET_USE_PG_STOP_MODES", 0L, integer = TRUE)

  list(
    simulation = list(
      seed = 20251025L,
      n = 1000L,
      p = 50L,
      q = 50L,
      gamma_sparsity = 0.05,
      gamma_mag = c(1, 2),
      gamma_signed = TRUE,
      intercept_mode = "all_nonzero",
      intercept_mag = c(1, 2),
      intercept_signed = TRUE,
      intercept_zero = FALSE,
      center_X = TRUE,
      omega_kappa = 60,
      omega_sparsity = 0.05,
      omega_base_val = 0.5
    ),
    lambda_path = list(
      path_len = 60L,
      ratio_lambda = 1e-4
    ),
    outer_pg = list(
      max_iter = solver_maxit,
      min_iter = pg_min_iter,
      tol_PG_sub = solver_tol,
      tol_obj = solver_tol,
      tol_gm = solver_tol,
      use_relative_obj = TRUE,
      L0 = 1,
      stop_modes = c("relative_change", "oracle_change", "l2_step_norm"),
      stop_logic = "any",
      l2_norm_tol = solver_tol
    ),
    pg_target = list(
      mode = pg_target_mode,
      max_iter = as.integer(max(1L, pg_target_maxit)),
      target_eps = max(pg_target_eps, 0),
      use_pg_stop_modes = as.logical(pg_target_use_stop > 0)
    ),
    outer_pn = list(
      max_iter = solver_maxit,
      min_iter = 0L,
      tol_PN_sub = solver_tol,
      stop_modes = c("local_norm", "relative_change", "oracle_change"),
      stop_logic = "any",
      line_search = list(
        max_halving = max(pn_ls_max_halving, 0L),
        min_alpha = max(pn_ls_min_alpha, 1e-16),
        descent_eps = 2e-12
      ),
      progress_every = max(1L, pn_outer_progress_every)
    ),
    pn_subproblem_admm = list(
      max_iter = prox_max_admm,
      tol_PN_ADMM_base = pn_tol_admm_base,
      tol_PN_ADMM_floor = pn_tol_admm_floor,
      refine_trigger_halvings = 3L,
      refine_factor = 10,
      max_refinement_rounds = 3L,
      stop_mode = pn_sub_mode,
      adaptive_rho = list(
        enabled = TRUE,
        rho = 1,
        rho_mu = 10,
        rho_tau_inc = 2,
        rho_tau_dec = 2,
        rho_min = 1e-8,
        rho_max = 1e8
      )
    ),
    omega_prox_admm_pg = list(
      max_iter = prox_max_admm,
      tol_Omega_ADMM = prox_tol,
      tol_Omega_ADMM_floor = omega_tol_floor,
      mu = 1,
      stop_mode = pg_omega_mode,
      eig_floor = prox_eta,
      skip_fastpath_certificate = TRUE
    ),
    omega_prox_admm_pn = list(
      max_iter = prox_max_admm,
      tol_Omega_ADMM = prox_tol,
      tol_Omega_ADMM_floor = omega_tol_floor,
      mu = 1,
      stop_mode = pn_omega_mode,
      eig_floor = pn_prox_eta,
      skip_fastpath_certificate = FALSE
    ),
    oracle_eval = list(
      fixed_iters = max(1L, oracle_fixed_iters),
      run_for_exports = as.logical(oracle_run_flag > 0),
      reuse_existing = as.logical(oracle_reuse_flag > 0),
      reuse_file = oracle_reuse_file,
      nondecrease_eps = 1e-12,
      loss_definition = "best_within_fixed_iters",
      scope = "whole_path"
    ),
    numerics = list(
      safe_inv_eps = 1e-8,
      safe_inv_jitter_init = 0,
      safe_inv_jitter_max = 1e-5,
      safe_logdet_jitter_init = 0,
      safe_logdet_jitter_max = 1e-5,
      safe_logdet_eps = 1e-10,
      matrix_condition_eps = 1e-12,
      pn_subproblem_eig_floor = 1e-12,
      null_corner_eps = 1e-8
    ),
    benchmark = list(
      use_oracle_mode = FALSE,
      use_relative_gap_mode = FALSE,
      gap_tol_mode = NULL
    ),
    reporting = list(
      solver_tols = c(solver_tol),
      method_levels = c("Prox-Newton", "Prox-Gradient"),
      write_parameter_catalog = TRUE
    )
  )
}

GLOBAL_NUMERICS <- list(
  safe_inv_eps = 1e-8,
  safe_inv_jitter_init = 0,
  safe_inv_jitter_max = 1e-5,
  safe_logdet_jitter_init = 0,
  safe_logdet_jitter_max = 1e-5,
  safe_logdet_eps = 1e-10,
  matrix_condition_eps = 1e-12
)

set_numeric_controls <- function(cfg) {
  if (is.null(cfg$numerics)) return(invisible(NULL))
  for (nm in names(cfg$numerics)) {
    GLOBAL_NUMERICS[[nm]] <<- cfg$numerics[[nm]]
  }
  invisible(NULL)
}

generate_sparse_gamma <- function(p_aug, q,
                                  sparsity = 0.05,
                                  nnz_per_col = NULL,
                                  mag_range = c(1, 2),
                                  intercept_mode = "all_nonzero",
                                  intercept_mag = c(1, 2),
                                  intercept_signed = TRUE,
                                  intercept_zero = NULL,
                                  signed = TRUE) {
  if (length(mag_range) != 2) stop("mag_range must have length 2")
  if (length(intercept_mag) != 2) stop("intercept_mag must have length 2")
  if (!is.null(intercept_zero)) {
    intercept_mode <- if (isTRUE(intercept_zero)) "zero" else "all_nonzero"
  }
  intercept_mode <- tolower(as.character(intercept_mode[[1]]))
  if (!intercept_mode %in% c("zero", "all_nonzero")) {
    stop("intercept_mode must be one of: 'zero', 'all_nonzero'")
  }
  lo <- min(mag_range); hi <- max(mag_range)
  int_lo <- min(intercept_mag); int_hi <- max(intercept_mag)
  gamma <- matrix(0, p_aug, q)
  idx_pool <- if (p_aug > 1) 2:p_aug else integer(0)
  if (length(idx_pool) == 0 && intercept_mode == "zero") return(gamma)
  if (is.null(nnz_per_col)) {
    nnz_per_col <- if (length(idx_pool) > 0) max(1, round(sparsity * length(idx_pool))) else 0
  } else {
    nnz_per_col <- if (length(idx_pool) > 0) max(1, min(nnz_per_col, length(idx_pool))) else 0
  }
  if (length(idx_pool) > 0 && nnz_per_col > 0) {
    for (j in seq_len(q)) {
      nnz <- min(nnz_per_col, length(idx_pool))
      active <- sample(idx_pool, nnz)
      vals <- runif(nnz, lo, hi)
      if (signed) vals <- vals * sample(c(-1, 1), nnz, replace = TRUE)
      gamma[active, j] <- vals
    }
  }
  if (p_aug >= 1) {
    if (identical(intercept_mode, "all_nonzero")) {
      int_vals <- runif(q, int_lo, int_hi)
      if (isTRUE(intercept_signed)) {
        int_vals <- int_vals * sample(c(-1, 1), q, replace = TRUE)
      }
      zero_idx <- which(int_vals == 0)
      while (length(zero_idx) > 0) {
        int_vals[zero_idx] <- runif(length(zero_idx), int_lo, int_hi)
        if (isTRUE(intercept_signed)) {
          int_vals[zero_idx] <- int_vals[zero_idx] * sample(c(-1, 1), length(zero_idx), replace = TRUE)
        }
        zero_idx <- which(int_vals == 0)
      }
      gamma[1, ] <- int_vals
    } else {
      gamma[1, ] <- 0
    }
  }
  gamma
}

generate_sparse_omega <- function(q,
                                  kappa_target = 50,
                                  offdiag_prob = 0.05,
                                  base_val = 0.5,
                                  ensure_pd = TRUE) {
  if (q == 1) return(matrix(1, 1, 1))
  B <- matrix(0, q, q)
  upper_mask <- matrix(runif(q^2) < offdiag_prob, q, q)
  upper_mask[lower.tri(upper_mask, diag = TRUE)] <- FALSE
  B[upper_mask] <- base_val
  B <- B + t(B)
  eig_B <- eigen(B, symmetric = TRUE, only.values = TRUE)$values
  lambda_min <- min(eig_B)
  lambda_max <- max(eig_B)
  if (abs(lambda_min - lambda_max) < 1e-12) {
    delta <- 1
  } else {
    delta <- (lambda_max - kappa_target * lambda_min) / (kappa_target - 1)
  }
  if (!is.finite(delta) || delta <= -lambda_min + 1e-8) {
    delta <- -lambda_min + 1e-4
  }
  Omega <- B + delta * diag(q)
  if (ensure_pd) {
    eps <- GLOBAL_NUMERICS$matrix_condition_eps
    eig_vals <- suppressWarnings(eigen(symmetrize(Omega), symmetric = TRUE, only.values = TRUE)$values)
    eig_vals <- pmax(eig_vals, eps)
    attr(Omega, "cond_est") <- max(eig_vals) / min(eig_vals)
  }
  Omega
}

compute_null_corner_init <- function(Sxx, Sxy, Syy, unpenalized = 1L, eps = 1e-8) {
  p_aug <- nrow(Sxx); q <- ncol(Sxy)
  gamma_init <- matrix(0, p_aug, q)
  U <- unpenalized
  Sxx_UU <- Sxx[U, U, drop = FALSE]
  Sxy_U <- Sxy[U, , drop = FALSE]
  Sxx_UU_inv <- solve(Sxx_UU)
  B <- t(Sxy_U) %*% Sxx_UU_inv %*% Sxy_U
  diag_term <- diag(Syy - B)
  diag_term <- pmax(diag_term, eps)
  Omega_diag <- 1 / diag_term
  Omega_init <- diag(Omega_diag, nrow = length(Omega_diag))
  gamma_U <- Sxx_UU_inv %*% Sxy_U %*% Omega_init
  gamma_init[U, ] <- gamma_U
  list(gamma = gamma_init, Omega = Omega_init)
}
.ensure_Oinv <- function(Omega, Oinv = NULL) {
  if (is.null(Oinv)) safe_inv_psd(Omega) else symmetrize(Oinv)
}
.ensure_beta <- function(gamma, Omega, Oinv = NULL, beta = NULL) {
  if (!is.null(beta)) return(beta)
  Oinv_eff <- .ensure_Oinv(Omega, Oinv)
  gamma %*% Oinv_eff
}

smooth_obj <- function(gamma, Omega, Sxx, Sxy, Syy, Oinv = NULL, beta = NULL) {
  logdet <- safe_logdet_spd(Omega)
  term1 <- -logdet
  term3 <- -2 * sum(Sxy * gamma)
  term4 <- sum(Omega * Syy)
  
  if (!is.null(beta)) {
    BSB  <- t(beta) %*% Sxx %*% beta
    term2 <- sum(BSB * Omega)
  } else {
    Oinv_eff <- .ensure_Oinv(Omega, Oinv)
    M <- t(gamma) %*% Sxx %*% gamma
    term2 <- sum(Oinv_eff * M)
  }
  term1 + term2 + term3 + term4
}

loss_fn <- function(gamma, Omega, Sxx, Sxy, Syy, n,
                    lambda_gamma, lambda_Omega, lambda_Omega_diag = 0,
                    Oinv = NULL, beta = NULL) {
  smooth_obj(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv, beta = beta) +
    penalty_obj(gamma, Omega, lambda_gamma, lambda_Omega, lambda_Omega_diag = lambda_Omega_diag)
}

penalty_obj <- function(gamma, Omega, lambda_gamma, lambda_Omega, lambda_Omega_diag = 0) {
  pen_g <- lambda_gamma * sum(abs(gamma[-1, , drop = FALSE]))
  pen_o <- lambda_Omega * (sum(abs(Omega)) - sum(abs(diag(Omega)))) +
    lambda_Omega_diag * sum(abs(diag(Omega)))
  pen_g + pen_o
}

nll_fn <- function(gamma, Omega, Sxx, Sxy, Syy, n, Oinv = NULL, beta = NULL) {
  smooth_obj(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv, beta = beta)
}

grad_gamma <- function(gamma, Omega, Sxx, Sxy, Oinv = NULL, beta = NULL) {
  if (is.null(beta)) {
    Oinv_eff <- .ensure_Oinv(Omega, Oinv)
    2 * (Sxx %*% gamma %*% Oinv_eff - Sxy)
  } else {
    2 * (Sxx %*% beta - Sxy)
  }
}

grad_Omega <- function(gamma, Omega, Sxx, Sxy, Syy, Oinv = NULL, beta = NULL) {
  Oinv_eff <- .ensure_Oinv(Omega, Oinv)
  if (is.null(beta)) {
    M <- t(gamma) %*% Sxx %*% gamma
    Syy - Oinv_eff %*% M %*% Oinv_eff - Oinv_eff
  } else {
    BSB <- t(beta) %*% Sxx %*% beta
    Syy - BSB - Oinv_eff
  }
}

H_blocks <- function(gamma, Omega, Sxx, Oinv = NULL, beta = NULL) {
  Oinv_eff <- .ensure_Oinv(Omega, Oinv)
  beta_eff <- .ensure_beta(gamma, Omega, Oinv_eff, beta)
  
  Hgg <- 2 * Sxx
  Hgo <- -2 * Sxx %*% beta_eff
  Hog <- t(Hgo)
  Hoo <- Oinv_eff + 2 * t(beta_eff) %*% Sxx %*% beta_eff
  list(Hgg = Hgg, Hgo = Hgo, Hog = Hog, Hoo = Hoo)
}

H_matrix <- function(Hb) {
  rbind(cbind(Hb$Hgg, Hb$Hgo),
        cbind(Hb$Hog, Hb$Hoo))
}

pack_xi <- function(gamma, Omega) rbind(gamma, Omega)
unpack_xi <- function(Xi, p) list(
  gamma = Xi[1:p, , drop = FALSE],
  Omega = symmetrize(Xi[(p + 1):nrow(Xi), , drop = FALSE])
)

local_norm <- function(d_gamma, d_Omega, gamma, Omega, Sxx, Oinv = NULL, beta = NULL) {
  Oinv_eff <- .ensure_Oinv(Omega, Oinv)
  Hb <- H_blocks(gamma, Omega, Sxx, Oinv = Oinv_eff, beta = beta)
  H  <- H_matrix(Hb)
  Xi_d <- pack_xi(d_gamma, d_Omega)
  val <- sum(Xi_d * (H %*% Xi_d %*% Oinv_eff))
  sqrt(max(val, 0))
}

## =========================================================
##  Prox operator for Omega
## =========================================================

prox_psd_offdiag_l1 <- function(V,
                                tau,
                                cfg_omega_admm = NULL,
                                stop_mode = NULL,
                                Omega_init = NULL,
                                A_init = NULL) {
  cfg <- if (is.null(cfg_omega_admm)) {
    list(max_iter = 1000L, tol_Omega_ADMM = 1e-6, mu = 1, stop_mode = "duality_gap", eig_floor = 0)
  } else {
    cfg_omega_admm
  }
  max_admm <- as.integer(if (!is.null(cfg$max_iter)) cfg$max_iter else 1000L)
  tol <- if (!is.null(cfg$tol_Omega_ADMM)) cfg$tol_Omega_ADMM else 1e-6
  mu <- if (!is.null(cfg$mu)) cfg$mu else 1
  eig_floor <- if (!is.null(cfg$eig_floor)) cfg$eig_floor else 0
  mode <- if (!is.null(stop_mode)) stop_mode else if (!is.null(cfg$stop_mode)) cfg$stop_mode else "duality_gap"
  skip_fastpath_certificate <- isTRUE(cfg$skip_fastpath_certificate)

  Z <- symmetrize(V)
  offdiag_l1 <- function(M) {
    idx <- matrix(TRUE, nrow(M), ncol(M))
    diag(idx) <- FALSE
    sum(abs(M[idx]))
  }
  dual_feasible_Y <- function(A, mu, tau) {
    Y <- -(1 / mu) * A
    diag(Y) <- 0
    idx <- matrix(TRUE, nrow(Y), ncol(Y))
    diag(idx) <- FALSE
    Y[idx] <- pmin(pmax(Y[idx], -tau), tau)
    symmetrize(Y)
  }
  primal_value <- function(Omega) {
    0.5 * sum((Omega - Z)^2) + tau * offdiag_l1(Omega)
  }
  dual_value <- function(Y) {
    K_star <- clip_eig(Z - Y, eps = eig_floor)
    sum(Y * K_star) + 0.5 * sum((K_star - Z)^2)
  }

  omega_hat <- symmetrize(soft_thresh_offdiag(Z, tau))
  q <- nrow(omega_hat)
  if (is_pd_by_chol_rank(omega_hat - eig_floor * diag(q))) {
    attr(omega_hat, "state") <- list(
      Omega = omega_hat,
      A = matrix(0, q, q),
      mode = mode,
      converged = TRUE,
      iters = 0L,
      final_metric = 0
    )
    return(omega_hat)
  }

  omega_hat <- clip_eig(omega_hat, eps = eig_floor)
  Omega <- if (is.null(Omega_init)) omega_hat else symmetrize(Omega_init)
  A <- if (is.null(A_init)) matrix(0, nrow(Omega), ncol(Omega)) else symmetrize(A_init)
  prev_Omega <- Omega
  final_metric <- NA_real_
  converged <- FALSE
  iters <- 0L

  for (l in seq_len(max_admm)) {
    iters <- l
    K <- clip_eig(Omega + mu * A, eps = eig_floor)
    T <- (K + mu * (Z - A)) / (1 + mu)
    Omega_new <- symmetrize(soft_thresh_offdiag(T, (mu * tau) / (1 + mu)))
    A <- A - (K - Omega_new) / mu

    rel_change <- sqrt(sum((Omega_new - prev_Omega)^2)) / max(1, sqrt(sum(prev_Omega^2)))
    p_val <- primal_value(Omega_new)
    Y_feas <- dual_feasible_Y(A, mu, tau)
    d_val <- dual_value(Y_feas)
    gap <- max(p_val - d_val, 0)
    gap_rel <- if (is.finite(p_val)) gap / (1 + abs(p_val)) else Inf
    final_metric <- if (identical(mode, "duality_gap")) gap_rel else rel_change

    if (identical(mode, "duality_gap")) {
      if (is.finite(gap_rel) && gap_rel <= tol) {
        converged <- TRUE
        Omega <- Omega_new
        break
      }
    } else {
      if (is.finite(rel_change) && rel_change <= tol) {
        converged <- TRUE
        Omega <- Omega_new
        break
      }
    }

    prev_Omega <- Omega
    Omega <- Omega_new
  }

  K_out <- clip_eig(symmetrize(Omega), eps = eig_floor)
  attr(K_out, "state") <- list(
    Omega = K_out,
    A = A,
    mode = mode,
    converged = converged,
    iters = iters,
    final_metric = final_metric
  )
  K_out
}

## =========================================================
##  Stopping helpers
## =========================================================

rel_obj_change <- function(prev, curr) {
  abs(curr - prev) / (1 + abs(prev))
}

oracle_gap_ok <- function(curr, oracle, gap_tol, use_relative_gap = FALSE) {
  if (is.null(oracle) || is.null(gap_tol) || !is.finite(oracle) || !is.finite(curr)) return(FALSE)
  gap <- curr - oracle
  if (!use_relative_gap) return(gap <= gap_tol)
  gap / max(1, abs(oracle)) <= gap_tol
}

evaluate_pn_stop_modes <- function(loss_prev, loss_curr, local_norm_value,
                                   oracle_value, tol_pn_sub,
                                   stop_modes = c("local_norm", "relative_change", "oracle_change"),
                                   stop_logic = "any") {
  rel_change <- (loss_prev - loss_curr) / max(1, abs(loss_prev))
  oracle_change <- if (!is.null(oracle_value) && is.finite(oracle_value)) {
    (loss_curr - oracle_value) / max(1, abs(oracle_value))
  } else {
    Inf
  }
  checks <- list(
    local_norm = is.finite(local_norm_value) && local_norm_value <= tol_pn_sub,
    relative_change = is.finite(rel_change) && rel_change >= 0 && rel_change <= tol_pn_sub,
    oracle_change = is.finite(oracle_change) && oracle_change <= tol_pn_sub
  )
  active_modes <- unique(stop_modes)
  active_modes <- active_modes[active_modes %in% names(checks)]
  if (length(active_modes) == 0) active_modes <- "relative_change"
  active_vals <- vapply(active_modes, function(m) checks[[m]], logical(1))
  should_stop <- if (identical(stop_logic, "all")) all(active_vals) else any(active_vals)
  hit_modes <- active_modes[active_vals]
  list(
    should_stop = should_stop,
    hit_modes = hit_modes,
    rel_change = rel_change,
    oracle_change = oracle_change
  )
}

evaluate_pg_stop_modes <- function(loss_prev, loss_curr, l2_step_norm,
                                   oracle_value, tol_pg_sub,
                                   stop_modes = c("relative_change", "oracle_change", "l2_step_norm"),
                                   stop_logic = "any",
                                   l2_norm_tol = NULL) {
  rel_change <- (loss_prev - loss_curr) / max(1, abs(loss_prev))
  oracle_change <- if (!is.null(oracle_value) && is.finite(oracle_value)) {
    (loss_curr - oracle_value) / max(1, abs(oracle_value))
  } else {
    Inf
  }
  l2_tol <- if (is.null(l2_norm_tol) || !is.finite(l2_norm_tol)) tol_pg_sub else l2_norm_tol
  checks <- list(
    relative_change = is.finite(rel_change) && rel_change >= 0 && rel_change <= tol_pg_sub,
    oracle_change = is.finite(oracle_change) && oracle_change <= tol_pg_sub,
    l2_step_norm = is.finite(l2_step_norm) && l2_step_norm <= l2_tol
  )
  active_modes <- unique(stop_modes)
  active_modes <- active_modes[active_modes %in% names(checks)]
  if (length(active_modes) == 0) active_modes <- "relative_change"
  active_vals <- vapply(active_modes, function(m) checks[[m]], logical(1))
  should_stop <- if (identical(stop_logic, "all")) all(active_vals) else any(active_vals)
  hit_modes <- active_modes[active_vals]
  list(
    should_stop = should_stop,
    hit_modes = hit_modes,
    rel_change = rel_change,
    oracle_change = oracle_change,
    l2_step_norm = l2_step_norm
  )
}

## =========================================================
##  Prox-Gradient with improved stopping
## =========================================================

pg_sparse_mvreg <- function(Xc, Y, lambda_gamma, lambda_Omega,
                            gamma_init = NULL, Omega_init = NULL,
                            max_iter = 200, tol = 1e-4, L0 = 1,
                            track_loss = TRUE,
                            ctrl = NULL, warm_state = NULL,
                            oracle_value = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                            cfg = SIM_CONFIG) {
  
  if (!is.null(cfg$outer_pg)) {
    max_iter <- cfg$outer_pg$max_iter
    tol <- cfg$outer_pg$tol_PG_sub
    L0 <- cfg$outer_pg$L0
  }
  min_iter_pg <- if (!is.null(cfg$outer_pg$min_iter)) as.integer(cfg$outer_pg$min_iter) else 100L
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- ctrl$maxit
    if (!is.null(ctrl$min_iter)) min_iter_pg <- as.integer(ctrl$min_iter)
    if (!is.null(ctrl$tol)) tol <- ctrl$tol
    if (!is.null(ctrl$L0)) L0 <- ctrl$L0
  }
  if (!is.finite(min_iter_pg) || is.na(min_iter_pg)) min_iter_pg <- 100L
  min_iter_pg <- as.integer(min_iter_pg)
  if (min_iter_pg < 0L) min_iter_pg <- 0L
  if (min_iter_pg > max_iter) {
    warning(sprintf("PG min_iter (%d) exceeds max_iter (%d); clipping to max_iter.", min_iter_pg, max_iter))
    min_iter_pg <- as.integer(max_iter)
  }
  
  pg_stop_modes <- if (!is.null(cfg$outer_pg$stop_modes)) cfg$outer_pg$stop_modes else c("relative_change")
  pg_stop_logic <- if (!is.null(cfg$outer_pg$stop_logic)) cfg$outer_pg$stop_logic else "any"
  l2_norm_tol <- if (!is.null(cfg$outer_pg$l2_norm_tol)) cfg$outer_pg$l2_norm_tol else tol
  if (!is.null(ctrl$stop_modes)) pg_stop_modes <- ctrl$stop_modes
  if (!is.null(ctrl$stop_logic)) pg_stop_logic <- ctrl$stop_logic
  if (!is.null(ctrl$l2_norm_tol)) l2_norm_tol <- ctrl$l2_norm_tol
  pg_omega_cfg <- cfg$omega_prox_admm_pg
  
  n <- nrow(Xc); p <- ncol(Xc); q <- ncol(Y)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Y) / n
  Syy <- crossprod(Y) / n
  
  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q)          else symmetrize(Omega_init)
  Oinv  <- safe_inv_psd(Omega)
  
  t0 <- Sys.time()
  loss_curr <- loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                       lambda_gamma, lambda_Omega, Oinv = Oinv)
  
  if (track_loss) {
    loss_hist <- numeric(max_iter + 1)
    time_hist <- numeric(max_iter + 1)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }
  
  L_prev <- L0
  converged <- FALSE
  stop_reason <- NA_character_
  backtrack_stalls <- 0L
  pg_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$psd_state)) warm_state$psd_state else NULL
  
  for (m in seq_len(max_iter)) {
    Lm <- L_prev
    loss_prev <- loss_curr
    accepted_step <- FALSE
    bt_iter <- 0L
    
    repeat {
      bt_iter <- bt_iter + 1L
      if (bt_iter > 100L) {
        backtrack_stalls <- backtrack_stalls + 1L
        L_prev <- Lm
        break
      }
      Gg_m <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv)
      Go_m <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv)
      
      Vg_m <- gamma - Gg_m / Lm
      Vo_m <- symmetrize(Omega - Go_m / Lm)
      
      s_gamma_m <- soft_thresh(Vg_m, lambda_gamma / Lm)
      s_gamma_m[1, ] <- Vg_m[1, ]
      
      s_Omega_m <- prox_psd_offdiag_l1(
        Vo_m,
        tau = lambda_Omega / Lm,
        cfg_omega_admm = pg_omega_cfg,
        Omega_init = if (is.null(pg_psd_state)) Omega else pg_psd_state$Omega,
        A_init = if (is.null(pg_psd_state)) NULL else pg_psd_state$A
      )
      pg_psd_state <- attr(s_Omega_m, "state")
      
      d_gamma_m <- s_gamma_m - gamma
      d_Omega_m <- s_Omega_m - Omega
      
      lambda_m <- local_norm(d_gamma_m, d_Omega_m, gamma, Omega, Sxx, Oinv = Oinv)
      beta_m   <- sqrt(Lm) * sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))
      
      if (lambda_m^2 / max(beta_m^2, .Machine$double.eps) + lambda_m > 1) {
        Lm <- 2 * Lm
        next
      }
      
      alpha_m <- if (lambda_m <= .Machine$double.eps) {
        1
      } else {
        (beta_m^2) / (lambda_m * (lambda_m + beta_m^2))
      }
      gamma_old <- gamma
      Omega_old <- Omega
      
      gamma_candidate <- gamma_old + alpha_m * d_gamma_m
      Omega_candidate <- symmetrize(Omega_old + alpha_m * d_Omega_m)
      
      Oinv_try <- tryCatch(safe_inv_psd(Omega_candidate), error = function(e) NULL)
      if (is.null(Oinv_try)) {
        backtrack_stalls <- backtrack_stalls + 1L
        L_prev <- Lm
        break
      }
      
      loss_try <- loss_fn(gamma_candidate, Omega_candidate, Sxx, Sxy, Syy, n,
                          lambda_gamma, lambda_Omega, Oinv = Oinv_try)
      if (!is.finite(loss_try)) {
        backtrack_stalls <- backtrack_stalls + 1L
        L_prev <- Lm
        break
      }
      
      gamma <- gamma_candidate
      Omega <- Omega_candidate
      Oinv  <- Oinv_try
      loss_curr <- loss_try
      L_prev <- Lm
      accepted_step <- TRUE

      l2_step_norm <- sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))
      stop_eval <- evaluate_pg_stop_modes(
        loss_prev = loss_prev,
        loss_curr = loss_curr,
        l2_step_norm = l2_step_norm,
        oracle_value = oracle_value,
        tol_pg_sub = tol,
        stop_modes = pg_stop_modes,
        stop_logic = pg_stop_logic,
        l2_norm_tol = l2_norm_tol
      )
      if (m >= min_iter_pg && isTRUE(stop_eval$should_stop)) {
        converged <- TRUE
        stop_reason <- sprintf("PG stop modes reached: %s", paste(stop_eval$hit_modes, collapse = "|"))
        break
      }

      ## Optional extra oracle-gap stop (independent of stop-mode evaluator).
      if (m >= min_iter_pg && oracle_gap_ok(loss_curr, oracle_value, gap_tol, use_relative_gap)) {
        converged <- TRUE
        stop_reason <- "oracle gap reached"
        break
      }

      break
    }
    
    if (track_loss) {
      loss_hist[m + 1] <- loss_curr
      time_hist[m + 1] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    }
    
    if (converged) break
    if (!accepted_step) next
  }
  
  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out <- list(gamma = gamma, Omega = Omega, iters = m,
              converged = converged,
              stop_reason = ifelse(is.na(stop_reason), "max_iter reached", stop_reason),
              elapsed_time_sec = elapsed_time_sec,
              Sxx = Sxx, Sxy = Sxy, Syy = Syy, n = n,
              backtrack_stalls = backtrack_stalls,
              psd_state = pg_psd_state)
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m + 1)]
    out$time_hist <- time_hist[1:(m + 1)]
  }
  out
}

## =========================================================
##  Prox-Gradient to PN-reference target loss
## =========================================================

pg_sparse_mvreg_to_target <- function(Xc, Y, lambda_gamma, lambda_Omega,
                                      target_loss,
                                      gamma_init = NULL, Omega_init = NULL,
                                      max_iter = 10000L, L0 = 1,
                                      track_loss = TRUE,
                                      ctrl = NULL, warm_state = NULL,
                                      target_eval_fn = NULL,
                                      target_eps = NULL,
                                      cfg = SIM_CONFIG) {
  if (is.null(target_loss) || !is.finite(target_loss)) {
    stop("target_loss must be a finite numeric value")
  }

  pg_target_cfg <- if (!is.null(cfg$pg_target)) cfg$pg_target else list()
  if (!is.null(cfg$outer_pg)) {
    L0 <- cfg$outer_pg$L0
  }
  if (!is.null(pg_target_cfg$max_iter)) {
    max_iter <- as.integer(pg_target_cfg$max_iter)
  }
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- as.integer(ctrl$maxit)
    if (!is.null(ctrl$L0)) L0 <- ctrl$L0
    if (!is.null(ctrl$target_eps)) target_eps <- ctrl$target_eps
  }
  if (!is.finite(max_iter) || is.na(max_iter) || max_iter < 1L) max_iter <- 1L
  max_iter <- as.integer(max_iter)

  if (is.null(target_eps)) {
    target_eps <- if (!is.null(pg_target_cfg$target_eps)) pg_target_cfg$target_eps else 1e-12
  }
  if (!is.finite(target_eps) || is.na(target_eps)) target_eps <- 1e-12
  target_eps <- max(target_eps, 0)

  pg_omega_cfg <- cfg$omega_prox_admm_pg
  n <- nrow(Xc); p <- ncol(Xc); q <- ncol(Y)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Y) / n
  Syy <- crossprod(Y) / n

  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q) else symmetrize(Omega_init)
  Oinv <- safe_inv_psd(Omega)

  t0 <- Sys.time()
  loss_curr <- loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                       lambda_gamma, lambda_Omega, Oinv = Oinv)

  if (track_loss) {
    loss_hist <- numeric(max_iter + 1L)
    time_hist <- numeric(max_iter + 1L)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }

  L_prev <- L0
  target_reached <- FALSE
  stop_reason <- NA_character_
  backtrack_stalls <- 0L
  omega_admm_iters_total <- 0L
  pg_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$psd_state)) warm_state$psd_state else NULL
  m_last <- 0L
  target_metric_curr <- if (is.null(target_eval_fn)) {
    loss_curr
  } else {
    target_eval_fn(gamma, Omega)
  }

  if (is.finite(target_metric_curr) && target_metric_curr <= target_loss + target_eps) {
    target_reached <- TRUE
    stop_reason <- "target_reached"
  }

  if (!target_reached) {
    for (m in seq_len(max_iter)) {
      m_last <- m
      Lm <- L_prev
      accepted_step <- FALSE
      backtracking_failed <- FALSE
      bt_iter <- 0L

      repeat {
        bt_iter <- bt_iter + 1L
        if (bt_iter > 100L) {
          backtrack_stalls <- backtrack_stalls + 1L
          L_prev <- Lm
          backtracking_failed <- TRUE
          break
        }
        Gg_m <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv)
        Go_m <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv)

        Vg_m <- gamma - Gg_m / Lm
        Vo_m <- symmetrize(Omega - Go_m / Lm)

        s_gamma_m <- soft_thresh(Vg_m, lambda_gamma / Lm)
        s_gamma_m[1, ] <- Vg_m[1, ]

        s_Omega_m <- prox_psd_offdiag_l1(
          Vo_m,
          tau = lambda_Omega / Lm,
          cfg_omega_admm = pg_omega_cfg,
          Omega_init = if (is.null(pg_psd_state)) Omega else pg_psd_state$Omega,
          A_init = if (is.null(pg_psd_state)) NULL else pg_psd_state$A
        )
        pg_psd_state <- attr(s_Omega_m, "state")
        omega_admm_iters_total <- omega_admm_iters_total + if (!is.null(pg_psd_state$iters)) pg_psd_state$iters else 0L

        d_gamma_m <- s_gamma_m - gamma
        d_Omega_m <- s_Omega_m - Omega

        lambda_m <- local_norm(d_gamma_m, d_Omega_m, gamma, Omega, Sxx, Oinv = Oinv)
        beta_m <- sqrt(Lm) * sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))

        if (lambda_m^2 / max(beta_m^2, .Machine$double.eps) + lambda_m > 1) {
          Lm <- 2 * Lm
          next
        }

        alpha_m <- if (lambda_m <= .Machine$double.eps) {
          1
        } else {
          (beta_m^2) / (lambda_m * (lambda_m + beta_m^2))
        }
        gamma_candidate <- gamma + alpha_m * d_gamma_m
        Omega_candidate <- symmetrize(Omega + alpha_m * d_Omega_m)

        Oinv_try <- tryCatch(safe_inv_psd(Omega_candidate), error = function(e) NULL)
        if (is.null(Oinv_try)) {
          backtrack_stalls <- backtrack_stalls + 1L
          L_prev <- Lm
          backtracking_failed <- TRUE
          break
        }

        loss_try <- loss_fn(gamma_candidate, Omega_candidate, Sxx, Sxy, Syy, n,
                            lambda_gamma, lambda_Omega, Oinv = Oinv_try)
        if (!is.finite(loss_try)) {
          backtrack_stalls <- backtrack_stalls + 1L
          L_prev <- Lm
          backtracking_failed <- TRUE
          break
        }

        gamma <- gamma_candidate
        Omega <- Omega_candidate
        Oinv <- Oinv_try
        loss_curr <- loss_try
        L_prev <- Lm
        accepted_step <- TRUE
        target_metric_curr <- if (is.null(target_eval_fn)) {
          loss_curr
        } else {
          target_eval_fn(gamma, Omega)
        }
        break
      }

      if (track_loss) {
        loss_hist[m + 1L] <- loss_curr
        time_hist[m + 1L] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      }

      if (accepted_step && is.finite(target_metric_curr) &&
          target_metric_curr <= target_loss + target_eps) {
        target_reached <- TRUE
        stop_reason <- "target_reached"
        break
      }
      if (backtracking_failed) {
        stop_reason <- "backtracking_stall"
        break
      }
    }
  }

  if (is.na(stop_reason)) {
    stop_reason <- if (target_reached) "target_reached" else "max_iter_no_target"
  }

  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out <- list(
    gamma = gamma,
    Omega = Omega,
    iters = m_last,
    iters_to_target_or_stop = m_last,
    converged = target_reached,
    target_reached = target_reached,
    target_loss_ref = target_loss,
    target_eps = target_eps,
    stop_reason = stop_reason,
    elapsed_time_sec = elapsed_time_sec,
    elapsed_sec_to_target_or_stop = elapsed_time_sec,
    target_metric_value = target_metric_curr,
    omega_prox_admm_iters_total = omega_admm_iters_total,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n,
    backtrack_stalls = backtrack_stalls,
    psd_state = pg_psd_state
  )
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m_last + 1L)]
    out$time_hist <- time_hist[1:(m_last + 1L)]
  }
  out
}

## =========================================================
##  Prox-Newton subproblem ADMM
## =========================================================

pn_subproblem_admm <- function(gamma, Omega, Sxx, Sxy, Syy,
                               lambda_gamma, lambda_Omega,
                               Oinv = NULL, beta = NULL,
                               rho = 1, mu = 1,
                               max_admm = 10000, admm_tol = NULL,
                               eig_floor = 1e-12,
                               adaptive_rho = TRUE,
                               rho_mu = 10,
                               rho_tau_inc = 2,
                               rho_tau_dec = 2,
                               rho_min = 1e-8,
                               rho_max = 1e8,
                               state = NULL,
                               n = NULL,
                               track_trace = FALSE,
                               cfg = SIM_CONFIG) {
  p <- nrow(gamma); q <- ncol(gamma)

  sub_cfg <- cfg$pn_subproblem_admm
  rho_cfg <- sub_cfg$adaptive_rho
  max_admm <- if (!is.null(sub_cfg$max_iter)) sub_cfg$max_iter else max_admm
  if (is.null(admm_tol)) {
    admm_tol <- if (!is.null(sub_cfg$tol_PN_ADMM_base)) sub_cfg$tol_PN_ADMM_base else 1e-4
  }
  eig_floor <- if (!is.null(cfg$numerics$pn_subproblem_eig_floor)) cfg$numerics$pn_subproblem_eig_floor else eig_floor
  adaptive_rho <- isTRUE(rho_cfg$enabled)
  rho <- if (!is.null(rho_cfg$rho)) rho_cfg$rho else rho
  rho_mu <- if (!is.null(rho_cfg$rho_mu)) rho_cfg$rho_mu else rho_mu
  rho_tau_inc <- if (!is.null(rho_cfg$rho_tau_inc)) rho_cfg$rho_tau_inc else rho_tau_inc
  rho_tau_dec <- if (!is.null(rho_cfg$rho_tau_dec)) rho_cfg$rho_tau_dec else rho_tau_dec
  rho_min <- if (!is.null(rho_cfg$rho_min)) rho_cfg$rho_min else rho_min
  rho_max <- if (!is.null(rho_cfg$rho_max)) rho_cfg$rho_max else rho_max
  stop_mode <- if (!is.null(sub_cfg$stop_mode)) sub_cfg$stop_mode else "residual_plus_proxy"
  
  beta_eff <- .ensure_beta(gamma, Omega, Oinv, beta)
  Oinv_eff <- .ensure_Oinv(Omega, Oinv)
  
  Gg <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv_eff, beta = beta_eff)
  Go <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv_eff, beta = beta_eff)
  P  <- pack_xi(Gg, Go)
  
  Hb <- H_blocks(gamma, Omega, Sxx, Oinv = Oinv_eff, beta = beta_eff)
  H  <- symmetrize(H_matrix(Hb))
  
  Xi <- pack_xi(gamma, Omega)
  Gm <- P - H %*% Xi %*% Oinv_eff
  
  eigH <- eigen(symmetrize(H), symmetric = TRUE)
  UH   <- eigH$vectors
  lamH <- pmax(eigH$values, eig_floor)
  
  eigS <- eigen(symmetrize(Oinv_eff), symmetric = TRUE)
  US   <- eigS$vectors
  lamS <- pmax(eigS$values, eig_floor)
  
  Xi_var <- Xi
  Z_var  <- Xi
  Gam    <- matrix(0, p + q, q)
  rho_curr <- max(min(if (is.finite(rho) && rho > 0) rho else 1, rho_max), rho_min)
  if (!is.null(state)) {
    if (!is.null(state$Xi)) Xi_var <- state$Xi
    if (!is.null(state$Z))  Z_var  <- state$Z
    if (!is.null(state$Gam)) Gam   <- state$Gam
    if (!is.null(state$rho) && is.finite(state$rho) && state$rho > 0) {
      rho_curr <- max(min(state$rho, rho_max), rho_min)
    }
  }
  prox_state <- if (!is.null(state)) state$psd_state else NULL
  
  Den <- outer(lamH, lamS, "*") + rho_curr
  admm_converged <- FALSE
  k_last <- 0L
  inner_trace_list <- if (track_trace) vector("list", max_admm) else NULL
  prev_inner_loss <- NA_real_
  normalized_gap_proxy_last <- Inf
  
  for (k in 1:max_admm) {
    k_last <- k
    rho_iter <- rho_curr
    Z_prev <- Z_var
    R  <- rho_iter * Z_var - Gam - Gm
    Rt <- crossprod(UH, R) %*% US
    Y  <- Rt / Den
    Xi_var <- UH %*% Y %*% t(US)
    
    Xi_parts <- unpack_xi(Xi_var + Gam / rho_iter, p)
    Zg <- soft_thresh(Xi_parts$gamma, lambda_gamma / rho_iter)
    Zg[1, ] <- Xi_parts$gamma[1, ]
    
    Zo <- prox_psd_offdiag_l1(
      Xi_parts$Omega,
      tau = lambda_Omega / rho_iter,
      cfg_omega_admm = cfg$omega_prox_admm_pn,
      Omega_init = if (is.null(prox_state)) Omega else prox_state$Omega,
      A_init = if (is.null(prox_state)) NULL else prox_state$A
    )
    prox_state <- attr(Zo, "state")
    Z_new <- pack_xi(Zg, Zo)
    
    Gam <- Gam + rho_iter * (Xi_var - Z_new)
    
    r_norm <- sqrt(sum((Xi_var - Z_new)^2))
    s_norm <- rho_iter * sqrt(sum((Z_new - Z_prev)^2))
    Z_var  <- Z_new
    
    scale_pri <- max(sqrt(length(Xi_var)), sqrt(sum(Xi_var^2)), sqrt(sum(Z_var^2)))
    scale_dual <- max(sqrt(length(Gam)), sqrt(sum(Gam^2)))
    eps_pri <- admm_tol * scale_pri
    eps_dual <- admm_tol * scale_dual

    inner_loss <- NA_real_
    if (!is.null(n) && is.finite(n) && n > 0) {
      Oinv_zo <- tryCatch(safe_inv_psd(Zo), error = function(e) NULL)
      if (!is.null(Oinv_zo)) {
        inner_loss <- loss_fn(Zg, Zo, Sxx, Sxy, Syy, n, lambda_gamma, lambda_Omega, Oinv = Oinv_zo)
      }
    }
    progress_proxy <- if (is.finite(prev_inner_loss) && is.finite(inner_loss)) {
      abs(prev_inner_loss - inner_loss) / max(1, abs(prev_inner_loss))
    } else {
      NA_real_
    }
    prev_inner_loss <- inner_loss
    normalized_gap_proxy <- max(r_norm / max(eps_pri, .Machine$double.eps),
                                s_norm / max(eps_dual, .Machine$double.eps))
    normalized_gap_proxy_last <- normalized_gap_proxy

    if (track_trace) {
      inner_trace_list[[k]] <- data.frame(
        inner_iter = k,
        training_loss = inner_loss,
        r_norm = r_norm,
        s_norm = s_norm,
        residual_sum = r_norm + s_norm,
        eps_pri = eps_pri,
        eps_dual = eps_dual,
        primal_dual_gap = normalized_gap_proxy,
        progress_proxy = progress_proxy,
        admm_tol_target = admm_tol,
        rho = rho_iter,
        sub_stop_mode = stop_mode,
        omega_stop_mode = if (!is.null(prox_state$mode)) prox_state$mode else NA_character_,
        omega_stop_metric = if (!is.null(prox_state$final_metric)) prox_state$final_metric else NA_real_,
        stringsAsFactors = FALSE
      )
    }

    residual_ok <- (r_norm <= eps_pri && s_norm <= eps_dual)
    proxy_ok <- is.finite(progress_proxy) && progress_proxy <= admm_tol
    if (identical(stop_mode, "residual_plus_proxy")) {
      if (residual_ok && (is.na(progress_proxy) || proxy_ok)) {
        admm_converged <- TRUE
        break
      }
    } else if (residual_ok) {
      admm_converged <- TRUE
      break
    }

    # Boyd-style residual balancing for adaptive ADMM penalty.
    if (adaptive_rho) {
      rho_new <- rho_iter
      if (r_norm > rho_mu * s_norm) {
        rho_new <- min(rho_iter * rho_tau_inc, rho_max)
      } else if (s_norm > rho_mu * r_norm) {
        rho_new <- max(rho_iter / rho_tau_dec, rho_min)
      }
      if (abs(rho_new - rho_iter) > .Machine$double.eps) {
        # Keep scaled dual variable u = y/rho invariant when rho changes.
        Gam <- Gam * (rho_new / rho_iter)
        rho_curr <- rho_new
        Den <- outer(lamH, lamS, "*") + rho_curr
      }
    }

  }
  
  out_sub <- unpack_xi(Z_var, p)
  attr(out_sub$Omega, "state") <- list(
    psd_state = prox_state,
    Xi = Xi_var,
    Z = Z_var,
    Gam = Gam,
    rho = rho_curr
  )
  out_sub$inner_iters <- k_last
  out_sub$inner_converged <- admm_converged
  out_sub$normalized_gap_proxy <- normalized_gap_proxy_last
  out_sub$subproblem_stop_mode <- stop_mode
  out_sub$inner_trace <- if (track_trace && k_last > 0) {
    bind_rows_safe(inner_trace_list[seq_len(k_last)])
  } else {
    NULL
  }
  out_sub
}

## =========================================================
##  Prox-Newton outer loop with optional oracle stopping
## =========================================================

pn_sparse_mvreg <- function(Xc, Y, lambda_gamma, lambda_Omega,
                            gamma_init = NULL, Omega_init = NULL,
                            max_iter = 100, tol = 1e-4, track_loss = TRUE,
                            ctrl = NULL, warm_state = NULL,
                            oracle_value = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                            track_diagnostics = FALSE,
                            cfg = SIM_CONFIG,
                            force_max_iter = NULL,
                            ignore_stop = FALSE) {

  pn_cfg <- cfg$outer_pn
  pn_sub_cfg <- cfg$pn_subproblem_admm
  line_search_cfg <- pn_cfg$line_search

  max_iter <- pn_cfg$max_iter
  tol <- pn_cfg$tol_PN_sub
  min_iter_pn <- if (!is.null(pn_cfg$min_iter)) as.integer(pn_cfg$min_iter) else 0L
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- ctrl$maxit
    if (!is.null(ctrl$tol)) tol <- ctrl$tol
  }
  if (!is.null(force_max_iter)) max_iter <- as.integer(force_max_iter)
  if (!is.finite(min_iter_pn) || is.na(min_iter_pn)) min_iter_pn <- 0L
  min_iter_pn <- as.integer(max(0L, min_iter_pn))
  if (min_iter_pn > max_iter) min_iter_pn <- as.integer(max_iter)

  n <- nrow(Xc); p <- ncol(Xc); q <- ncol(Y)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Y) / n
  Syy <- crossprod(Y) / n

  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q) else symmetrize(Omega_init)
  Oinv <- safe_inv_psd(Omega)

  t0 <- Sys.time()
  loss_curr <- loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                       lambda_gamma, lambda_Omega, Oinv = Oinv)

  if (track_loss) {
    loss_hist <- numeric(max_iter + 1)
    time_hist <- numeric(max_iter + 1)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }

  if (track_diagnostics) {
    outer_trace_list <- vector("list", max_iter + 1)
    inner_trace_list <- vector("list", max_iter)
    refinement_trace_list <- vector("list", max_iter * (pn_sub_cfg$max_refinement_rounds + 1L))
    refinement_trace_idx <- 0L
    cond0 <- matrix_condition_stats(Omega)
    sparse0 <- matrix_sparsity_stats(gamma, Omega)
    gap0 <- if (!is.null(oracle_value) && is.finite(oracle_value)) loss_curr - oracle_value else NA_real_
    rel_gap0 <- if (is.finite(gap0) && !is.null(oracle_value) && is.finite(oracle_value)) {
      gap0 / max(1, abs(oracle_value))
    } else {
      NA_real_
    }
    outer_trace_list[[1]] <- data.frame(
      outer_iter = 0L,
      training_loss = loss_curr,
      delta_loss = NA_real_,
      relative_obj_change = NA_real_,
      oracle_gap_abs = gap0,
      oracle_gap_rel = rel_gap0,
      local_norm = NA_real_,
      step_size = NA_real_,
      line_search_halvings = NA_integer_,
      line_search_success = NA,
      line_search_forced = NA,
      armijo_lhs = NA_real_,
      armijo_rhs = NA_real_,
      inner_iters = 0L,
      inner_converged = NA,
      admm_tol_used = NA_real_,
      direction_norm_fro = NA_real_,
      refinement_triggered = NA,
      refinement_rounds = NA_integer_,
      subproblem_attempts = NA_integer_,
      stop_mode_hit = NA_character_,
      min_eig = cond0$min_eig,
      max_eig = cond0$max_eig,
      kappa = cond0$kappa,
      nnz_gamma_total = sparse0$nnz_gamma_total,
      nnz_gamma_pen = sparse0$nnz_gamma_pen,
      gamma_pen_sparsity = sparse0$gamma_pen_sparsity,
      nnz_omega_offdiag_upper = sparse0$nnz_omega_offdiag_upper,
      omega_offdiag_sparsity = sparse0$omega_offdiag_sparsity,
      elapsed_sec = 0,
      stringsAsFactors = FALSE
    )
  }

  converged <- FALSE
  stop_reason <- NA_character_
  lambda_hist <- rep(NA_real_, max_iter)
  pn_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$psd_state)) warm_state$psd_state else NULL
  m_last <- 0L

  for (m in seq_len(max_iter)) {
    m_last <- m
    loss_prev <- loss_curr
    beta <- gamma %*% Oinv

    admm_tol_curr <- pn_sub_cfg$tol_PN_ADMM_base
    refinement_triggered <- FALSE
    refinement_rounds <- 0L
    total_inner_iters_m <- 0L
    all_inner_converged_m <- TRUE
    subproblem_attempts <- 0L
    total_ls_halvings <- NA_integer_
    ls_success <- FALSE
    line_search_forced <- FALSE
    alpha <- NA_real_
    ls_halvings <- 0L
    armijo_lhs_used <- NA_real_
    armijo_rhs_used <- NA_real_
    gamma_new <- gamma
    Omega_new <- Omega
    Oinv_new <- Oinv
    loss_new <- loss_prev
    lam <- NA_real_
    d_norm <- NA_real_
    pn_step_failed <- FALSE
    stop_mode_hit <- NA_character_
    inner_trace_m_accum <- list()
    inner_trace_m_idx <- 0L

    max_attempts <- pn_sub_cfg$max_refinement_rounds + 1L
    for (attempt in seq_len(max_attempts)) {
      subproblem_attempts <- attempt
      sub <- pn_subproblem_admm(
        gamma, Omega, Sxx, Sxy, Syy,
        lambda_gamma, lambda_Omega,
        Oinv = Oinv, beta = beta,
        admm_tol = admm_tol_curr,
        state = pn_psd_state,
        n = n,
        track_trace = track_diagnostics,
        cfg = cfg
      )
      pn_psd_state <- attr(sub$Omega, "state")

      if (!is.null(sub$inner_iters) && is.finite(sub$inner_iters)) {
        total_inner_iters_m <- total_inner_iters_m + sub$inner_iters
      }
      if (!isTRUE(sub$inner_converged)) all_inner_converged_m <- FALSE

      d_gamma <- sub$gamma - gamma
      d_Omega <- sub$Omega - Omega
      d_norm <- sqrt(sum(d_gamma^2) + sum(d_Omega^2))
      lam <- local_norm(d_gamma, d_Omega, gamma, Omega, Sxx, Oinv = Oinv)
      alpha_init <- (1 + lam)^(-1)

      alpha_try <- alpha_init
      ls_halvings <- 0L
      ls_success <- FALSE
      for (ls_try in 0:line_search_cfg$max_halving) {
        if (alpha_try < line_search_cfg$min_alpha) break
        gamma_try <- gamma + alpha_try * d_gamma
        Omega_try <- symmetrize(Omega + alpha_try * d_Omega)
        Oinv_try <- tryCatch(safe_inv_psd(Omega_try), error = function(e) NULL)
        if (is.null(Oinv_try)) {
          alpha_try <- alpha_try * 0.5
          ls_halvings <- ls_halvings + 1L
          next
        }
        loss_try <- loss_fn(gamma_try, Omega_try, Sxx, Sxy, Syy, n,
                            lambda_gamma, lambda_Omega, Oinv = Oinv_try)
        if (is.finite(loss_try) && (loss_try <= loss_prev + line_search_cfg$descent_eps)) {
          alpha <- alpha_try
          ls_success <- TRUE
          gamma_new <- gamma_try
          Omega_new <- Omega_try
          Oinv_new <- Oinv_try
          loss_new <- loss_try
          break
        }
        alpha_try <- alpha_try * 0.5
        ls_halvings <- ls_halvings + 1L
      }
      total_ls_halvings <- as.integer(ls_halvings)

      if (track_diagnostics && !is.null(sub$inner_trace) && nrow(sub$inner_trace) > 0) {
        inner_trace_attempt <- sub$inner_trace
        inner_trace_attempt$outer_iter <- m
        inner_trace_attempt$sub_attempt <- attempt
        inner_trace_attempt$admm_tol_target <- admm_tol_curr
        inner_trace_attempt$direction_norm_fro <- d_norm
        names(inner_trace_attempt)[names(inner_trace_attempt) == "training_loss"] <- "inner_training_loss"
        inner_trace_m_idx <- inner_trace_m_idx + 1L
        inner_trace_m_accum[[inner_trace_m_idx]] <- inner_trace_attempt
      }

      if (track_diagnostics) {
        refinement_trace_idx <- refinement_trace_idx + 1L
        refinement_trace_list[[refinement_trace_idx]] <- data.frame(
          outer_iter = m,
          sub_attempt = attempt,
          admm_tol = admm_tol_curr,
          line_search_halvings = ls_halvings,
          line_search_success = ls_success,
          inner_iters = sub$inner_iters,
          inner_converged = sub$inner_converged,
          stringsAsFactors = FALSE
        )
      }

      if (ls_success) break

      next_tol <- max(admm_tol_curr / pn_sub_cfg$refine_factor, pn_sub_cfg$tol_PN_ADMM_floor)
      can_refine <- (ls_halvings >= pn_sub_cfg$refine_trigger_halvings) &&
        (attempt <= pn_sub_cfg$max_refinement_rounds) &&
        (next_tol < admm_tol_curr - .Machine$double.eps)
      if (can_refine) {
        refinement_triggered <- TRUE
        refinement_rounds <- refinement_rounds + 1L
        admm_tol_curr <- next_tol
        next
      }

      pn_step_failed <- TRUE
      if (!ignore_stop) stop_reason <- "PN step failed to decrease objective"
      break
    }

    if (!ls_success) {
      alpha <- 0
      gamma_new <- gamma
      Omega_new <- Omega
      Oinv_new <- Oinv
      loss_new <- loss_prev
      if (ignore_stop) {
        pn_step_failed <- FALSE
      } else {
        pn_step_failed <- TRUE
      }
    }

    lambda_hist[m] <- lam
    if (track_diagnostics && inner_trace_m_idx > 0L) {
      inner_trace_list[[m]] <- bind_rows_safe(inner_trace_m_accum)
    }

    gamma <- gamma_new
    Omega <- Omega_new
    Oinv <- Oinv_new
    loss_curr <- loss_new

    if (!pn_step_failed && !ignore_stop && m >= min_iter_pn) {
      stop_eval <- evaluate_pn_stop_modes(
        loss_prev = loss_prev,
        loss_curr = loss_curr,
        local_norm_value = lam,
        oracle_value = oracle_value,
        tol_pn_sub = tol,
        stop_modes = pn_cfg$stop_modes,
        stop_logic = pn_cfg$stop_logic
      )
      if (isTRUE(stop_eval$should_stop)) {
        converged <- TRUE
        stop_mode_hit <- paste(stop_eval$hit_modes, collapse = "|")
        stop_reason <- sprintf("PN stop modes reached: %s", stop_mode_hit)
        cat(sprintf(
          "[PN stop] iter %d/%d | reason=stop_modes | hit=%s | local_norm=%.3e | rel_change=%.3e | tol_PN_sub=%.1e\n",
          m, max_iter, stop_mode_hit, lam, stop_eval$rel_change, tol
        ))
        flush.console()
      } else if (oracle_gap_ok(loss_curr, oracle_value, gap_tol, use_relative_gap)) {
        converged <- TRUE
        stop_reason <- "oracle gap reached"
        cat(sprintf(
          "[PN stop] iter %d/%d | reason=oracle_gap | local_norm=%.3e | rel_change=%.3e | tol_PN_sub=%.1e\n",
          m, max_iter, lam, stop_eval$rel_change, tol
        ))
        flush.console()
      }
    }

    if (track_diagnostics) {
      gap_abs <- if (!is.null(oracle_value) && is.finite(oracle_value)) loss_curr - oracle_value else NA_real_
      gap_rel <- if (is.finite(gap_abs) && !is.null(oracle_value) && is.finite(oracle_value)) {
        gap_abs / max(1, abs(oracle_value))
      } else {
        NA_real_
      }
      cond_m <- matrix_condition_stats(Omega)
      sparse_m <- matrix_sparsity_stats(gamma, Omega)
      outer_trace_list[[m + 1]] <- data.frame(
        outer_iter = m,
        training_loss = loss_curr,
        delta_loss = loss_curr - loss_prev,
        relative_obj_change = rel_obj_change(loss_prev, loss_curr),
        oracle_gap_abs = gap_abs,
        oracle_gap_rel = gap_rel,
        local_norm = lam,
        step_size = alpha,
        line_search_halvings = as.integer(total_ls_halvings),
        line_search_success = ls_success,
        line_search_forced = line_search_forced,
        armijo_lhs = armijo_lhs_used,
        armijo_rhs = armijo_rhs_used,
        inner_iters = total_inner_iters_m,
        inner_converged = all_inner_converged_m,
        admm_tol_used = admm_tol_curr,
        direction_norm_fro = d_norm,
        refinement_triggered = refinement_triggered,
        refinement_rounds = refinement_rounds,
        subproblem_attempts = subproblem_attempts,
        stop_mode_hit = stop_mode_hit,
        min_eig = cond_m$min_eig,
        max_eig = cond_m$max_eig,
        kappa = cond_m$kappa,
        nnz_gamma_total = sparse_m$nnz_gamma_total,
        nnz_gamma_pen = sparse_m$nnz_gamma_pen,
        gamma_pen_sparsity = sparse_m$gamma_pen_sparsity,
        nnz_omega_offdiag_upper = sparse_m$nnz_omega_offdiag_upper,
        omega_offdiag_sparsity = sparse_m$omega_offdiag_sparsity,
        elapsed_sec = as.numeric(difftime(Sys.time(), t0, units = "secs")),
        stringsAsFactors = FALSE
      )
    }

    if (track_loss) {
      loss_hist[m + 1] <- loss_curr
      time_hist[m + 1] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    }

    rel_change_abs <- rel_obj_change(loss_prev, loss_curr)
    if (m == 1L || (pn_cfg$progress_every > 0L && (m %% pn_cfg$progress_every == 0L))) {
      cat(sprintf(
        "[PN outer] iter %d/%d | loss=%.6e | rel_change=%.3e | local_norm=%.3e | tol_PN_sub=%.1e | ls_ok=%s | inner=%d | attempts=%d | refine_rounds=%d | admm_tol=%.1e\n",
        m, max_iter, loss_curr, rel_change_abs, lam, tol,
        ifelse(ls_success, "TRUE", "FALSE"),
        total_inner_iters_m, subproblem_attempts, refinement_rounds, admm_tol_curr
      ))
      flush.console()
    }

    if (!ignore_stop && pn_step_failed) {
      cat(sprintf(
        "[PN stop] iter %d/%d | reason=step_failed | local_norm=%.3e | rel_change=%.3e | tol_PN_sub=%.1e\n",
        m, max_iter, lam, rel_change_abs, tol
      ))
      flush.console()
      break
    }
    if (!ignore_stop && converged) break
  }

  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (is.na(stop_reason)) {
    stop_reason <- if (isTRUE(ignore_stop)) "fixed iteration oracle run completed" else "max_iter reached"
  }
  out <- list(
    gamma = gamma,
    Omega = Omega,
    iters = m_last,
    converged = converged,
    stop_reason = stop_reason,
    elapsed_time_sec = elapsed_time_sec,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n,
    lambda_hist = lambda_hist[seq_len(max(m_last, 1L))],
    psd_state = pn_psd_state
  )
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m_last + 1)]
    out$time_hist <- time_hist[1:(m_last + 1)]
  }
  if (track_diagnostics) {
    out$outer_trace <- bind_rows_safe(outer_trace_list[seq_len(m_last + 1)])
    out$inner_trace <- bind_rows_safe(inner_trace_list[seq_len(max(m_last, 1L))])
    out$refinement_trace <- bind_rows_safe(refinement_trace_list[seq_len(max(refinement_trace_idx, 1L))])
    if (!is.null(out$outer_trace) && nrow(out$outer_trace) > 0) {
      out$outer_inner_map <- out$outer_trace[out$outer_trace$outer_iter > 0, c("outer_iter", "inner_iters", "inner_converged"), drop = FALSE]
    } else {
      out$outer_inner_map <- data.frame()
    }
  }
  out
}

## =========================================================
##  Lambda-path runners with optional oracle stopping
## =========================================================

run_pg_path <- function(data_list, ctrl, ref_path = NULL,
                        warm_starts = NULL,
                        oracle_vec = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                        cfg = SIM_CONFIG) {
  lambda_path <- data_list$lambda_path
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  use_shared_warm <- !is.null(warm_starts)
  if (use_shared_warm && length(warm_starts) != nrow(lambda_path)) {
    stop("warm_starts length mismatch")
  }
  results <- vector("list", nrow(lambda_path))

  for (i in seq_len(nrow(lambda_path))) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[PG path] step %d/%d\n", i, nrow(lambda_path)))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]
    if (use_shared_warm) {
      gamma_init_step <- warm_starts[[i]]$gamma
      Omega_init_step <- warm_starts[[i]]$Omega
      warm_state_step <- NULL
    } else {
      gamma_init_step <- gamma_init
      Omega_init_step <- Omega_init
      warm_state_step <- warm_state
      if (i == 1 && !is.null(ref_path) && length(ref_path) >= 1) {
        seed_fit <- ref_path[[1]]
        if (!is.null(seed_fit$gamma)) gamma_init_step <- seed_fit$gamma
        if (!is.null(seed_fit$Omega)) Omega_init_step <- seed_fit$Omega
        if (!is.null(seed_fit$psd_state)) warm_state_step <- list(psd_state = seed_fit$psd_state)
      }
    }
    
    oracle_value <- if (!is.null(oracle_vec)) oracle_vec[i] else NULL
    
    fit <- pg_sparse_mvreg(data_list$X, data_list$Y,
                           lambda_path$lambda_gamma[i],
                           lambda_path$lambda_Omega[i],
                           gamma_init = gamma_init_step,
                           Omega_init = Omega_init_step,
                           max_iter = ctrl$maxit, tol = ctrl$tol, L0 = 1,
                           track_loss = TRUE,
                           ctrl = ctrl_i, warm_state = warm_state_step,
                           oracle_value = oracle_value, gap_tol = gap_tol,
                           use_relative_gap = use_relative_gap,
                           cfg = cfg)
    
    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    results[[i]] <- fit
    if (!use_shared_warm) {
      gamma_init <- fit$gamma
      Omega_init <- fit$Omega
      warm_state <- list(psd_state = fit$psd_state)
    }
  }
  results
}

run_pg_path_to_pn_targets <- function(data_list, ctrl, pn_target_loss_vec,
                                      ref_path = NULL,
                                      warm_starts = NULL,
                                      target_eval_fns = NULL,
                                      cfg = SIM_CONFIG) {
  lambda_path <- data_list$lambda_path
  n_path <- nrow(lambda_path)
  if (length(pn_target_loss_vec) != n_path) {
    stop("pn_target_loss_vec length mismatch")
  }
  if (!is.null(target_eval_fns) && length(target_eval_fns) != n_path) {
    stop("target_eval_fns length mismatch")
  }
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  use_shared_warm <- !is.null(warm_starts)
  if (use_shared_warm && length(warm_starts) != n_path) {
    stop("warm_starts length mismatch")
  }
  results <- vector("list", n_path)

  for (i in seq_len(n_path)) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[PG-target path] step %d/%d\n", i, n_path))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]

    if (use_shared_warm) {
      gamma_init_step <- warm_starts[[i]]$gamma
      Omega_init_step <- warm_starts[[i]]$Omega
      warm_state_step <- NULL
    } else {
      gamma_init_step <- gamma_init
      Omega_init_step <- Omega_init
      warm_state_step <- warm_state
      if (i == 1 && !is.null(ref_path) && length(ref_path) >= 1) {
        seed_fit <- ref_path[[1]]
        if (!is.null(seed_fit$gamma)) gamma_init_step <- seed_fit$gamma
        if (!is.null(seed_fit$Omega)) Omega_init_step <- seed_fit$Omega
        if (!is.null(seed_fit$psd_state)) warm_state_step <- list(psd_state = seed_fit$psd_state)
      }
    }

    fit <- pg_sparse_mvreg_to_target(
      data_list$X, data_list$Y,
      lambda_path$lambda_gamma[i],
      lambda_path$lambda_Omega[i],
      target_loss = pn_target_loss_vec[i],
      gamma_init = gamma_init_step,
      Omega_init = Omega_init_step,
      max_iter = ctrl$maxit,
      L0 = ctrl$L0,
      track_loss = TRUE,
      ctrl = ctrl_i,
      warm_state = warm_state_step,
      target_eval_fn = if (is.null(target_eval_fns)) NULL else target_eval_fns[[i]],
      target_eps = if (!is.null(cfg$pg_target$target_eps)) cfg$pg_target$target_eps else 1e-12,
      cfg = cfg
    )

    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    results[[i]] <- fit

    if (!use_shared_warm) {
      gamma_init <- fit$gamma
      Omega_init <- fit$Omega
      warm_state <- list(psd_state = fit$psd_state)
    }
  }
  results
}

run_pn_path <- function(data_list, ctrl,
                        warm_starts = NULL,
                        oracle_vec = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                        track_diagnostics = FALSE,
                        cfg = SIM_CONFIG,
                        force_max_iter = NULL,
                        ignore_stop = FALSE) {
  lambda_path <- data_list$lambda_path
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  use_shared_warm <- !is.null(warm_starts)
  if (use_shared_warm && length(warm_starts) != nrow(lambda_path)) {
    stop("warm_starts length mismatch")
  }
  results <- vector("list", nrow(lambda_path))

  for (i in seq_len(nrow(lambda_path))) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[PN path] step %d/%d\n", i, nrow(lambda_path)))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]
    cat(sprintf(
      "[PN path_cfg] step=%d | lambda_gamma=%.6e | lambda_Omega=%.6e | stop_modes=%s | stop_logic=%s | tol_PN_sub=%.1e\n",
      i,
      ctrl_i$lambda$gamma,
      ctrl_i$lambda$Omega,
      paste(cfg$outer_pn$stop_modes, collapse = "|"),
      cfg$outer_pn$stop_logic,
      cfg$outer_pn$tol_PN_sub
    ))
    flush.console()
    if (use_shared_warm) {
      gamma_init_step <- warm_starts[[i]]$gamma
      Omega_init_step <- warm_starts[[i]]$Omega
      warm_state_step <- NULL
    } else {
      gamma_init_step <- gamma_init
      Omega_init_step <- Omega_init
      warm_state_step <- warm_state
    }
    oracle_value <- if (!is.null(oracle_vec)) oracle_vec[i] else NULL
    
    fit <- pn_sparse_mvreg(data_list$X, data_list$Y,
                           lambda_path$lambda_gamma[i],
                           lambda_path$lambda_Omega[i],
                           gamma_init = gamma_init_step,
                           Omega_init = Omega_init_step,
                           max_iter = ctrl$maxit, tol = ctrl$tol, track_loss = TRUE,
                           ctrl = ctrl_i, warm_state = warm_state_step,
                           oracle_value = oracle_value, gap_tol = gap_tol,
                           use_relative_gap = use_relative_gap,
                           track_diagnostics = track_diagnostics,
                           cfg = cfg,
                           force_max_iter = force_max_iter,
                           ignore_stop = ignore_stop)
    
    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    results[[i]] <- fit
    if (!use_shared_warm) {
      gamma_init <- fit$gamma
      Omega_init <- fit$Omega
      warm_state <- list(psd_state = fit$psd_state)
    }
  }
  results
}

## =========================================================
##  Centered/Profiled SCR solver and common estimator record
## =========================================================

offdiag_l1_abs <- function(M) {
  idx <- matrix(TRUE, nrow(M), ncol(M))
  diag(idx) <- FALSE
  sum(abs(M[idx]))
}

project_negative_semidefinite <- function(A) {
  ea <- eigen(symmetrize(A), symmetric = TRUE)
  V <- ea$vectors
  d <- pmin(ea$values, 0)
  symmetrize(V %*% diag(d, length(d)) %*% t(V))
}

make_estimator_record <- function(alpha_hat,
                                  beta_hat,
                                  beta_work_hat = NULL,
                                  beta_raw_hat = NULL,
                                  Omega_hat,
                                  Omega_support_hat = NULL,
                                  method,
                                  path_index,
                                  lambda_primary,
                                  lambda_omega,
                                  gamma_hat = NULL,
                                  gamma_raw_hat = NULL,
                                  D_x = NULL,
                                  predictor_preprocess_mode = NULL,
                                  sanitize_numeric_omega = TRUE,
                                  diagnostics = list()) {
  if (is.null(Omega_support_hat)) {
    Omega_support_hat <- Omega_hat
  }
  Omega_support_hat <- symmetrize(Omega_support_hat)
  if (any(!is.finite(Omega_support_hat))) {
    Omega_support_hat <- matrix(NA_real_, nrow(Omega_hat), ncol(Omega_hat))
  }
  if (isTRUE(sanitize_numeric_omega)) {
    Omega_hat <- sanitize_omega(Omega_hat)
  } else {
    Omega_hat <- symmetrize(Omega_hat)
    if (any(!is.finite(Omega_hat))) {
      Omega_hat <- matrix(NA_real_, nrow(Omega_support_hat), ncol(Omega_support_hat))
    }
  }
  if (is.null(gamma_hat)) {
    gamma_hat <- beta_hat %*% Omega_hat
  }
  if (is.null(beta_work_hat)) {
    beta_work_hat <- beta_hat
  }
  if (is.null(beta_raw_hat)) {
    beta_raw_hat <- beta_hat
  }
  if (is.null(gamma_raw_hat)) {
    gamma_raw_hat <- gamma_hat
  }
  out <- list(
    method = method,
    path_index = path_index,
    lambda_primary = lambda_primary,
    lambda_omega = lambda_omega,
    alpha_hat = matrix(as.numeric(alpha_hat), nrow = 1L),
    beta_hat = beta_hat,
    beta_work_hat = beta_work_hat,
    beta_raw_hat = beta_raw_hat,
    gamma_hat = gamma_hat,
    gamma_raw_hat = gamma_raw_hat,
    Omega_hat = Omega_hat,
    Omega_support_hat = Omega_support_hat,
    D_x = D_x,
    predictor_preprocess_mode = predictor_preprocess_mode
  )
  if (length(diagnostics) > 0L) {
    out <- c(out, diagnostics)
  }
  out
}

extract_support_omega <- function(estimator) {
  if (!is.null(estimator$Omega_support_hat)) {
    return(symmetrize(estimator$Omega_support_hat))
  }
  symmetrize(estimator$Omega_hat)
}

estimator_gamma0 <- function(estimator) {
  matrix(as.numeric(estimator$alpha_hat %*% sanitize_omega(estimator$Omega_hat)), nrow = 1L)
}

resolve_preprocess_mode <- function(mode) {
  raw_mode <- if (is.null(mode) || length(mode) == 0L || !nzchar(mode[1])) "center_only" else mode[1]
  if (identical(raw_mode, "scale_only")) {
    return("scale_only")
  }
  match.arg(raw_mode, c("center_only", "center_and_scale"))
}

resolve_D_x_matrix <- function(D_x, p, mode = "center_only") {
  mode <- resolve_preprocess_mode(mode)
  if (is.null(D_x)) {
    return(diag(p))
  }
  D_mat <- as.matrix(D_x)
  if (!all(dim(D_mat) == c(p, p))) {
    stop(sprintf("D_x must be %d x %d.", p, p), call. = FALSE)
  }
  if (any(!is.finite(D_mat))) {
    stop("D_x must contain only finite values.", call. = FALSE)
  }
  diag_vals <- diag(D_mat)
  diag_vals[!is.finite(diag_vals) | abs(diag_vals) <= 1e-12] <- 1
  diag(diag_vals, p)
}

compute_training_preprocess <- function(X_raw_train,
                                        Y_raw_train,
                                        predictor_preprocess_mode = c("center_only", "center_and_scale", "scale_only")) {
  mode <- resolve_preprocess_mode(predictor_preprocess_mode)
  X_mat <- as.matrix(X_raw_train)
  Y_mat <- as.matrix(Y_raw_train)
  if (nrow(X_mat) != nrow(Y_mat)) {
    stop("X_raw_train and Y_raw_train must have the same number of rows.", call. = FALSE)
  }
  if (nrow(X_mat) < 1L) {
    stop("Training split must have at least one row.", call. = FALSE)
  }
  if (any(!is.finite(X_mat)) || any(!is.finite(Y_mat))) {
    stop("Training split must contain only finite values.", call. = FALSE)
  }

  p <- ncol(X_mat)
  x_bar <- matrix(colMeans(X_mat), nrow = 1L)
  y_bar <- matrix(colMeans(Y_mat), nrow = 1L)
  X_centered <- sweep(X_mat, 2L, as.numeric(x_bar), FUN = "-")
  Y_centered <- sweep(Y_mat, 2L, as.numeric(y_bar), FUN = "-")

  if (identical(mode, "center_and_scale") || identical(mode, "scale_only")) {
    scale_vec <- apply(X_centered, 2L, stats::sd)
    scale_vec[!is.finite(scale_vec) | abs(scale_vec) <= 1e-12] <- 1
  } else {
    scale_vec <- rep(1, p)
  }
  D_x <- diag(scale_vec, p)
  X_work <- sweep(X_centered, 2L, scale_vec, FUN = "/")

  list(
    predictor_preprocess_mode = mode,
    x_bar = x_bar,
    y_bar = y_bar,
    D_x = D_x,
    D_x_inv = diag(1 / scale_vec, p),
    x_scale_train = matrix(scale_vec, nrow = 1L),
    X_work = X_work,
    Y_work = Y_centered
  )
}

attach_training_preprocess <- function(split_data,
                                       predictor_preprocess_mode = c("center_only", "center_and_scale", "scale_only")) {
  mode <- resolve_preprocess_mode(predictor_preprocess_mode)
  prep <- compute_training_preprocess(split_data$X_raw, split_data$Y_raw, mode)
  split_data$Xc <- prep$X_work
  split_data$Yc <- prep$Y_work
  split_data$X_aug <- cbind(1, prep$X_work)
  split_data$Y <- split_data$Y_raw
  split_data$x_bar <- prep$x_bar
  split_data$y_bar <- prep$y_bar
  split_data$D_x <- prep$D_x
  split_data$D_x_inv <- prep$D_x_inv
  split_data$x_scale_train <- prep$x_scale_train
  split_data$predictor_preprocess_mode <- prep$predictor_preprocess_mode
  split_data
}

recover_centered_raw_coefficients <- function(gamma_hat, Omega_hat, x_bar_train, y_bar_train, D_x = NULL,
                                              predictor_preprocess_mode = "center_only") {
  Omega_num <- sanitize_omega(Omega_hat)
  gamma_work_hat <- as.matrix(gamma_hat)
  D_x_mat <- resolve_D_x_matrix(D_x, nrow(gamma_work_hat), mode = predictor_preprocess_mode)
  D_x_inv <- diag(1 / diag(D_x_mat), nrow(D_x_mat))
  beta_work_hat <- gamma_work_hat %*% safe_inv_psd(Omega_num)
  beta_raw_hat <- D_x_inv %*% beta_work_hat
  gamma_raw_hat <- D_x_inv %*% gamma_work_hat
  alpha_hat <- .coerce_row_matrix(y_bar_train, name = "y_bar_train") -
    .coerce_row_matrix(x_bar_train, name = "x_bar_train") %*% beta_raw_hat
  list(
    alpha_hat = alpha_hat,
    beta_work_hat = beta_work_hat,
    beta_raw_hat = beta_raw_hat,
    gamma_raw_hat = gamma_raw_hat,
    Omega_hat = Omega_num,
    D_x = D_x_mat,
    predictor_preprocess_mode = resolve_preprocess_mode(predictor_preprocess_mode)
  )
}

omega_support_is_sparse <- function(Omega_hat, support_thresh = 1e-8) {
  O <- symmetrize(as.matrix(Omega_hat))
  if (nrow(O) <= 1L) {
    return(TRUE)
  }
  idx <- upper.tri(O)
  nnz <- sum(abs(O[idx]) > support_thresh, na.rm = TRUE)
  nnz < sum(idx)
}

sparsify_omega_support_matrix <- function(Omega_hat, support_thresh = 1e-8) {
  O <- symmetrize(as.matrix(Omega_hat))
  q <- nrow(O)
  if (q <= 1L) {
    return(O)
  }
  diag_vals <- diag(O)
  idx <- upper.tri(O)
  edge_pairs <- which(idx, arr.ind = TRUE)
  abs_vals <- abs(O[idx])
  keep_idx <- abs_vals > support_thresh
  if (all(keep_idx, na.rm = TRUE)) {
    ord <- order(abs_vals, na.last = NA)
    for (pos in ord) {
      i <- edge_pairs[pos, 1]
      j <- edge_pairs[pos, 2]
      O[i, j] <- 0
      O[j, i] <- 0
      diag(O) <- diag_vals
      if (omega_support_is_sparse(O, support_thresh = support_thresh)) {
        return(O)
      }
    }
  } else {
    if (any(!keep_idx)) {
      drop_pairs <- edge_pairs[!keep_idx, , drop = FALSE]
      for (r in seq_len(nrow(drop_pairs))) {
        i <- drop_pairs[r, 1]
        j <- drop_pairs[r, 2]
        O[i, j] <- 0
        O[j, i] <- 0
      }
    }
    diag(O) <- diag_vals
    if (omega_support_is_sparse(O, support_thresh = support_thresh)) {
      return(O)
    }
  }

  if (nrow(edge_pairs) > 0L) {
    abs_vals <- abs(O[idx])
    ord <- order(abs_vals, na.last = NA)
    for (pos in ord) {
      i <- edge_pairs[pos, 1]
      j <- edge_pairs[pos, 2]
      O[i, j] <- 0
      O[j, i] <- 0
      diag(O) <- diag_vals
      if (omega_support_is_sparse(O, support_thresh = support_thresh)) {
        break
      }
    }
  }
  O
}

apply_centered_sparse_omega_support_correction <- function(fit,
                                                           lambda_Omega,
                                                           algorithm = c("pn", "pg"),
                                                           support_thresh = 1e-8,
                                                           retry_cfg_omega_admm = NULL,
                                                           retry_label = "legacy_retry") {
  algorithm <- match.arg(algorithm)
  support_before <- if (!is.null(fit$Omega_support)) fit$Omega_support else fit$Omega
  fit$sparse_omega_dense_before <- !omega_support_is_sparse(support_before, support_thresh = support_thresh)
  fit$sparse_omega_retry_applied <- FALSE
  fit$sparse_omega_support_thresholded <- FALSE
  fit$sparse_omega_correction_applied <- FALSE

  if (!isTRUE(fit$sparse_omega_dense_before)) {
    fit$Omega_support <- symmetrize(support_before)
    fit$sparse_omega_dense_after <- FALSE
    return(fit)
  }

  if (!is.null(retry_cfg_omega_admm)) {
    fit <- apply_centered_post_stop_omega_update(
      fit = fit,
      lambda_Omega = lambda_Omega,
      mode = if (identical(algorithm, "pn")) "pn_stop" else "pg_stop",
      cfg_omega_admm = retry_cfg_omega_admm,
      precise_label = retry_label
    )
    fit$sparse_omega_retry_applied <- TRUE
    support_after_retry <- if (!is.null(fit$Omega_support)) fit$Omega_support else fit$Omega
    if (omega_support_is_sparse(support_after_retry, support_thresh = support_thresh)) {
      fit$Omega_support <- symmetrize(support_after_retry)
      fit$sparse_omega_dense_after <- FALSE
      fit$sparse_omega_correction_applied <- TRUE
      return(fit)
    }
  }

  support_sparse <- sparsify_omega_support_matrix(
    if (!is.null(fit$Omega_support)) fit$Omega_support else fit$Omega,
    support_thresh = support_thresh
  )
  fit$Omega_support <- support_sparse
  fit$sparse_omega_support_thresholded <- TRUE
  fit$sparse_omega_correction_applied <- TRUE
  fit$sparse_omega_dense_after <- !omega_support_is_sparse(support_sparse, support_thresh = support_thresh)
  fit$final_omega_support_min_eig <- matrix_condition_stats(support_sparse)$min_eig
  fit$final_omega_support_is_pd <- isTRUE(is_pd_by_chol_rank(support_sparse))
  fit
}

delta_psd_ok <- function(Omega_hat, delta = 0, tol = 1e-10) {
  O <- symmetrize(as.matrix(Omega_hat))
  if (nrow(O) == 0L || any(!is.finite(O))) {
    return(FALSE)
  }
  min_eig <- tryCatch(
    min(eigen(O, symmetric = TRUE, only.values = TRUE)$values),
    error = function(e) NA_real_
  )
  is.finite(min_eig) && (min_eig >= delta - tol)
}

extract_centered_omega_prox_state <- function(fit) {
  if (!is.null(fit$pg_psd_state) && !is.null(fit$pg_psd_state$Omega)) {
    return(fit$pg_psd_state)
  }
  if (!is.null(fit$psd_state) && !is.null(fit$psd_state$Omega)) {
    return(fit$psd_state)
  }
  if (!is.null(fit$psd_state) && !is.null(fit$psd_state$psd_state) && !is.null(fit$psd_state$psd_state$Omega)) {
    return(fit$psd_state$psd_state)
  }
  NULL
}

mark_centered_psd_mode_output <- function(fit, delta = 0) {
  fit$Omega <- symmetrize(fit$Omega)
  fit$Omega_support <- fit$Omega
  fit$condition_stats <- matrix_condition_stats(fit$Omega)
  fit$omega_output_mode <- "psd"
  fit$omega_delta <- delta
  fit$omega_delta_psd_ok <- delta_psd_ok(fit$Omega, delta = delta)
  fit$sparse_mode_applied <- FALSE
  fit$sparse_mode_iters <- NA_real_
  fit$sparse_mode_final_min_eig <- NA_real_
  fit$sparse_mode_delta_psd_ok <- NA
  fit$sparse_mode_returned_soft_threshold <- FALSE
  fit
}

build_centered_sparse_mode_pg_inputs <- function(fit, lambda_Omega, solver_cfg) {
  Oinv <- tryCatch(safe_inv_psd(fit$Omega), error = function(e) NULL)
  if (is.null(Oinv)) {
    return(NULL)
  }
  prox_state <- extract_centered_omega_prox_state(fit)
  L_use <- if (!is.null(fit$last_pg_L) && is.finite(fit$last_pg_L) && fit$last_pg_L > 0) {
    fit$last_pg_L
  } else if (!is.null(solver_cfg$outer_pg$L0) && is.finite(solver_cfg$outer_pg$L0) && solver_cfg$outer_pg$L0 > 0) {
    solver_cfg$outer_pg$L0
  } else {
    1
  }
  Go <- grad_Omega(
    fit$gamma,
    fit$Omega,
    fit$Sxx,
    fit$Sxy,
    fit$Syy,
    Oinv = Oinv,
    beta = fit$gamma %*% Oinv
  )
  list(
    V = symmetrize(fit$Omega - Go / L_use),
    tau = lambda_Omega / L_use,
    Omega_init = if (!is.null(prox_state$Omega)) prox_state$Omega else fit$Omega,
    A_init = if (!is.null(prox_state$A)) prox_state$A else NULL,
    L_use = L_use
  )
}

apply_centered_sparse_mode_omega_update <- function(fit,
                                                    lambda_Omega,
                                                    solver_cfg,
                                                    sparse_mode_max_iter = 1000L,
                                                    precise_label = "sparse_mode_pg") {
  inputs <- build_centered_sparse_mode_pg_inputs(fit, lambda_Omega, solver_cfg)
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pg$eig_floor)) solver_cfg$omega_prox_admm_pg$eig_floor else 0
  if (is.null(inputs)) {
    fit$omega_output_mode <- "sparse"
    fit$omega_delta <- delta
    fit$omega_delta_psd_ok <- FALSE
    fit$sparse_mode_applied <- FALSE
    fit$sparse_mode_iters <- NA_real_
    fit$sparse_mode_final_min_eig <- NA_real_
    fit$sparse_mode_delta_psd_ok <- FALSE
    fit$sparse_mode_returned_soft_threshold <- TRUE
    return(fit)
  }

  accurate_cfg <- solver_cfg$omega_prox_admm_pg
  accurate_cfg$max_iter <- as.integer(max(sparse_mode_max_iter, accurate_cfg$max_iter, 1L))
  accurate_cfg$skip_fastpath_certificate <- FALSE
  if (is.null(accurate_cfg$tol_Omega_ADMM) || !is.finite(accurate_cfg$tol_Omega_ADMM)) {
    accurate_cfg$tol_Omega_ADMM <- 1e-6
  }
  sparse_candidate_psd <- centered_prox_psd_offdiag_l1(
    inputs$V,
    tau = inputs$tau,
    cfg_omega_admm = accurate_cfg,
    Omega_init = inputs$Omega_init,
    A_init = inputs$A_init
  )
  prox_state <- attr(sparse_candidate_psd, "state")
  sparse_candidate <- if (!is.null(prox_state$sparse_Omega)) prox_state$sparse_Omega else sparse_candidate_psd
  sparse_candidate <- symmetrize(sparse_candidate)
  sparse_stats <- matrix_condition_stats(sparse_candidate)
  sparse_ok <- delta_psd_ok(sparse_candidate, delta = delta)

  fit$Omega <- sparse_candidate
  fit$Omega_support <- sparse_candidate
  fit$condition_stats <- sparse_stats
  fit$omega_output_mode <- "sparse"
  fit$omega_delta <- delta
  fit$omega_delta_psd_ok <- sparse_ok
  fit$sparse_mode_applied <- TRUE
  fit$sparse_mode_iters <- if (!is.null(prox_state$iters)) prox_state$iters else accurate_cfg$max_iter
  fit$sparse_mode_final_min_eig <- sparse_stats$min_eig
  fit$sparse_mode_delta_psd_ok <- sparse_ok
  fit$sparse_mode_returned_soft_threshold <- TRUE
  fit$final_omega_update_mode <- "sparse_mode_pg"
  fit$final_omega_update_label <- precise_label
  fit$final_omega_update_applied <- TRUE
  fit$final_omega_update_iters <- fit$sparse_mode_iters
  fit$final_omega_update_converged <- if (!is.null(prox_state$converged)) prox_state$converged else NA
  fit$final_omega_support_min_eig <- sparse_stats$min_eig
  fit$final_omega_support_is_pd <- sparse_ok
  fit
}

conditional_mean_matrix_estimator <- function(estimator, X_raw, Y_context) {
  n <- nrow(X_raw)
  q <- ncol(Y_context)
  beta_use <- if (!is.null(estimator$beta_raw_hat)) estimator$beta_raw_hat else estimator$beta_hat
  gamma_use <- if (!is.null(estimator$gamma_raw_hat)) estimator$gamma_raw_hat else estimator$gamma_hat
  if (any(!is.finite(estimator$alpha_hat)) ||
      any(!is.finite(beta_use)) ||
      any(!is.finite(gamma_use)) ||
      any(!is.finite(estimator$Omega_hat))) {
    return(matrix(NA_real_, nrow = n, ncol = q))
  }

  Omega_hat <- sanitize_omega(estimator$Omega_hat)
  gamma0_hat <- estimator_gamma0(estimator)
  eta <- matrix(1, n, 1) %*% gamma0_hat + X_raw %*% gamma_use
  mu <- matrix(NA_real_, nrow = n, ncol = q)

  for (j in seq_len(q)) {
    den <- Omega_hat[j, j]
    if (!is.finite(den) || den <= 1e-12) den <- 1e-8
    if (q == 1L) {
      mu[, j] <- eta[, j] / den
    } else {
      omega_row <- matrix(Omega_hat[j, -j, drop = TRUE], ncol = 1)
      adj <- Y_context[, -j, drop = FALSE] %*% omega_row
      mu[, j] <- (eta[, j] - as.numeric(adj)) / den
    }
  }
  mu
}

mean_response_matrix_estimator <- function(estimator, X_raw) {
  n <- nrow(X_raw)
  beta_use <- if (!is.null(estimator$beta_raw_hat)) estimator$beta_raw_hat else estimator$beta_hat
  if (any(!is.finite(estimator$alpha_hat)) || any(!is.finite(beta_use))) {
    return(matrix(NA_real_, nrow = n, ncol = ncol(beta_use)))
  }
  matrix(1, n, 1) %*% estimator$alpha_hat + X_raw %*% beta_use
}

support_ratio_metrics_centered <- function(gamma_hat, Omega_hat, support_thresh = 1e-8) {
  gamma_total <- length(gamma_hat)
  gamma_nnz <- sum(abs(gamma_hat) > support_thresh, na.rm = TRUE)
  gamma_ratio <- if (gamma_total > 0) gamma_nnz / gamma_total else NA_real_

  O <- symmetrize(Omega_hat)
  idx <- upper.tri(O, diag = FALSE)
  omega_total <- sum(idx)
  omega_nnz <- sum(abs(O[idx]) > support_thresh, na.rm = TRUE)
  omega_ratio <- if (omega_total > 0) omega_nnz / omega_total else NA_real_

  list(
    gamma_nonzero_ratio = gamma_ratio,
    omega_nonzero_ratio = omega_ratio
  )
}

profiled_penalty_obj <- function(gamma, Omega, lambda_gamma, lambda_Omega, lambda_Omega_diag = 0) {
  lambda_gamma * sum(abs(gamma)) +
    lambda_Omega * (sum(abs(Omega)) - sum(abs(diag(Omega)))) +
    lambda_Omega_diag * sum(abs(diag(Omega)))
}

profiled_smooth_obj <- function(gamma, Omega, Sxx, Sxy, Syy, Oinv = NULL, beta = NULL) {
  smooth_obj(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv, beta = beta)
}

profiled_loss_fn <- function(gamma, Omega, Sxx, Sxy, Syy, n,
                             lambda_gamma, lambda_Omega, lambda_Omega_diag = 0,
                             Oinv = NULL, beta = NULL) {
  profiled_smooth_obj(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv, beta = beta) +
    profiled_penalty_obj(gamma, Omega, lambda_gamma, lambda_Omega,
                         lambda_Omega_diag = lambda_Omega_diag)
}

profiled_metrics_from_estimator <- function(estimator,
                                            Sxx, Sxy, Syy, n,
                                            lambda_gamma, lambda_Omega) {
  Omega_hat <- sanitize_omega(estimator$Omega_hat)
  Oinv_hat <- safe_inv_psd(Omega_hat)
  gamma_hat <- estimator$gamma_hat
  list(
    smooth_loss_profiled = profiled_smooth_obj(gamma_hat, Omega_hat, Sxx, Sxy, Syy, Oinv = Oinv_hat),
    penalized_objective_profiled = profiled_loss_fn(
      gamma_hat, Omega_hat, Sxx, Sxy, Syy, n,
      lambda_gamma, lambda_Omega, Oinv = Oinv_hat
    )
  )
}

.coerce_row_matrix <- function(x, expected_ncol = NULL, name = "input") {
  x_mat <- as.matrix(x)
  if (length(dim(x_mat)) != 2L) {
    stop(sprintf("%s must be coercible to a matrix.", name), call. = FALSE)
  }
  if (nrow(x_mat) != 1L) {
    stop(sprintf("%s must be a row vector or 1 x q matrix.", name), call. = FALSE)
  }
  if (!is.null(expected_ncol) && ncol(x_mat) != expected_ncol) {
    stop(sprintf("%s must have %d columns.", name, expected_ncol), call. = FALSE)
  }
  if (any(!is.finite(x_mat))) {
    stop(sprintf("%s must contain only finite values.", name), call. = FALSE)
  }
  x_mat
}

.check_raw_gaussian_core_inputs <- function(alpha, gamma, Omega) {
  gamma_mat <- as.matrix(gamma)
  if (length(dim(gamma_mat)) != 2L || any(dim(gamma_mat) < 1L)) {
    stop("gamma must be a non-empty matrix.", call. = FALSE)
  }
  if (any(!is.finite(gamma_mat))) {
    stop("gamma must contain only finite values.", call. = FALSE)
  }

  q <- ncol(gamma_mat)
  p <- nrow(gamma_mat)
  alpha_row <- .coerce_row_matrix(alpha, expected_ncol = q, name = "alpha")
  Omega_sym <- symmetrize(as.matrix(Omega))
  if (!all(dim(Omega_sym) == c(q, q))) {
    stop("Omega must be a square matrix with ncol(gamma) rows and columns.", call. = FALSE)
  }
  if (any(!is.finite(Omega_sym))) {
    stop("Omega must contain only finite values.", call. = FALSE)
  }

  list(alpha = alpha_row, gamma = gamma_mat, Omega = Omega_sym, p = p, q = q)
}

compute_centered_split_moments <- function(X_raw, Y_raw) {
  X_mat <- as.matrix(X_raw)
  Y_mat <- as.matrix(Y_raw)

  if (length(dim(X_mat)) != 2L || length(dim(Y_mat)) != 2L) {
    stop("X_raw and Y_raw must both be matrices.", call. = FALSE)
  }
  if (nrow(X_mat) != nrow(Y_mat)) {
    stop("X_raw and Y_raw must have the same number of rows.", call. = FALSE)
  }
  if (nrow(X_mat) < 1L) {
    stop("X_raw and Y_raw must have at least one row.", call. = FALSE)
  }
  if (any(!is.finite(X_mat)) || any(!is.finite(Y_mat))) {
    stop("X_raw and Y_raw must contain only finite values.", call. = FALSE)
  }

  n <- nrow(X_mat)
  x_bar <- matrix(colMeans(X_mat), nrow = 1L)
  y_bar <- matrix(colMeans(Y_mat), nrow = 1L)
  X_ctr <- sweep(X_mat, 2L, as.numeric(x_bar), FUN = "-")
  Y_ctr <- sweep(Y_mat, 2L, as.numeric(y_bar), FUN = "-")

  list(
    x_bar = x_bar,
    y_bar = y_bar,
    X_ctr = X_ctr,
    Y_ctr = Y_ctr,
    Sxx_ctr = crossprod(X_ctr) / n,
    Sxy_ctr = crossprod(X_ctr, Y_ctr) / n,
    Syy_ctr = crossprod(Y_ctr) / n,
    n = n
  )
}

raw_gaussian_loss_alpha_gamma_omega <- function(alpha, gamma, Omega, X_raw, Y_raw) {
  core <- .check_raw_gaussian_core_inputs(alpha, gamma, Omega)
  X_mat <- as.matrix(X_raw)
  Y_mat <- as.matrix(Y_raw)

  if (nrow(X_mat) != nrow(Y_mat)) {
    stop("X_raw and Y_raw must have the same number of rows.", call. = FALSE)
  }
  if (ncol(X_mat) != core$p) {
    stop("X_raw must have nrow(gamma) columns.", call. = FALSE)
  }
  if (ncol(Y_mat) != core$q) {
    stop("Y_raw must have ncol(gamma) columns.", call. = FALSE)
  }
  if (any(!is.finite(X_mat)) || any(!is.finite(Y_mat))) {
    stop("X_raw and Y_raw must contain only finite values.", call. = FALSE)
  }

  n <- nrow(X_mat)
  Oinv <- safe_inv_psd(core$Omega)
  gamma0 <- core$alpha %*% core$Omega
  eta <- matrix(1, n, 1L) %*% gamma0 + X_mat %*% core$gamma

  term_y <- sum(Y_mat * (Y_mat %*% core$Omega))
  term_cross <- -2 * sum(Y_mat * eta)
  term_eta <- sum(eta * (eta %*% Oinv))

  -safe_logdet_spd(core$Omega) + (term_y + term_cross + term_eta) / n
}

raw_gaussian_loss_centered_moments <- function(alpha, gamma, Omega,
                                               x_bar, y_bar,
                                               Sxx_ctr, Sxy_ctr, Syy_ctr) {
  core <- .check_raw_gaussian_core_inputs(alpha, gamma, Omega)
  x_bar_row <- .coerce_row_matrix(x_bar, expected_ncol = core$p, name = "x_bar")
  y_bar_row <- .coerce_row_matrix(y_bar, expected_ncol = core$q, name = "y_bar")
  Sxx_mat <- as.matrix(Sxx_ctr)
  Sxy_mat <- as.matrix(Sxy_ctr)
  Syy_mat <- as.matrix(Syy_ctr)

  if (!all(dim(Sxx_mat) == c(core$p, core$p))) {
    stop("Sxx_ctr must be p x p with p = nrow(gamma).", call. = FALSE)
  }
  if (!all(dim(Sxy_mat) == c(core$p, core$q))) {
    stop("Sxy_ctr must be p x q with p = nrow(gamma) and q = ncol(gamma).", call. = FALSE)
  }
  if (!all(dim(Syy_mat) == c(core$q, core$q))) {
    stop("Syy_ctr must be q x q with q = ncol(gamma).", call. = FALSE)
  }
  if (any(!is.finite(Sxx_mat)) || any(!is.finite(Sxy_mat)) || any(!is.finite(Syy_mat))) {
    stop("Centered moment matrices must contain only finite values.", call. = FALSE)
  }

  Oinv <- safe_inv_psd(core$Omega)
  mean_resid <- y_bar_row - core$alpha - x_bar_row %*% core$gamma %*% Oinv
  centered_part <- smooth_obj(core$gamma, core$Omega, Sxx_mat, Sxy_mat, Syy_mat, Oinv = Oinv)

  centered_part + sum((mean_resid %*% core$Omega) * mean_resid)
}

raw_gaussian_loss_from_estimator <- function(estimator, X_raw, Y_raw,
                                             method = c("direct", "centered_moments")) {
  method <- match.arg(method)
  required_fields <- c("alpha_hat", "gamma_hat", "Omega_hat")
  missing_fields <- required_fields[!required_fields %in% names(estimator)]
  if (length(missing_fields) > 0L) {
    stop(sprintf("Estimator is missing fields: %s", paste(missing_fields, collapse = ", ")), call. = FALSE)
  }

  alpha_hat <- .coerce_row_matrix(estimator$alpha_hat, name = "estimator$alpha_hat")
  gamma_hat <- if (!is.null(estimator$gamma_raw_hat)) as.matrix(estimator$gamma_raw_hat) else as.matrix(estimator$gamma_hat)
  Omega_hat <- sanitize_omega(estimator$Omega_hat)
  if (any(!is.finite(gamma_hat))) {
    stop("estimator$gamma_hat must contain only finite values.", call. = FALSE)
  }
  if (any(!is.finite(Omega_hat))) {
    stop("estimator$Omega_hat must contain only finite values.", call. = FALSE)
  }

  if (identical(method, "direct")) {
    return(raw_gaussian_loss_alpha_gamma_omega(alpha_hat, gamma_hat, Omega_hat, X_raw, Y_raw))
  }

  moms <- compute_centered_split_moments(X_raw, Y_raw)
  raw_gaussian_loss_centered_moments(
    alpha = alpha_hat,
    gamma = gamma_hat,
    Omega = Omega_hat,
    x_bar = moms$x_bar,
    y_bar = moms$y_bar,
    Sxx_ctr = moms$Sxx_ctr,
    Sxy_ctr = moms$Sxy_ctr,
    Syy_ctr = moms$Syy_ctr
  )
}

make_truth_record <- function(alpha_true, beta_true, Omega_true) {
  make_estimator_record(
    alpha_hat = alpha_true,
    beta_hat = beta_true,
    Omega_hat = Omega_true,
    Omega_support_hat = Omega_true,
    gamma_hat = beta_true %*% Omega_true,
    method = "Truth",
    path_index = 0L,
    lambda_primary = NA_real_,
    lambda_omega = NA_real_
  )
}

convert_legacy_fit_to_estimator <- function(fit, x_bar) {
  Omega_hat <- sanitize_omega(fit$Omega)
  Oinv_hat <- safe_inv_psd(Omega_hat)
  beta_aug_hat <- fit$gamma %*% Oinv_hat
  alpha_centered <- beta_aug_hat[1, , drop = FALSE]
  beta_hat <- beta_aug_hat[-1, , drop = FALSE]
  alpha_raw <- alpha_centered - x_bar %*% beta_hat
  pn_inner_total <- if (!is.null(fit$outer_trace) && nrow(fit$outer_trace) > 0 &&
                        "inner_iters" %in% names(fit$outer_trace)) {
    sum(fit$outer_trace$inner_iters, na.rm = TRUE)
  } else if (!is.null(fit$inner_iters) && is.finite(fit$inner_iters)) {
    fit$inner_iters
  } else {
    NA_real_
  }
  omega_inner_total <- if (!is.null(fit$inner_trace) && nrow(fit$inner_trace) > 0 &&
                           "omega_admm_iters" %in% names(fit$inner_trace)) {
    sum(fit$inner_trace$omega_admm_iters, na.rm = TRUE)
  } else if (!is.null(fit$omega_prox_admm_iters_total) && is.finite(fit$omega_prox_admm_iters_total)) {
    fit$omega_prox_admm_iters_total
  } else {
    NA_real_
  }
  diagnostics <- list(
    converged = fit$converged,
    stop_reason = fit$stop_reason,
    elapsed_time_sec = fit$elapsed_time_sec,
    outer_iters = fit$iters,
    pn_inner_admm_iters_total = pn_inner_total,
    omega_prox_admm_iters_total = omega_inner_total,
    target_reached = if (!is.null(fit$target_reached)) fit$target_reached else NA,
    target_loss_ref = if (!is.null(fit$target_loss_ref)) fit$target_loss_ref else NA_real_,
    target_eps = if (!is.null(fit$target_eps)) fit$target_eps else NA_real_,
    target_metric_value = if (!is.null(fit$target_metric_value)) fit$target_metric_value else NA_real_,
    final_omega_update_mode = if (!is.null(fit$final_omega_update_mode)) fit$final_omega_update_mode else NA_character_,
    final_omega_update_label = if (!is.null(fit$final_omega_update_label)) fit$final_omega_update_label else NA_character_,
    final_omega_update_applied = if (!is.null(fit$final_omega_update_applied)) fit$final_omega_update_applied else NA,
    final_omega_update_iters = if (!is.null(fit$final_omega_update_iters)) fit$final_omega_update_iters else NA_real_,
    final_omega_update_converged = if (!is.null(fit$final_omega_update_converged)) fit$final_omega_update_converged else NA,
    final_omega_support_min_eig = if (!is.null(fit$final_omega_support_min_eig)) fit$final_omega_support_min_eig else NA_real_,
    final_omega_support_is_pd = if (!is.null(fit$final_omega_support_is_pd)) fit$final_omega_support_is_pd else NA,
    sparse_omega_dense_before = if (!is.null(fit$sparse_omega_dense_before)) fit$sparse_omega_dense_before else NA,
    sparse_omega_dense_after = if (!is.null(fit$sparse_omega_dense_after)) fit$sparse_omega_dense_after else NA,
    sparse_omega_retry_applied = if (!is.null(fit$sparse_omega_retry_applied)) fit$sparse_omega_retry_applied else NA,
    sparse_omega_support_thresholded = if (!is.null(fit$sparse_omega_support_thresholded)) fit$sparse_omega_support_thresholded else NA,
    sparse_omega_correction_applied = if (!is.null(fit$sparse_omega_correction_applied)) fit$sparse_omega_correction_applied else NA,
    final_pn_cleanup_applied = if (!is.null(fit$pn_full_cleanup_applied)) fit$pn_full_cleanup_applied else NA,
    final_pn_cleanup_accepted = if (!is.null(fit$pn_full_cleanup_accepted)) fit$pn_full_cleanup_accepted else NA,
    final_pn_cleanup_inner_iters = if (!is.null(fit$pn_full_cleanup_inner_iters)) fit$pn_full_cleanup_inner_iters else NA_real_,
    final_pn_cleanup_omega_iters = if (!is.null(fit$pn_full_cleanup_omega_iters)) fit$pn_full_cleanup_omega_iters else NA_real_,
    final_pn_cleanup_loss_delta = if (!is.null(fit$pn_full_cleanup_loss_delta)) fit$pn_full_cleanup_loss_delta else NA_real_,
    pn_pg_pn_accept_count = if (!is.null(fit$pn_pg_pn_accept_count)) fit$pn_pg_pn_accept_count else NA_real_,
    pn_pg_pg_accept_count = if (!is.null(fit$pn_pg_pg_accept_count)) fit$pn_pg_pg_accept_count else NA_real_,
    pn_pg_pn_fail_count = if (!is.null(fit$pn_pg_pn_fail_count)) fit$pn_pg_pn_fail_count else NA_real_,
    pn_pg_pg_fail_count = if (!is.null(fit$pn_pg_pg_fail_count)) fit$pn_pg_pg_fail_count else NA_real_,
    pn_pg_backtrack_stalls = if (!is.null(fit$pn_pg_backtrack_stalls)) fit$pn_pg_backtrack_stalls else NA_real_,
    pn_pg_last_step_mode = if (!is.null(fit$pn_pg_last_step_mode)) fit$pn_pg_last_step_mode else NA_character_
  )
  make_estimator_record(
    alpha_hat = alpha_raw,
    beta_hat = beta_hat,
    Omega_hat = Omega_hat,
    Omega_support_hat = if (!is.null(fit$Omega_support)) fit$Omega_support else fit$Omega,
    gamma_hat = fit$gamma[-1, , drop = FALSE],
    method = fit$method,
    path_index = fit$path_index,
    lambda_primary = fit$lambda_gamma,
    lambda_omega = fit$lambda_Omega,
    diagnostics = diagnostics
  )
}

convert_centered_fit_to_estimator <- function(fit, x_bar, y_bar, D_x = NULL, predictor_preprocess_mode = "center_only") {
  recovered <- recover_centered_raw_coefficients(
    gamma_hat = fit$gamma,
    Omega_hat = fit$Omega,
    x_bar_train = x_bar,
    y_bar_train = y_bar,
    D_x = D_x,
    predictor_preprocess_mode = predictor_preprocess_mode
  )
  diagnostics <- list(
    converged = fit$converged,
    stop_reason = fit$stop_reason,
    elapsed_time_sec = fit$elapsed_time_sec,
    outer_iters = fit$iters,
    pn_inner_admm_iters_total = if (!is.null(fit$pn_inner_admm_iters_total)) fit$pn_inner_admm_iters_total else NA_real_,
    omega_prox_admm_iters_total = if (!is.null(fit$omega_prox_admm_iters_total)) fit$omega_prox_admm_iters_total else NA_real_,
    target_reached = if (!is.null(fit$target_reached)) fit$target_reached else NA,
    target_loss_ref = if (!is.null(fit$target_loss_ref)) fit$target_loss_ref else NA_real_,
    target_eps = if (!is.null(fit$target_eps)) fit$target_eps else NA_real_,
    min_eig = if (!is.null(fit$condition_stats$min_eig)) fit$condition_stats$min_eig else NA_real_,
    max_eig = if (!is.null(fit$condition_stats$max_eig)) fit$condition_stats$max_eig else NA_real_,
    kappa = if (!is.null(fit$condition_stats$kappa)) fit$condition_stats$kappa else NA_real_,
    final_omega_update_mode = if (!is.null(fit$final_omega_update_mode)) fit$final_omega_update_mode else NA_character_,
    final_omega_update_label = if (!is.null(fit$final_omega_update_label)) fit$final_omega_update_label else NA_character_,
    final_omega_update_applied = if (!is.null(fit$final_omega_update_applied)) fit$final_omega_update_applied else NA,
    final_omega_update_iters = if (!is.null(fit$final_omega_update_iters)) fit$final_omega_update_iters else NA_real_,
    final_omega_update_converged = if (!is.null(fit$final_omega_update_converged)) fit$final_omega_update_converged else NA,
    final_omega_support_min_eig = if (!is.null(fit$final_omega_support_min_eig)) fit$final_omega_support_min_eig else NA_real_,
    final_omega_support_is_pd = if (!is.null(fit$final_omega_support_is_pd)) fit$final_omega_support_is_pd else NA,
    omega_output_mode = if (!is.null(fit$omega_output_mode)) fit$omega_output_mode else "psd",
    omega_delta = if (!is.null(fit$omega_delta)) fit$omega_delta else NA_real_,
    omega_delta_psd_ok = if (!is.null(fit$omega_delta_psd_ok)) fit$omega_delta_psd_ok else NA,
    sparse_mode_applied = if (!is.null(fit$sparse_mode_applied)) fit$sparse_mode_applied else FALSE,
    sparse_mode_iters = if (!is.null(fit$sparse_mode_iters)) fit$sparse_mode_iters else NA_real_,
    sparse_mode_final_min_eig = if (!is.null(fit$sparse_mode_final_min_eig)) fit$sparse_mode_final_min_eig else NA_real_,
    sparse_mode_delta_psd_ok = if (!is.null(fit$sparse_mode_delta_psd_ok)) fit$sparse_mode_delta_psd_ok else NA,
    sparse_mode_returned_soft_threshold = if (!is.null(fit$sparse_mode_returned_soft_threshold)) fit$sparse_mode_returned_soft_threshold else NA,
    sparse_omega_dense_before = if (!is.null(fit$sparse_omega_dense_before)) fit$sparse_omega_dense_before else NA,
    sparse_omega_dense_after = if (!is.null(fit$sparse_omega_dense_after)) fit$sparse_omega_dense_after else NA,
    sparse_omega_retry_applied = if (!is.null(fit$sparse_omega_retry_applied)) fit$sparse_omega_retry_applied else NA,
    sparse_omega_support_thresholded = if (!is.null(fit$sparse_omega_support_thresholded)) fit$sparse_omega_support_thresholded else NA,
    sparse_omega_correction_applied = if (!is.null(fit$sparse_omega_correction_applied)) fit$sparse_omega_correction_applied else NA,
    final_pn_cleanup_applied = if (!is.null(fit$pn_full_cleanup_applied)) fit$pn_full_cleanup_applied else NA,
    final_pn_cleanup_accepted = if (!is.null(fit$pn_full_cleanup_accepted)) fit$pn_full_cleanup_accepted else NA,
    final_pn_cleanup_inner_iters = if (!is.null(fit$pn_full_cleanup_inner_iters)) fit$pn_full_cleanup_inner_iters else NA_real_,
    final_pn_cleanup_omega_iters = if (!is.null(fit$pn_full_cleanup_omega_iters)) fit$pn_full_cleanup_omega_iters else NA_real_,
    final_pn_cleanup_loss_delta = if (!is.null(fit$pn_full_cleanup_loss_delta)) fit$pn_full_cleanup_loss_delta else NA_real_,
    pn_pg_pn_accept_count = if (!is.null(fit$pn_pg_pn_accept_count)) fit$pn_pg_pn_accept_count else NA_real_,
    pn_pg_pg_accept_count = if (!is.null(fit$pn_pg_pg_accept_count)) fit$pn_pg_pg_accept_count else NA_real_,
    pn_pg_pn_fail_count = if (!is.null(fit$pn_pg_pn_fail_count)) fit$pn_pg_pn_fail_count else NA_real_,
    pn_pg_pg_fail_count = if (!is.null(fit$pn_pg_pg_fail_count)) fit$pn_pg_pg_fail_count else NA_real_,
    pn_pg_backtrack_stalls = if (!is.null(fit$pn_pg_backtrack_stalls)) fit$pn_pg_backtrack_stalls else NA_real_,
    pn_pg_last_step_mode = if (!is.null(fit$pn_pg_last_step_mode)) fit$pn_pg_last_step_mode else NA_character_
  )
  make_estimator_record(
    alpha_hat = recovered$alpha_hat,
    beta_hat = recovered$beta_raw_hat,
    beta_work_hat = recovered$beta_work_hat,
    beta_raw_hat = recovered$beta_raw_hat,
    gamma_raw_hat = recovered$gamma_raw_hat,
    Omega_hat = recovered$Omega_hat,
    Omega_support_hat = if (!is.null(fit$Omega_support)) fit$Omega_support else fit$Omega,
    gamma_hat = fit$gamma,
    D_x = recovered$D_x,
    predictor_preprocess_mode = recovered$predictor_preprocess_mode,
    sanitize_numeric_omega = !identical(if (!is.null(fit$omega_output_mode)) fit$omega_output_mode else "psd", "sparse"),
    method = fit$method,
    path_index = fit$path_index,
    lambda_primary = fit$lambda_gamma,
    lambda_omega = fit$lambda_Omega,
    diagnostics = diagnostics
  )
}

convert_mrce_path_to_estimators <- function(path_list, x_bar = NULL) {
  lapply(path_list, function(fit) {
    Omega_hat <- sanitize_omega(fit$Omega_hat)
    Oinv_hat <- safe_inv_psd(Omega_hat)
    beta_aug_hat <- rbind(matrix(0, 1, ncol(Omega_hat)), fit$gamma_hat) %*% Oinv_hat
    alpha_hat <- if (!is.null(fit$alpha_hat)) {
      fit$alpha_hat
    } else if (!is.null(fit$beta_hat_aug)) {
      fit$beta_hat_aug[1, , drop = FALSE]
    } else {
      matrix(NA_real_, nrow = 1L, ncol = ncol(Omega_hat))
    }
    beta_hat <- if (!is.null(fit$beta_hat)) fit$beta_hat else beta_aug_hat[-1, , drop = FALSE]
    if (!is.null(x_bar) && all(is.finite(x_bar)) && !is.null(fit$fit_on_centered_x) && isTRUE(fit$fit_on_centered_x)) {
      alpha_hat <- alpha_hat - x_bar %*% beta_hat
    }
    make_estimator_record(
      alpha_hat = alpha_hat,
      beta_hat = beta_hat,
      Omega_hat = Omega_hat,
      Omega_support_hat = Omega_hat,
      gamma_hat = fit$gamma_hat,
      method = fit$method,
      path_index = fit$path_index,
      lambda_primary = fit$lambda_primary,
      lambda_omega = fit$lambda_omega
    )
  })
}

build_centered_scr_lambda_path <- function(Xc, Yc, K, ratio_lambda) {
  n <- nrow(Xc)
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n

  lambda_gamma_0 <- 2 * max(abs(Sxy))
  tmp_off <- Syy - diag(diag(Syy))
  lambda_Omega_0 <- max(abs(tmp_off))

  lambda_gamma_0 <- ifelse(is.finite(lambda_gamma_0) && lambda_gamma_0 > 0, lambda_gamma_0, 1)
  lambda_Omega_0 <- ifelse(is.finite(lambda_Omega_0) && lambda_Omega_0 > 0, lambda_Omega_0, 1)

  lambda_gamma_seq <- exp(seq(log(lambda_gamma_0), log(lambda_gamma_0 * ratio_lambda), length.out = K))
  lambda_Omega_seq <- exp(seq(log(lambda_Omega_0), log(lambda_Omega_0 * ratio_lambda), length.out = K))

  data.frame(
    step = seq_len(K),
    lambda_gamma = lambda_gamma_seq,
    lambda_Omega = lambda_Omega_seq
  )
}

compute_centered_null_corner_init <- function(Syy, p, eps = 1e-8) {
  q <- ncol(Syy)
  gamma_init <- matrix(0, p, q)
  diag_term <- pmax(diag(Syy), eps)
  Omega_init <- diag(1 / diag_term, nrow = q)
  list(gamma = gamma_init, Omega = Omega_init)
}

build_centered_scr_data_list <- function(train, lambda_path, solver_cfg) {
  n <- nrow(train$Xc)
  Sxx <- crossprod(train$Xc) / n
  Sxy <- crossprod(train$Xc, train$Yc) / n
  Syy <- crossprod(train$Yc) / n
  init <- compute_centered_null_corner_init(
    Syy = Syy,
    p = ncol(train$Xc),
    eps = solver_cfg$numerics$null_corner_eps
  )
  list(
    X = train$Xc,
    Y = train$Yc,
    X_raw = train$X_raw,
    Y_raw = train$Y_raw,
    x_bar = train$x_bar,
    y_bar = train$y_bar,
    lambda_path = lambda_path,
    gamma_init = init$gamma,
    Omega_init = init$Omega,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n
  )
}

centered_prox_psd_offdiag_l1 <- function(V,
                                         tau,
                                         cfg_omega_admm = NULL,
                                         stop_mode = NULL,
                                         Omega_init = NULL,
                                         A_init = NULL) {
  cfg <- if (is.null(cfg_omega_admm)) {
    list(max_iter = 1000L, tol_Omega_ADMM = 1e-6, mu = 1, stop_mode = "duality_gap", eig_floor = 0)
  } else {
    cfg_omega_admm
  }
  max_admm <- as.integer(if (!is.null(cfg$max_iter)) cfg$max_iter else 1000L)
  tol <- if (!is.null(cfg$tol_Omega_ADMM)) cfg$tol_Omega_ADMM else 1e-6
  mu <- if (!is.null(cfg$mu)) cfg$mu else 1
  eig_floor <- if (!is.null(cfg$eig_floor)) cfg$eig_floor else 0
  mode <- if (!is.null(stop_mode)) stop_mode else if (!is.null(cfg$stop_mode)) cfg$stop_mode else "duality_gap"
  skip_fastpath_certificate <- isTRUE(cfg$skip_fastpath_certificate)

  Z <- symmetrize(V)
  dual_feasible_Y <- function(A, mu, tau) {
    Y <- -(1 / mu) * A
    diag(Y) <- 0
    idx <- matrix(TRUE, nrow(Y), ncol(Y))
    diag(idx) <- FALSE
    Y[idx] <- pmin(pmax(Y[idx], -tau), tau)
    symmetrize(Y)
  }
  primal_value <- function(Omega) {
    0.5 * sum((Omega - Z)^2) + tau * offdiag_l1_abs(Omega)
  }
  dual_value <- function(Y) {
    K_star <- clip_eig(Z - Y, eps = eig_floor)
    sum(Y * K_star) + 0.5 * sum((K_star - Z)^2)
  }

  omega_hat <- symmetrize(soft_thresh_offdiag(Z, tau))
  q <- nrow(omega_hat)
  if (is_pd_by_chol_rank(omega_hat - eig_floor * diag(q))) {
    if (skip_fastpath_certificate) {
      Y_feas <- NULL
      p_val <- NA_real_
      d_val <- NA_real_
      gap <- 0
      gap_rel <- 0
    } else {
      Y_feas <- symmetrize(Z - omega_hat)
      diag(Y_feas) <- 0
      idx <- matrix(TRUE, q, q)
      diag(idx) <- FALSE
      Y_feas[idx] <- pmin(pmax(Y_feas[idx], -tau), tau)
      p_val <- primal_value(omega_hat)
      d_val <- dual_value(Y_feas)
      gap <- max(p_val - d_val, 0)
      gap_rel <- gap / (1 + abs(p_val))
    }
    attr(omega_hat, "state") <- list(
      Omega = omega_hat,
      sparse_Omega = omega_hat,
      A = matrix(0, q, q),
      mode = mode,
      converged = TRUE,
      iters = 0L,
      final_metric = 0,
      fastpath_used = TRUE,
      dual_Y = Y_feas,
      primal_value = p_val,
      dual_value = d_val,
      gap_abs = gap,
      gap_rel = gap_rel,
      rel_change = 0
    )
    return(omega_hat)
  }

  omega_hat <- clip_eig(omega_hat, eps = eig_floor)
  Omega <- if (is.null(Omega_init)) omega_hat else symmetrize(Omega_init)
  A <- if (is.null(A_init)) matrix(0, nrow(Omega), ncol(Omega)) else symmetrize(A_init)
  prev_Omega <- Omega
  final_metric <- NA_real_
  converged <- FALSE
  iters <- 0L
  Y_last <- dual_feasible_Y(A, mu, tau)
  p_last <- primal_value(Omega)
  d_last <- dual_value(Y_last)
  gap_last <- max(p_last - d_last, 0)
  gap_rel_last <- gap_last / (1 + abs(p_last))
  rel_change_last <- NA_real_

  for (l in seq_len(max_admm)) {
    iters <- l
    K <- clip_eig(Omega + mu * A, eps = eig_floor)
    T <- (K + mu * (Z - A)) / (1 + mu)
    Omega_new <- symmetrize(soft_thresh_offdiag(T, (mu * tau) / (1 + mu)))
    A <- A - (K - Omega_new) / mu

    rel_change <- sqrt(sum((Omega_new - prev_Omega)^2)) / max(1, sqrt(sum(prev_Omega^2)))
    Y_feas <- dual_feasible_Y(A, mu, tau)
    p_val <- primal_value(Omega_new)
    d_val <- dual_value(Y_feas)
    gap <- max(p_val - d_val, 0)
    gap_rel <- gap / (1 + abs(p_val))
    final_metric <- if (identical(mode, "duality_gap")) gap_rel else rel_change

    Omega <- Omega_new
    prev_Omega <- Omega_new
    Y_last <- Y_feas
    p_last <- p_val
    d_last <- d_val
    gap_last <- gap
    gap_rel_last <- gap_rel
    rel_change_last <- rel_change

    if (identical(mode, "duality_gap")) {
      if (is.finite(gap_rel) && gap_rel <= tol) {
        converged <- TRUE
        break
      }
    } else {
      if (is.finite(rel_change) && rel_change <= tol) {
        converged <- TRUE
        break
      }
    }
  }

  K_out <- clip_eig(symmetrize(Omega), eps = eig_floor)
  attr(K_out, "state") <- list(
    Omega = K_out,
    sparse_Omega = symmetrize(Omega),
    A = A,
    mode = mode,
    converged = converged,
    iters = iters,
    final_metric = final_metric,
    fastpath_used = FALSE,
    dual_Y = Y_last,
    primal_value = p_last,
    dual_value = d_last,
    gap_abs = gap_last,
    gap_rel = gap_rel_last,
    rel_change = rel_change_last
  )
  K_out
}

build_centered_post_stop_omega_inputs <- function(fit, lambda_Omega, mode = c("pg_stop", "pn_stop")) {
  mode <- match.arg(mode)
  p <- nrow(fit$gamma)

  if (identical(mode, "pg_stop")) {
    Oinv <- tryCatch(safe_inv_psd(fit$Omega), error = function(e) NULL)
    if (is.null(Oinv)) return(NULL)
    L_last <- if (!is.null(fit$last_pg_L) && is.finite(fit$last_pg_L) && fit$last_pg_L > 0) fit$last_pg_L else 1
    Go <- grad_Omega(fit$gamma, fit$Omega, fit$Sxx, fit$Sxy, fit$Syy, Oinv = Oinv, beta = fit$gamma %*% Oinv)
    prox_state <- fit$psd_state
    list(
      V = symmetrize(fit$Omega - Go / L_last),
      tau = lambda_Omega / L_last,
      Omega_init = if (!is.null(prox_state$Omega)) prox_state$Omega else fit$Omega,
      A_init = if (!is.null(prox_state$A)) prox_state$A else NULL,
      psd_state = prox_state,
      mode = mode
    )
  } else {
    state <- fit$psd_state
    if (is.null(state$Xi) || is.null(state$Gam) || is.null(state$rho) ||
        !is.finite(state$rho) || state$rho <= 0) {
      return(NULL)
    }
    Xi_parts <- unpack_xi(state$Xi + state$Gam / state$rho, p)
    prox_state <- state$psd_state
    list(
      V = Xi_parts$Omega,
      tau = lambda_Omega / state$rho,
      Omega_init = if (!is.null(prox_state$Omega)) prox_state$Omega else fit$Omega,
      A_init = if (!is.null(prox_state$A)) prox_state$A else NULL,
      psd_state = prox_state,
      mode = mode
    )
  }
}

apply_centered_post_stop_omega_update <- function(fit,
                                                  lambda_Omega,
                                                  mode = c("pg_stop", "pn_stop"),
                                                  cfg_omega_admm,
                                                  precise_label = "post_stop") {
  mode <- match.arg(mode)
  inputs <- build_centered_post_stop_omega_inputs(fit, lambda_Omega, mode = mode)
  if (is.null(inputs)) {
    fit$Omega_support <- fit$Omega
    fit$final_omega_update_mode <- mode
    fit$final_omega_update_label <- precise_label
    fit$final_omega_update_applied <- FALSE
    fit$final_omega_update_iters <- NA_real_
    fit$final_omega_update_converged <- NA
    fit$final_omega_support_min_eig <- NA_real_
    fit$final_omega_support_is_pd <- NA
    return(fit)
  }

  Omega_last <- centered_prox_psd_offdiag_l1(
    inputs$V,
    tau = inputs$tau,
    cfg_omega_admm = cfg_omega_admm,
    Omega_init = inputs$Omega_init,
    A_init = inputs$A_init
  )
  prox_state <- attr(Omega_last, "state")
  sparse_Omega <- if (!is.null(prox_state$sparse_Omega)) prox_state$sparse_Omega else Omega_last
  sparse_Omega <- symmetrize(sparse_Omega)
  support_stats <- matrix_condition_stats(sparse_Omega)

  fit$Omega <- symmetrize(Omega_last)
  fit$Omega_support <- sparse_Omega
  if (identical(mode, "pg_stop")) {
    fit$psd_state <- prox_state
  } else {
    fit$psd_state$psd_state <- prox_state
  }
  fit$condition_stats <- matrix_condition_stats(fit$Omega)
  fit$final_omega_update_mode <- mode
  fit$final_omega_update_label <- precise_label
  fit$final_omega_update_applied <- TRUE
  fit$final_omega_update_iters <- if (!is.null(prox_state$iters)) prox_state$iters else NA_real_
  fit$final_omega_update_converged <- if (!is.null(prox_state$converged)) prox_state$converged else NA
  fit$final_omega_support_min_eig <- support_stats$min_eig
  fit$final_omega_support_is_pd <- isTRUE(is_pd_by_chol_rank(sparse_Omega))
  fit
}

Hinv_apply <- function(M, UH, lamH) {
  UH %*% ((crossprod(UH, M)) / lamH)
}

build_centered_pn_certificate <- function(Gam_gamma,
                                          Gam_omega,
                                          Y_omega,
                                          lambda_gamma,
                                          lambda_Omega) {
  W_gamma <- Gam_gamma

  Y_omega <- if (is.null(Y_omega)) {
    matrix(0, nrow(Gam_omega), ncol(Gam_omega))
  } else {
    symmetrize(Y_omega)
  }
  diag(Y_omega) <- 0
  idx <- matrix(TRUE, nrow(Y_omega), ncol(Y_omega))
  diag(idx) <- FALSE
  Y_omega[idx] <- pmin(pmax(Y_omega[idx], -lambda_Omega), lambda_Omega)

  W_omega <- symmetrize(Gam_omega)
  S_raw <- symmetrize(W_omega - Y_omega)
  S_omega <- project_negative_semidefinite(S_raw)

  list(
    W_gamma = W_gamma,
    Y_omega = Y_omega,
    S_omega = S_omega,
    W_omega = W_omega
  )
}

pn_subproblem_primal_value <- function(Z_mat,
                                       p,
                                       H,
                                       Sigma,
                                       Gm,
                                       lambda_gamma,
                                       lambda_Omega,
                                       eig_floor) {
  parts <- unpack_xi(Z_mat, p)
  if (min(eigen(symmetrize(parts$Omega), symmetric = TRUE, only.values = TRUE)$values) < eig_floor - 1e-10) {
    return(Inf)
  }
  quad_term <- 0.5 * sum(Z_mat * (H %*% Z_mat %*% Sigma))
  lin_term <- sum(Z_mat * Gm)
  pen_term <- profiled_penalty_obj(parts$gamma, parts$Omega, lambda_gamma, lambda_Omega)
  quad_term + lin_term + pen_term
}

pn_subproblem_dual_value <- function(W_gamma,
                                     W_omega,
                                     S_omega,
                                     Gm,
                                     UH,
                                     lamH,
                                     Omega_current,
                                     delta_floor) {
  W <- rbind(W_gamma, W_omega)
  Hinv_term <- Hinv_apply(W + Gm, UH, lamH)
  dual_quad <- -0.5 * sum((Hinv_term %*% Omega_current) * (W + Gm))
  dual_quad - delta_floor * sum(diag(S_omega))
}

pn_local_dual_norm <- function(Rm, UH, lamH, Omega_current) {
  Hinv_term <- Hinv_apply(Rm, UH, lamH)
  sqrt(max(sum((Hinv_term %*% Omega_current) * Rm), 0))
}

centered_pn_subproblem_admm <- function(gamma, Omega, Sxx, Sxy, Syy,
                                        lambda_gamma, lambda_Omega,
                                        Oinv = NULL, beta = NULL,
                                        rho = 1, max_admm = 10000,
                                        admm_tol = NULL,
                                        eig_floor = 1e-12,
                                        adaptive_rho = TRUE,
                                        rho_mu = 10,
                                        rho_tau_inc = 2,
                                        rho_tau_dec = 2,
                                        rho_min = 1e-8,
                                        rho_max = 1e8,
                                        state = NULL,
                                        n = NULL,
                                        track_trace = FALSE,
                                        cfg = SIM_CONFIG) {
  p <- nrow(gamma)
  q <- ncol(gamma)

  sub_cfg <- cfg$pn_subproblem_admm
  rho_cfg <- sub_cfg$adaptive_rho
  max_admm <- if (!is.null(sub_cfg$max_iter)) sub_cfg$max_iter else max_admm
  if (is.null(admm_tol)) {
    admm_tol <- if (!is.null(sub_cfg$tol_PN_ADMM_base)) sub_cfg$tol_PN_ADMM_base else 1e-6
  }
  eig_floor <- if (!is.null(cfg$numerics$pn_subproblem_eig_floor)) cfg$numerics$pn_subproblem_eig_floor else eig_floor
  adaptive_rho <- isTRUE(rho_cfg$enabled)
  rho <- if (!is.null(rho_cfg$rho)) rho_cfg$rho else rho
  rho_mu <- if (!is.null(rho_cfg$rho_mu)) rho_cfg$rho_mu else rho_mu
  rho_tau_inc <- if (!is.null(rho_cfg$rho_tau_inc)) rho_cfg$rho_tau_inc else rho_tau_inc
  rho_tau_dec <- if (!is.null(rho_cfg$rho_tau_dec)) rho_cfg$rho_tau_dec else rho_tau_dec
  rho_min <- if (!is.null(rho_cfg$rho_min)) rho_cfg$rho_min else rho_min
  rho_max <- if (!is.null(rho_cfg$rho_max)) rho_cfg$rho_max else rho_max
  stop_mode <- if (!is.null(sub_cfg$stop_mode)) sub_cfg$stop_mode else "duality_gap"

  beta_eff <- .ensure_beta(gamma, Omega, Oinv, beta)
  Oinv_eff <- .ensure_Oinv(Omega, Oinv)

  Gg <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv_eff, beta = beta_eff)
  Go <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv_eff, beta = beta_eff)
  P <- pack_xi(Gg, Go)

  Hb <- H_blocks(gamma, Omega, Sxx, Oinv = Oinv_eff, beta = beta_eff)
  H <- symmetrize(H_matrix(Hb))

  Xi <- pack_xi(gamma, Omega)
  Gm <- P - H %*% Xi %*% Oinv_eff

  eigH <- eigen(symmetrize(H), symmetric = TRUE)
  UH <- eigH$vectors
  lamH <- pmax(eigH$values, eig_floor)

  eigS <- eigen(symmetrize(Oinv_eff), symmetric = TRUE)
  US <- eigS$vectors
  lamS <- pmax(eigS$values, eig_floor)

  Xi_var <- Xi
  Z_var <- Xi
  Gam <- matrix(0, p + q, q)
  rho_curr <- max(min(if (is.finite(rho) && rho > 0) rho else 1, rho_max), rho_min)
  if (!is.null(state)) {
    if (!is.null(state$Xi)) Xi_var <- state$Xi
    if (!is.null(state$Z)) Z_var <- state$Z
    if (!is.null(state$Gam)) Gam <- state$Gam
    if (!is.null(state$rho) && is.finite(state$rho) && state$rho > 0) {
      rho_curr <- max(min(state$rho, rho_max), rho_min)
    }
  }
  prox_state <- if (!is.null(state)) state$psd_state else NULL

  Den <- outer(lamH, lamS, "*") + rho_curr
  admm_converged <- FALSE
  k_last <- 0L
  inner_trace_list <- if (track_trace) vector("list", max_admm) else NULL
  omega_prox_iters_total <- 0L
  pn_gap_rel_last <- Inf
  pn_dual_norm_last <- Inf

  for (k in seq_len(max_admm)) {
    k_last <- k
    rho_iter <- rho_curr
    Z_prev <- Z_var

    # Diagonalize the Sylvester solve once per outer iterate:
    # H = U1 Lambda1 U1^T, Sigma = U2 Lambda2 U2^T.
    # Then H Xi Sigma + rho Xi = B reduces to entrywise division
    # in the rotated basis Z'_{ij} = B'_{ij} / (rho + lambda1_i lambda2_j).
    # The one-time setup cost is O((p + q)^3 + q^3), while each inner solve
    # is dominated by the orthogonal transforms and matrix multiplications.
    R_rhs <- rho_iter * Z_var - Gam - Gm
    Rt <- crossprod(UH, R_rhs) %*% US
    Xi_rot <- Rt / Den
    Xi_var <- UH %*% Xi_rot %*% t(US)

    Xi_parts <- unpack_xi(Xi_var + Gam / rho_iter, p)
    Zg <- soft_thresh(Xi_parts$gamma, lambda_gamma / rho_iter)
    Zo <- centered_prox_psd_offdiag_l1(
      Xi_parts$Omega,
      tau = lambda_Omega / rho_iter,
      cfg_omega_admm = cfg$omega_prox_admm_pn,
      Omega_init = if (is.null(prox_state)) Omega else prox_state$Omega,
      A_init = if (is.null(prox_state)) NULL else prox_state$A
    )
    prox_state <- attr(Zo, "state")
    omega_prox_iters_total <- omega_prox_iters_total + if (!is.null(prox_state$iters)) prox_state$iters else 0L
    Z_new <- pack_xi(Zg, Zo)

    Gam <- Gam + rho_iter * (Xi_var - Z_new)

    r_norm <- sqrt(sum((Xi_var - Z_new)^2))
    s_norm <- rho_iter * sqrt(sum((Z_new - Z_prev)^2))
    Z_var <- Z_new

    scale_pri <- max(sqrt(length(Xi_var)), sqrt(sum(Xi_var^2)), sqrt(sum(Z_var^2)))
    scale_dual <- max(sqrt(length(Gam)), sqrt(sum(Gam^2)))
    eps_pri <- admm_tol * scale_pri
    eps_dual <- admm_tol * scale_dual

    Z_parts <- unpack_xi(Z_new, p)
    inner_loss <- if (!is.null(n) && is.finite(n) && n > 0) {
      Oinv_zo <- tryCatch(safe_inv_psd(Zo), error = function(e) NULL)
      if (!is.null(Oinv_zo)) {
        profiled_loss_fn(Zg, Zo, Sxx, Sxy, Syy, n, lambda_gamma, lambda_Omega, Oinv = Oinv_zo)
      } else {
        NA_real_
      }
    } else {
      NA_real_
    }

    certificate <- build_centered_pn_certificate(
      Gam_gamma = Gam[seq_len(p), , drop = FALSE],
      Gam_omega = Gam[(p + 1):(p + q), , drop = FALSE],
      Y_omega = prox_state$dual_Y,
      lambda_gamma = lambda_gamma,
      lambda_Omega = lambda_Omega
    )

    pn_primal_value <- pn_subproblem_primal_value(
      Z_mat = Z_new,
      p = p,
      H = H,
      Sigma = Oinv_eff,
      Gm = Gm,
      lambda_gamma = lambda_gamma,
      lambda_Omega = lambda_Omega,
      eig_floor = eig_floor
    )
    pn_dual_value <- pn_subproblem_dual_value(
      W_gamma = certificate$W_gamma,
      W_omega = certificate$W_omega,
      S_omega = certificate$S_omega,
      Gm = Gm,
      UH = UH,
      lamH = lamH,
      Omega_current = Omega,
      delta_floor = eig_floor
    )
    pn_gap_abs <- max(pn_primal_value - pn_dual_value, 0)
    pn_gap_rel <- pn_gap_abs / (1 + abs(pn_primal_value))

    residual_matrix <- H %*% (Z_new - Xi_var) %*% Oinv_eff - rho_iter * (Z_new - Z_prev)
    pn_dual_norm <- pn_local_dual_norm(residual_matrix, UH, lamH, Omega)
    pn_gap_rel_last <- pn_gap_rel
    pn_dual_norm_last <- pn_dual_norm

    if (track_trace) {
      inner_trace_list[[k]] <- data.frame(
        inner_iter = k,
        inner_training_loss = inner_loss,
        r_norm = r_norm,
        s_norm = s_norm,
        eps_pri = eps_pri,
        eps_dual = eps_dual,
        pn_primal_value = pn_primal_value,
        pn_dual_value = pn_dual_value,
        pn_gap_abs = pn_gap_abs,
        pn_gap_rel = pn_gap_rel,
        pn_dual_norm = pn_dual_norm,
        omega_primal_value = if (!is.null(prox_state$primal_value)) prox_state$primal_value else NA_real_,
        omega_dual_value = if (!is.null(prox_state$dual_value)) prox_state$dual_value else NA_real_,
        omega_gap_abs = if (!is.null(prox_state$gap_abs)) prox_state$gap_abs else NA_real_,
        omega_gap_rel = if (!is.null(prox_state$gap_rel)) prox_state$gap_rel else NA_real_,
        omega_admm_iters = if (!is.null(prox_state$iters)) prox_state$iters else NA_real_,
        rho = rho_iter,
        sub_stop_mode = stop_mode,
        stringsAsFactors = FALSE
      )
    }

    if (identical(stop_mode, "duality_gap")) {
      if (is.finite(pn_gap_rel) && pn_gap_rel <= admm_tol) {
        admm_converged <- TRUE
        break
      }
    } else {
      residual_ok <- (r_norm <= eps_pri && s_norm <= eps_dual)
      if (residual_ok) {
        admm_converged <- TRUE
        break
      }
    }

    if (adaptive_rho) {
      rho_new <- rho_iter
      if (r_norm > rho_mu * s_norm) {
        rho_new <- min(rho_iter * rho_tau_inc, rho_max)
      } else if (s_norm > rho_mu * r_norm) {
        rho_new <- max(rho_iter / rho_tau_dec, rho_min)
      }
      if (abs(rho_new - rho_iter) > .Machine$double.eps) {
        Gam <- Gam * (rho_new / rho_iter)
        rho_curr <- rho_new
        Den <- outer(lamH, lamS, "*") + rho_curr
      }
    }
  }

  out_sub <- unpack_xi(Z_var, p)
  attr(out_sub$Omega, "state") <- list(
    psd_state = prox_state,
    Xi = Xi_var,
    Z = Z_var,
    Gam = Gam,
    rho = rho_curr
  )
  out_sub$inner_iters <- k_last
  out_sub$inner_converged <- admm_converged
  out_sub$pn_gap_rel <- pn_gap_rel_last
  out_sub$pn_dual_norm <- pn_dual_norm_last
  out_sub$omega_prox_iters_total <- omega_prox_iters_total
  out_sub$subproblem_stop_mode <- stop_mode
  out_sub$inner_trace <- if (track_trace && k_last > 0) {
    bind_rows_safe(inner_trace_list[seq_len(k_last)])
  } else {
    NULL
  }
  out_sub
}

centered_pg_sparse_mvreg <- function(Xc, Yc, lambda_gamma, lambda_Omega,
                                     gamma_init = NULL, Omega_init = NULL,
                                     max_iter = 200, tol = 1e-4, L0 = 1,
                                     track_loss = TRUE,
                                     ctrl = NULL, warm_state = NULL,
                                     oracle_value = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                                     cfg = SIM_CONFIG) {
  if (!is.null(cfg$outer_pg)) {
    max_iter <- cfg$outer_pg$max_iter
    tol <- cfg$outer_pg$tol_PG_sub
    L0 <- cfg$outer_pg$L0
  }
  min_iter_pg <- if (!is.null(cfg$outer_pg$min_iter)) as.integer(cfg$outer_pg$min_iter) else 100L
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- ctrl$maxit
    if (!is.null(ctrl$min_iter)) min_iter_pg <- as.integer(ctrl$min_iter)
    if (!is.null(ctrl$tol)) tol <- ctrl$tol
    if (!is.null(ctrl$L0)) L0 <- ctrl$L0
  }
  if (!is.finite(min_iter_pg) || is.na(min_iter_pg)) min_iter_pg <- 100L
  min_iter_pg <- as.integer(min_iter_pg)
  if (min_iter_pg < 0L) min_iter_pg <- 0L
  if (min_iter_pg > max_iter) min_iter_pg <- as.integer(max_iter)

  pg_stop_modes <- if (!is.null(cfg$outer_pg$stop_modes)) cfg$outer_pg$stop_modes else c("relative_change")
  pg_stop_logic <- if (!is.null(cfg$outer_pg$stop_logic)) cfg$outer_pg$stop_logic else "any"
  l2_norm_tol <- if (!is.null(cfg$outer_pg$l2_norm_tol)) cfg$outer_pg$l2_norm_tol else tol
  if (!is.null(ctrl$stop_modes)) pg_stop_modes <- ctrl$stop_modes
  if (!is.null(ctrl$stop_logic)) pg_stop_logic <- ctrl$stop_logic
  if (!is.null(ctrl$l2_norm_tol)) l2_norm_tol <- ctrl$l2_norm_tol
  pg_omega_cfg <- cfg$omega_prox_admm_pg

  n <- nrow(Xc)
  p <- ncol(Xc)
  q <- ncol(Yc)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n

  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q) else symmetrize(Omega_init)
  Oinv <- safe_inv_psd(Omega)

  t0 <- Sys.time()
  loss_curr <- profiled_loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                                lambda_gamma, lambda_Omega, Oinv = Oinv)

  if (track_loss) {
    loss_hist <- numeric(max_iter + 1)
    time_hist <- numeric(max_iter + 1)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }

  L_prev <- L0
  converged <- FALSE
  stop_reason <- NA_character_
  backtrack_stalls <- 0L
  omega_admm_iters_total <- 0L
  pg_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$psd_state)) warm_state$psd_state else NULL
  m_last <- 0L
  last_L_used <- L_prev

  for (m in seq_len(max_iter)) {
    m_last <- m
    Lm <- L_prev
    loss_prev <- loss_curr
    accepted_step <- FALSE
    bt_iter <- 0L

    repeat {
      bt_iter <- bt_iter + 1L
      if (bt_iter > 100L) {
        backtrack_stalls <- backtrack_stalls + 1L
        L_prev <- Lm
        break
      }
      Gg_m <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv)
      Go_m <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv)

      Vg_m <- gamma - Gg_m / Lm
      Vo_m <- symmetrize(Omega - Go_m / Lm)

      s_gamma_m <- soft_thresh(Vg_m, lambda_gamma / Lm)
      s_Omega_m <- centered_prox_psd_offdiag_l1(
        Vo_m,
        tau = lambda_Omega / Lm,
        cfg_omega_admm = pg_omega_cfg,
        Omega_init = if (is.null(pg_psd_state)) Omega else pg_psd_state$Omega,
        A_init = if (is.null(pg_psd_state)) NULL else pg_psd_state$A
      )
      pg_psd_state <- attr(s_Omega_m, "state")
      omega_admm_iters_total <- omega_admm_iters_total + if (!is.null(pg_psd_state$iters)) pg_psd_state$iters else 0L

      d_gamma_m <- s_gamma_m - gamma
      d_Omega_m <- s_Omega_m - Omega

      lambda_m <- local_norm(d_gamma_m, d_Omega_m, gamma, Omega, Sxx, Oinv = Oinv)
      beta_m <- sqrt(Lm) * sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))

      if (lambda_m^2 / max(beta_m^2, .Machine$double.eps) + lambda_m > 1) {
        Lm <- 2 * Lm
        next
      }

      alpha_m <- if (lambda_m <= .Machine$double.eps) {
        1
      } else {
        (beta_m^2) / (lambda_m * (lambda_m + beta_m^2))
      }
      gamma_candidate <- gamma + alpha_m * d_gamma_m
      Omega_candidate <- symmetrize(Omega + alpha_m * d_Omega_m)

      Oinv_try <- tryCatch(safe_inv_psd(Omega_candidate), error = function(e) NULL)
      if (is.null(Oinv_try)) {
        backtrack_stalls <- backtrack_stalls + 1L
        L_prev <- Lm
        break
      }

      loss_try <- profiled_loss_fn(gamma_candidate, Omega_candidate, Sxx, Sxy, Syy, n,
                                   lambda_gamma, lambda_Omega, Oinv = Oinv_try)
      if (!is.finite(loss_try)) {
        backtrack_stalls <- backtrack_stalls + 1L
        L_prev <- Lm
        break
      }

      gamma <- gamma_candidate
      Omega <- Omega_candidate
      Oinv <- Oinv_try
      loss_curr <- loss_try
      L_prev <- Lm
      last_L_used <- Lm
      accepted_step <- TRUE

      l2_step_norm <- sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))
      stop_eval <- evaluate_pg_stop_modes(
        loss_prev = loss_prev,
        loss_curr = loss_curr,
        l2_step_norm = l2_step_norm,
        oracle_value = oracle_value,
        tol_pg_sub = tol,
        stop_modes = pg_stop_modes,
        stop_logic = pg_stop_logic,
        l2_norm_tol = l2_norm_tol
      )
      if (m >= min_iter_pg && isTRUE(stop_eval$should_stop)) {
        converged <- TRUE
        stop_reason <- sprintf("PG stop modes reached: %s", paste(stop_eval$hit_modes, collapse = "|"))
        break
      }

      if (m >= min_iter_pg && oracle_gap_ok(loss_curr, oracle_value, gap_tol, use_relative_gap)) {
        converged <- TRUE
        stop_reason <- "oracle gap reached"
        break
      }

      break
    }

    if (track_loss) {
      loss_hist[m + 1] <- loss_curr
      time_hist[m + 1] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    }

    if (converged) break
    if (!accepted_step) next
  }

  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out <- list(
    gamma = gamma,
    Omega = Omega,
    Omega_support = Omega,
    iters = m_last,
    converged = converged,
    stop_reason = ifelse(is.na(stop_reason), "max_iter reached", stop_reason),
    elapsed_time_sec = elapsed_time_sec,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n,
    backtrack_stalls = backtrack_stalls,
    omega_prox_admm_iters_total = omega_admm_iters_total,
    psd_state = pg_psd_state,
    last_pg_L = last_L_used,
    condition_stats = matrix_condition_stats(Omega)
  )
  out <- apply_centered_post_stop_omega_update(
    fit = out,
    lambda_Omega = lambda_Omega,
    mode = "pg_stop",
    cfg_omega_admm = pg_omega_cfg,
    precise_label = "pg_stop_path"
  )
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m_last + 1)]
    out$time_hist <- time_hist[1:(m_last + 1)]
  }
  out
}

centered_pg_sparse_mvreg_to_target <- function(Xc, Yc, lambda_gamma, lambda_Omega,
                                               target_loss,
                                               gamma_init = NULL, Omega_init = NULL,
                                               max_iter = 10000L, L0 = 1,
                                               track_loss = TRUE,
                                               ctrl = NULL, warm_state = NULL,
                                               target_eps = NULL,
                                               cfg = SIM_CONFIG) {
  if (is.null(target_loss) || !is.finite(target_loss)) {
    stop("target_loss must be a finite numeric value")
  }

  pg_target_cfg <- if (!is.null(cfg$pg_target)) cfg$pg_target else list()
  if (!is.null(cfg$outer_pg)) {
    L0 <- cfg$outer_pg$L0
  }
  if (!is.null(pg_target_cfg$max_iter)) {
    max_iter <- as.integer(pg_target_cfg$max_iter)
  }
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- as.integer(ctrl$maxit)
    if (!is.null(ctrl$L0)) L0 <- ctrl$L0
    if (!is.null(ctrl$target_eps)) target_eps <- ctrl$target_eps
  }
  if (!is.finite(max_iter) || is.na(max_iter) || max_iter < 1L) max_iter <- 1L
  max_iter <- as.integer(max_iter)

  if (is.null(target_eps)) {
    target_eps <- if (!is.null(pg_target_cfg$target_eps)) pg_target_cfg$target_eps else 0
  }
  if (!is.finite(target_eps) || is.na(target_eps)) target_eps <- 0
  target_eps <- max(target_eps, 0)

  pg_omega_cfg <- cfg$omega_prox_admm_pg
  n <- nrow(Xc)
  p <- ncol(Xc)
  q <- ncol(Yc)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n

  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q) else symmetrize(Omega_init)
  Oinv <- safe_inv_psd(Omega)

  t0 <- Sys.time()
  loss_curr <- profiled_loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                                lambda_gamma, lambda_Omega, Oinv = Oinv)

  if (track_loss) {
    loss_hist <- numeric(max_iter + 1L)
    time_hist <- numeric(max_iter + 1L)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }

  L_prev <- L0
  target_reached <- FALSE
  stop_reason <- NA_character_
  backtrack_stalls <- 0L
  omega_admm_iters_total <- 0L
  pg_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$psd_state)) warm_state$psd_state else NULL
  m_last <- 0L
  last_L_used <- L_prev

  if (loss_curr <= target_loss + target_eps) {
    target_reached <- TRUE
    stop_reason <- "target_reached"
  }

  if (!target_reached) {
    for (m in seq_len(max_iter)) {
      m_last <- m
      Lm <- L_prev
      accepted_step <- FALSE
      backtracking_failed <- FALSE
      bt_iter <- 0L

      repeat {
        bt_iter <- bt_iter + 1L
        if (bt_iter > 100L) {
          backtrack_stalls <- backtrack_stalls + 1L
          L_prev <- Lm
          backtracking_failed <- TRUE
          break
        }
        Gg_m <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv)
        Go_m <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv)

        Vg_m <- gamma - Gg_m / Lm
        Vo_m <- symmetrize(Omega - Go_m / Lm)

        s_gamma_m <- soft_thresh(Vg_m, lambda_gamma / Lm)
        s_Omega_m <- centered_prox_psd_offdiag_l1(
          Vo_m,
          tau = lambda_Omega / Lm,
          cfg_omega_admm = pg_omega_cfg,
          Omega_init = if (is.null(pg_psd_state)) Omega else pg_psd_state$Omega,
          A_init = if (is.null(pg_psd_state)) NULL else pg_psd_state$A
        )
        pg_psd_state <- attr(s_Omega_m, "state")
        omega_admm_iters_total <- omega_admm_iters_total + if (!is.null(pg_psd_state$iters)) pg_psd_state$iters else 0L

        d_gamma_m <- s_gamma_m - gamma
        d_Omega_m <- s_Omega_m - Omega

        lambda_m <- local_norm(d_gamma_m, d_Omega_m, gamma, Omega, Sxx, Oinv = Oinv)
        beta_m <- sqrt(Lm) * sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))

        if (lambda_m^2 / max(beta_m^2, .Machine$double.eps) + lambda_m > 1) {
          Lm <- 2 * Lm
          next
        }

        alpha_m <- if (lambda_m <= .Machine$double.eps) {
          1
        } else {
          (beta_m^2) / (lambda_m * (lambda_m + beta_m^2))
        }
        gamma_candidate <- gamma + alpha_m * d_gamma_m
        Omega_candidate <- symmetrize(Omega + alpha_m * d_Omega_m)

        Oinv_try <- tryCatch(safe_inv_psd(Omega_candidate), error = function(e) NULL)
        if (is.null(Oinv_try)) {
          backtrack_stalls <- backtrack_stalls + 1L
          L_prev <- Lm
          backtracking_failed <- TRUE
          break
        }

        loss_try <- profiled_loss_fn(gamma_candidate, Omega_candidate, Sxx, Sxy, Syy, n,
                                     lambda_gamma, lambda_Omega, Oinv = Oinv_try)
        if (!is.finite(loss_try)) {
          backtrack_stalls <- backtrack_stalls + 1L
          L_prev <- Lm
          backtracking_failed <- TRUE
          break
        }

        gamma <- gamma_candidate
        Omega <- Omega_candidate
        Oinv <- Oinv_try
        loss_curr <- loss_try
        L_prev <- Lm
        last_L_used <- Lm
        accepted_step <- TRUE
        break
      }

      if (track_loss) {
        loss_hist[m + 1L] <- loss_curr
        time_hist[m + 1L] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      }

      if (accepted_step && loss_curr <= target_loss + target_eps) {
        target_reached <- TRUE
        stop_reason <- "target_reached"
        break
      }
      if (backtracking_failed) {
        stop_reason <- "backtracking_stall"
        break
      }
    }
  }

  if (is.na(stop_reason)) {
    stop_reason <- if (target_reached) "target_reached" else "max_iter_no_target"
  }

  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out <- list(
    gamma = gamma,
    Omega = Omega,
    Omega_support = Omega,
    iters = m_last,
    iters_to_target_or_stop = m_last,
    converged = target_reached,
    target_reached = target_reached,
    target_loss_ref = target_loss,
    target_eps = target_eps,
    stop_reason = stop_reason,
    elapsed_time_sec = elapsed_time_sec,
    elapsed_sec_to_target_or_stop = elapsed_time_sec,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n,
    backtrack_stalls = backtrack_stalls,
    omega_prox_admm_iters_total = omega_admm_iters_total,
    psd_state = pg_psd_state,
    last_pg_L = last_L_used,
    condition_stats = matrix_condition_stats(Omega)
  )
  out <- apply_centered_post_stop_omega_update(
    fit = out,
    lambda_Omega = lambda_Omega,
    mode = "pg_stop",
    cfg_omega_admm = pg_omega_cfg,
    precise_label = "pg_stop_path"
  )
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m_last + 1L)]
    out$time_hist <- time_hist[1:(m_last + 1L)]
  }
  out
}

centered_pg_backtracking_step <- function(gamma, Omega, Oinv,
                                          Sxx, Sxy, Syy, n,
                                          lambda_gamma, lambda_Omega,
                                          L0,
                                          pg_omega_cfg,
                                          pg_psd_state = NULL,
                                          descent_eps = 2e-12) {
  Lm <- L0
  loss_prev <- profiled_loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                                lambda_gamma, lambda_Omega, Oinv = Oinv)
  omega_admm_iters_total <- 0L
  backtrack_stalls <- 0L
  state_curr <- pg_psd_state

  for (bt_iter in seq_len(100L)) {
    Gg_m <- grad_gamma(gamma, Omega, Sxx, Sxy, Oinv = Oinv)
    Go_m <- grad_Omega(gamma, Omega, Sxx, Sxy, Syy, Oinv = Oinv)

    Vg_m <- gamma - Gg_m / Lm
    Vo_m <- symmetrize(Omega - Go_m / Lm)

    s_gamma_m <- soft_thresh(Vg_m, lambda_gamma / Lm)
    s_Omega_m <- centered_prox_psd_offdiag_l1(
      Vo_m,
      tau = lambda_Omega / Lm,
      cfg_omega_admm = pg_omega_cfg,
      Omega_init = if (is.null(state_curr)) Omega else state_curr$Omega,
      A_init = if (is.null(state_curr)) NULL else state_curr$A
    )
    state_curr <- attr(s_Omega_m, "state")
    omega_admm_iters_total <- omega_admm_iters_total + if (!is.null(state_curr$iters)) state_curr$iters else 0L

    d_gamma_m <- s_gamma_m - gamma
    d_Omega_m <- s_Omega_m - Omega

    lambda_m <- local_norm(d_gamma_m, d_Omega_m, gamma, Omega, Sxx, Oinv = Oinv)
    l2_step_norm <- sqrt(sum(d_gamma_m^2) + sum(d_Omega_m^2))
    beta_m <- sqrt(Lm) * l2_step_norm

    if (lambda_m^2 / max(beta_m^2, .Machine$double.eps) + lambda_m > 1) {
      Lm <- 2 * Lm
      next
    }

    alpha_m <- if (lambda_m <= .Machine$double.eps) {
      1
    } else {
      (beta_m^2) / (lambda_m * (lambda_m + beta_m^2))
    }

    gamma_candidate <- gamma + alpha_m * d_gamma_m
    Omega_candidate <- symmetrize(Omega + alpha_m * d_Omega_m)
    Oinv_try <- tryCatch(safe_inv_psd(Omega_candidate), error = function(e) NULL)
    if (is.null(Oinv_try)) {
      Lm <- 2 * Lm
      next
    }

    loss_try <- profiled_loss_fn(gamma_candidate, Omega_candidate, Sxx, Sxy, Syy, n,
                                 lambda_gamma, lambda_Omega, Oinv = Oinv_try)
    if (!is.finite(loss_try) || (loss_try > loss_prev + descent_eps)) {
      Lm <- 2 * Lm
      next
    }

    return(list(
      accepted = TRUE,
      gamma = gamma_candidate,
      Omega = Omega_candidate,
      Oinv = Oinv_try,
      loss = loss_try,
      L_used = Lm,
      alpha = alpha_m,
      local_norm = lambda_m,
      l2_step_norm = l2_step_norm,
      backtracking_iters = bt_iter,
      backtrack_stalls = backtrack_stalls,
      omega_prox_admm_iters_total = omega_admm_iters_total,
      psd_state = state_curr
    ))
  }

  backtrack_stalls <- backtrack_stalls + 1L
  list(
    accepted = FALSE,
    gamma = gamma,
    Omega = Omega,
    Oinv = Oinv,
    loss = loss_prev,
    L_used = Lm,
    alpha = 0,
    local_norm = NA_real_,
    l2_step_norm = 0,
    backtracking_iters = 100L,
    backtrack_stalls = backtrack_stalls,
    omega_prox_admm_iters_total = omega_admm_iters_total,
    psd_state = state_curr
  )
}

centered_pn_pg_sparse_mvreg <- function(Xc, Yc, lambda_gamma, lambda_Omega,
                                        gamma_init = NULL, Omega_init = NULL,
                                        max_iter = 100, tol = 1e-4, track_loss = TRUE,
                                        ctrl = NULL, warm_state = NULL,
                                        oracle_value = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                                        track_diagnostics = FALSE,
                                        cfg = SIM_CONFIG,
                                        force_max_iter = NULL,
                                        ignore_stop = FALSE) {
  pn_cfg <- cfg$outer_pn
  pn_sub_cfg <- cfg$pn_subproblem_admm
  line_search_cfg <- pn_cfg$line_search
  pg_cfg <- cfg$outer_pg
  pg_omega_cfg <- cfg$omega_prox_admm_pg

  max_iter <- pn_cfg$max_iter
  tol <- pn_cfg$tol_PN_sub
  L0 <- if (!is.null(pg_cfg$L0)) pg_cfg$L0 else 1
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- ctrl$maxit
    if (!is.null(ctrl$tol)) tol <- ctrl$tol
    if (!is.null(ctrl$L0)) L0 <- ctrl$L0
  }
  if (!is.null(force_max_iter)) max_iter <- as.integer(force_max_iter)

  n <- nrow(Xc)
  p <- ncol(Xc)
  q <- ncol(Yc)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n

  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q) else symmetrize(Omega_init)
  Oinv <- safe_inv_psd(Omega)

  t0 <- Sys.time()
  loss_curr <- profiled_loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                                lambda_gamma, lambda_Omega, Oinv = Oinv)

  if (track_loss) {
    loss_hist <- numeric(max_iter + 1)
    time_hist <- numeric(max_iter + 1)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }

  converged <- FALSE
  stop_reason <- NA_character_
  lambda_hist <- rep(NA_real_, max_iter)
  pn_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$pn_psd_state)) {
    warm_state$pn_psd_state
  } else if (!is.null(warm_state) && !is.null(warm_state$psd_state)) {
    warm_state$psd_state
  } else {
    NULL
  }
  pg_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$pg_psd_state)) warm_state$pg_psd_state else NULL
  L_prev <- L0
  m_last <- 0L
  pn_inner_admm_iters_total <- 0L
  omega_prox_admm_iters_total <- 0L
  pn_accept_count <- 0L
  pg_fallback_accept_count <- 0L
  pn_fail_count <- 0L
  pg_fail_count <- 0L
  backtrack_stalls <- 0L
  last_step_mode <- NA_character_

  for (m in seq_len(max_iter)) {
    m_last <- m
    loss_prev <- loss_curr
    beta <- gamma %*% Oinv

    admm_tol_curr <- pn_sub_cfg$tol_PN_ADMM_base
    refinement_rounds <- 0L
    total_ls_halvings <- NA_integer_
    ls_success <- FALSE
    alpha <- NA_real_
    gamma_new <- gamma
    Omega_new <- Omega
    Oinv_new <- Oinv
    loss_new <- loss_prev
    lam <- NA_real_
    pn_step_failed <- FALSE

    max_attempts <- pn_sub_cfg$max_refinement_rounds + 1L
    for (attempt in seq_len(max_attempts)) {
      sub <- centered_pn_subproblem_admm(
        gamma, Omega, Sxx, Sxy, Syy,
        lambda_gamma, lambda_Omega,
        Oinv = Oinv, beta = beta,
        admm_tol = admm_tol_curr,
        state = pn_psd_state,
        n = n,
        track_trace = track_diagnostics,
        cfg = cfg
      )
      pn_psd_state <- attr(sub$Omega, "state")

      if (!is.null(sub$inner_iters) && is.finite(sub$inner_iters)) {
        pn_inner_admm_iters_total <- pn_inner_admm_iters_total + sub$inner_iters
      }
      if (!is.null(sub$omega_prox_iters_total) && is.finite(sub$omega_prox_iters_total)) {
        omega_prox_admm_iters_total <- omega_prox_admm_iters_total + sub$omega_prox_iters_total
      }

      d_gamma <- sub$gamma - gamma
      d_Omega <- sub$Omega - Omega
      lam <- local_norm(d_gamma, d_Omega, gamma, Omega, Sxx, Oinv = Oinv)
      alpha_try <- (1 + lam)^(-1)
      ls_halvings <- 0L

      for (ls_try in 0:line_search_cfg$max_halving) {
        if (alpha_try < line_search_cfg$min_alpha) break
        gamma_try <- gamma + alpha_try * d_gamma
        Omega_try <- symmetrize(Omega + alpha_try * d_Omega)
        Oinv_try <- tryCatch(safe_inv_psd(Omega_try), error = function(e) NULL)
        if (is.null(Oinv_try)) {
          alpha_try <- alpha_try * 0.5
          ls_halvings <- ls_halvings + 1L
          next
        }
        loss_try <- profiled_loss_fn(gamma_try, Omega_try, Sxx, Sxy, Syy, n,
                                     lambda_gamma, lambda_Omega, Oinv = Oinv_try)
        if (is.finite(loss_try) && (loss_try <= loss_prev + line_search_cfg$descent_eps)) {
          alpha <- alpha_try
          ls_success <- TRUE
          gamma_new <- gamma_try
          Omega_new <- Omega_try
          Oinv_new <- Oinv_try
          loss_new <- loss_try
          break
        }
        alpha_try <- alpha_try * 0.5
        ls_halvings <- ls_halvings + 1L
      }
      total_ls_halvings <- as.integer(ls_halvings)
      if (ls_success) break

      next_tol <- max(admm_tol_curr / pn_sub_cfg$refine_factor, pn_sub_cfg$tol_PN_ADMM_floor)
      can_refine <- (ls_halvings >= pn_sub_cfg$refine_trigger_halvings) &&
        (attempt <= pn_sub_cfg$max_refinement_rounds) &&
        (next_tol < admm_tol_curr - .Machine$double.eps)
      if (can_refine) {
        refinement_rounds <- refinement_rounds + 1L
        admm_tol_curr <- next_tol
        next
      }

      pn_step_failed <- TRUE
      break
    }

    if (ls_success) {
      lambda_hist[m] <- lam
      gamma <- gamma_new
      Omega <- Omega_new
      Oinv <- Oinv_new
      loss_curr <- loss_new
      pn_accept_count <- pn_accept_count + 1L
      last_step_mode <- "pn"
    } else {
      pn_fail_count <- pn_fail_count + 1L
      pg_step <- centered_pg_backtracking_step(
        gamma = gamma,
        Omega = Omega,
        Oinv = Oinv,
        Sxx = Sxx,
        Sxy = Sxy,
        Syy = Syy,
        n = n,
        lambda_gamma = lambda_gamma,
        lambda_Omega = lambda_Omega,
        L0 = L_prev,
        pg_omega_cfg = pg_omega_cfg,
        pg_psd_state = pg_psd_state,
        descent_eps = line_search_cfg$descent_eps
      )
      pg_psd_state <- pg_step$psd_state
      omega_prox_admm_iters_total <- omega_prox_admm_iters_total + pg_step$omega_prox_admm_iters_total
      backtrack_stalls <- backtrack_stalls + pg_step$backtrack_stalls
      L_prev <- pg_step$L_used
      lambda_hist[m] <- pg_step$local_norm

      if (isTRUE(pg_step$accepted)) {
        gamma <- pg_step$gamma
        Omega <- pg_step$Omega
        Oinv <- pg_step$Oinv
        loss_curr <- pg_step$loss
        pg_fallback_accept_count <- pg_fallback_accept_count + 1L
        last_step_mode <- "pg_fallback"
      } else {
        pg_fail_count <- pg_fail_count + 1L
        if (!ignore_stop) stop_reason <- "pn_fail_pg_fail"
        break
      }
    }

    if (!ignore_stop) {
      stop_eval <- evaluate_pn_stop_modes(
        loss_prev = loss_prev,
        loss_curr = loss_curr,
        local_norm_value = lambda_hist[m],
        oracle_value = oracle_value,
        tol_pn_sub = tol,
        stop_modes = pn_cfg$stop_modes,
        stop_logic = pn_cfg$stop_logic
      )
      if (isTRUE(stop_eval$should_stop)) {
        converged <- TRUE
        stop_reason <- sprintf("PN_PG stop modes reached: %s", paste(stop_eval$hit_modes, collapse = "|"))
      } else if (oracle_gap_ok(loss_curr, oracle_value, gap_tol, use_relative_gap)) {
        converged <- TRUE
        stop_reason <- "oracle gap reached"
      }
    }

    if (track_loss) {
      loss_hist[m + 1] <- loss_curr
      time_hist[m + 1] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    }

    if (!ignore_stop && converged) break
    if (!ignore_stop && isTRUE(pn_step_failed) && identical(last_step_mode, "pg_fallback") && !is.finite(lambda_hist[m])) {
      break
    }
  }

  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (is.na(stop_reason)) {
    stop_reason <- if (isTRUE(ignore_stop)) "fixed iteration oracle run completed" else "max_iter reached"
  }
  out <- list(
    gamma = gamma,
    Omega = Omega,
    Omega_support = Omega,
    iters = m_last,
    converged = converged,
    stop_reason = stop_reason,
    elapsed_time_sec = elapsed_time_sec,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n,
    lambda_hist = lambda_hist[seq_len(max(m_last, 1L))],
    psd_state = list(pn_psd_state = pn_psd_state, pg_psd_state = pg_psd_state),
    pn_psd_state = pn_psd_state,
    pg_psd_state = pg_psd_state,
    pn_inner_admm_iters_total = pn_inner_admm_iters_total,
    omega_prox_admm_iters_total = omega_prox_admm_iters_total,
    pn_pg_pn_accept_count = pn_accept_count,
    pn_pg_pg_accept_count = pg_fallback_accept_count,
    pn_pg_pn_fail_count = pn_fail_count,
    pn_pg_pg_fail_count = pg_fail_count,
    pn_pg_backtrack_stalls = backtrack_stalls,
    pn_pg_last_step_mode = last_step_mode,
    condition_stats = matrix_condition_stats(Omega)
  )
  final_omega_cfg <- if (identical(last_step_mode, "pg_fallback")) cfg$omega_prox_admm_pg else cfg$omega_prox_admm_pn
  final_omega_mode <- if (identical(last_step_mode, "pg_fallback")) "pg_stop" else "pn_stop"
  out <- apply_centered_post_stop_omega_update(
    fit = out,
    lambda_Omega = lambda_Omega,
    mode = final_omega_mode,
    cfg_omega_admm = final_omega_cfg,
    precise_label = "pn_pg_stop_path"
  )
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m_last + 1)]
    out$time_hist <- time_hist[1:(m_last + 1)]
  }
  out
}

centered_pn_sparse_mvreg <- function(Xc, Yc, lambda_gamma, lambda_Omega,
                                     gamma_init = NULL, Omega_init = NULL,
                                     max_iter = 100, tol = 1e-4, track_loss = TRUE,
                                     ctrl = NULL, warm_state = NULL,
                                     oracle_value = NULL, gap_tol = NULL, use_relative_gap = FALSE,
                                     track_diagnostics = FALSE,
                                     cfg = SIM_CONFIG,
                                     force_max_iter = NULL,
                                     ignore_stop = FALSE) {
  pn_cfg <- cfg$outer_pn
  pn_sub_cfg <- cfg$pn_subproblem_admm
  line_search_cfg <- pn_cfg$line_search

  max_iter <- pn_cfg$max_iter
  tol <- pn_cfg$tol_PN_sub
  min_iter_pn <- if (!is.null(pn_cfg$min_iter)) as.integer(pn_cfg$min_iter) else 0L
  if (!is.null(ctrl)) {
    if (!is.null(ctrl$lambda$gamma)) lambda_gamma <- ctrl$lambda$gamma
    if (!is.null(ctrl$lambda$Omega)) lambda_Omega <- ctrl$lambda$Omega
    if (!is.null(ctrl$maxit)) max_iter <- ctrl$maxit
    if (!is.null(ctrl$tol)) tol <- ctrl$tol
  }
  if (!is.null(force_max_iter)) max_iter <- as.integer(force_max_iter)
  if (!is.finite(min_iter_pn) || is.na(min_iter_pn)) min_iter_pn <- 0L
  min_iter_pn <- as.integer(max(0L, min_iter_pn))
  if (min_iter_pn > max_iter) min_iter_pn <- as.integer(max_iter)

  n <- nrow(Xc)
  p <- ncol(Xc)
  q <- ncol(Yc)
  Sxx <- crossprod(Xc) / n
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n

  gamma <- if (is.null(gamma_init)) matrix(0, p, q) else gamma_init
  Omega <- if (is.null(Omega_init)) diag(q) else symmetrize(Omega_init)
  Oinv <- safe_inv_psd(Omega)

  t0 <- Sys.time()
  loss_curr <- profiled_loss_fn(gamma, Omega, Sxx, Sxy, Syy, n,
                                lambda_gamma, lambda_Omega, Oinv = Oinv)

  if (track_loss) {
    loss_hist <- numeric(max_iter + 1)
    time_hist <- numeric(max_iter + 1)
    loss_hist[1] <- loss_curr
    time_hist[1] <- 0
  }

  converged <- FALSE
  stop_reason <- NA_character_
  lambda_hist <- rep(NA_real_, max_iter)
  pn_psd_state <- if (!is.null(warm_state) && !is.null(warm_state$psd_state)) warm_state$psd_state else NULL
  m_last <- 0L
  pn_inner_admm_iters_total <- 0L
  omega_prox_admm_iters_total <- 0L

  for (m in seq_len(max_iter)) {
    m_last <- m
    loss_prev <- loss_curr
    beta <- gamma %*% Oinv

    admm_tol_curr <- pn_sub_cfg$tol_PN_ADMM_base
    refinement_rounds <- 0L
    subproblem_attempts <- 0L
    total_ls_halvings <- NA_integer_
    ls_success <- FALSE
    alpha <- NA_real_
    ls_halvings <- 0L
    gamma_new <- gamma
    Omega_new <- Omega
    Oinv_new <- Oinv
    loss_new <- loss_prev
    lam <- NA_real_
    d_norm <- NA_real_
    pn_step_failed <- FALSE

    max_attempts <- pn_sub_cfg$max_refinement_rounds + 1L
    for (attempt in seq_len(max_attempts)) {
      subproblem_attempts <- attempt
      sub <- centered_pn_subproblem_admm(
        gamma, Omega, Sxx, Sxy, Syy,
        lambda_gamma, lambda_Omega,
        Oinv = Oinv, beta = beta,
        admm_tol = admm_tol_curr,
        state = pn_psd_state,
        n = n,
        track_trace = track_diagnostics,
        cfg = cfg
      )
      pn_psd_state <- attr(sub$Omega, "state")

      if (!is.null(sub$inner_iters) && is.finite(sub$inner_iters)) {
        pn_inner_admm_iters_total <- pn_inner_admm_iters_total + sub$inner_iters
      }
      if (!is.null(sub$omega_prox_iters_total) && is.finite(sub$omega_prox_iters_total)) {
        omega_prox_admm_iters_total <- omega_prox_admm_iters_total + sub$omega_prox_iters_total
      }

      d_gamma <- sub$gamma - gamma
      d_Omega <- sub$Omega - Omega
      d_norm <- sqrt(sum(d_gamma^2) + sum(d_Omega^2))
      lam <- local_norm(d_gamma, d_Omega, gamma, Omega, Sxx, Oinv = Oinv)
      alpha_init <- (1 + lam)^(-1)

      alpha_try <- alpha_init
      ls_halvings <- 0L
      ls_success <- FALSE
      for (ls_try in 0:line_search_cfg$max_halving) {
        if (alpha_try < line_search_cfg$min_alpha) break
        gamma_try <- gamma + alpha_try * d_gamma
        Omega_try <- symmetrize(Omega + alpha_try * d_Omega)
        Oinv_try <- tryCatch(safe_inv_psd(Omega_try), error = function(e) NULL)
        if (is.null(Oinv_try)) {
          alpha_try <- alpha_try * 0.5
          ls_halvings <- ls_halvings + 1L
          next
        }
        loss_try <- profiled_loss_fn(gamma_try, Omega_try, Sxx, Sxy, Syy, n,
                                     lambda_gamma, lambda_Omega, Oinv = Oinv_try)
        if (is.finite(loss_try) && (loss_try <= loss_prev + line_search_cfg$descent_eps)) {
          alpha <- alpha_try
          ls_success <- TRUE
          gamma_new <- gamma_try
          Omega_new <- Omega_try
          Oinv_new <- Oinv_try
          loss_new <- loss_try
          break
        }
        alpha_try <- alpha_try * 0.5
        ls_halvings <- ls_halvings + 1L
      }
      total_ls_halvings <- as.integer(ls_halvings)
      if (ls_success) break

      next_tol <- max(admm_tol_curr / pn_sub_cfg$refine_factor, pn_sub_cfg$tol_PN_ADMM_floor)
      can_refine <- (ls_halvings >= pn_sub_cfg$refine_trigger_halvings) &&
        (attempt <= pn_sub_cfg$max_refinement_rounds) &&
        (next_tol < admm_tol_curr - .Machine$double.eps)
      if (can_refine) {
        refinement_rounds <- refinement_rounds + 1L
        admm_tol_curr <- next_tol
        next
      }

      pn_step_failed <- TRUE
      if (!ignore_stop) stop_reason <- "PN step failed to decrease objective"
      break
    }

    if (!ls_success) {
      alpha <- 0
      gamma_new <- gamma
      Omega_new <- Omega
      Oinv_new <- Oinv
      loss_new <- loss_prev
      if (!ignore_stop) pn_step_failed <- TRUE
    }

    lambda_hist[m] <- lam
    gamma <- gamma_new
    Omega <- Omega_new
    Oinv <- Oinv_new
    loss_curr <- loss_new

    if (!pn_step_failed && !ignore_stop && m >= min_iter_pn) {
      stop_eval <- evaluate_pn_stop_modes(
        loss_prev = loss_prev,
        loss_curr = loss_curr,
        local_norm_value = lam,
        oracle_value = oracle_value,
        tol_pn_sub = tol,
        stop_modes = pn_cfg$stop_modes,
        stop_logic = pn_cfg$stop_logic
      )
      if (isTRUE(stop_eval$should_stop)) {
        converged <- TRUE
        stop_reason <- sprintf("PN stop modes reached: %s", paste(stop_eval$hit_modes, collapse = "|"))
      } else if (oracle_gap_ok(loss_curr, oracle_value, gap_tol, use_relative_gap)) {
        converged <- TRUE
        stop_reason <- "oracle gap reached"
      }
    }

    if (track_loss) {
      loss_hist[m + 1] <- loss_curr
      time_hist[m + 1] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    }

    if (!ignore_stop && pn_step_failed) break
    if (!ignore_stop && converged) break
  }

  elapsed_time_sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (is.na(stop_reason)) {
    stop_reason <- if (isTRUE(ignore_stop)) "fixed iteration oracle run completed" else "max_iter reached"
  }
  out <- list(
    gamma = gamma,
    Omega = Omega,
    Omega_support = Omega,
    iters = m_last,
    converged = converged,
    stop_reason = stop_reason,
    elapsed_time_sec = elapsed_time_sec,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n,
    lambda_hist = lambda_hist[seq_len(max(m_last, 1L))],
    psd_state = pn_psd_state,
    pn_inner_admm_iters_total = pn_inner_admm_iters_total,
    omega_prox_admm_iters_total = omega_prox_admm_iters_total,
    condition_stats = matrix_condition_stats(Omega)
  )
  out <- apply_centered_post_stop_omega_update(
    fit = out,
    lambda_Omega = lambda_Omega,
    mode = "pn_stop",
    cfg_omega_admm = cfg$omega_prox_admm_pn,
    precise_label = "pn_stop_path"
  )
  if (track_loss) {
    out$loss_hist <- loss_hist[1:(m_last + 1)]
    out$time_hist <- time_hist[1:(m_last + 1)]
  }
  out
}

run_centered_pg_path <- function(data_list, ctrl, cfg = SIM_CONFIG) {
  lambda_path <- data_list$lambda_path
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  results <- vector("list", nrow(lambda_path))

  for (i in seq_len(nrow(lambda_path))) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[Centered PG path] step %d/%d\n", i, nrow(lambda_path)))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]

    fit <- centered_pg_sparse_mvreg(
      data_list$X, data_list$Y,
      lambda_path$lambda_gamma[i],
      lambda_path$lambda_Omega[i],
      gamma_init = gamma_init,
      Omega_init = Omega_init,
      max_iter = ctrl$maxit,
      tol = ctrl$tol,
      L0 = ctrl$L0,
      track_loss = TRUE,
      ctrl = ctrl_i,
      warm_state = warm_state,
      cfg = cfg
    )
    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    fit$method <- "SCR-PG"
    results[[i]] <- fit
    gamma_init <- fit$gamma
    Omega_init <- fit$Omega
    warm_state <- list(psd_state = fit$psd_state)
  }
  results
}

run_centered_pg_path_to_targets <- function(data_list, ctrl, pn_target_loss_vec, cfg = SIM_CONFIG) {
  lambda_path <- data_list$lambda_path
  n_path <- nrow(lambda_path)
  if (length(pn_target_loss_vec) != n_path) {
    stop("pn_target_loss_vec length mismatch")
  }
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  results <- vector("list", n_path)

  for (i in seq_len(n_path)) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[Centered PG target path] step %d/%d\n", i, n_path))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]

    fit <- centered_pg_sparse_mvreg_to_target(
      data_list$X, data_list$Y,
      lambda_path$lambda_gamma[i],
      lambda_path$lambda_Omega[i],
      target_loss = pn_target_loss_vec[i],
      gamma_init = gamma_init,
      Omega_init = Omega_init,
      max_iter = ctrl$maxit,
      L0 = ctrl$L0,
      track_loss = TRUE,
      ctrl = ctrl_i,
      warm_state = warm_state,
      target_eps = if (!is.null(cfg$pg_target$target_eps)) cfg$pg_target$target_eps else 0,
      cfg = cfg
    )
    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    fit$method <- "SCR-PG"
    results[[i]] <- fit

    gamma_init <- fit$gamma
    Omega_init <- fit$Omega
    warm_state <- list(psd_state = fit$psd_state)
  }
  results
}

run_centered_pn_path <- function(data_list, ctrl, cfg = SIM_CONFIG) {
  lambda_path <- data_list$lambda_path
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  results <- vector("list", nrow(lambda_path))

  for (i in seq_len(nrow(lambda_path))) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[Centered PN path] step %d/%d\n", i, nrow(lambda_path)))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]

    fit <- centered_pn_sparse_mvreg(
      data_list$X, data_list$Y,
      lambda_path$lambda_gamma[i],
      lambda_path$lambda_Omega[i],
      gamma_init = gamma_init,
      Omega_init = Omega_init,
      max_iter = ctrl$maxit,
      tol = ctrl$tol,
      track_loss = TRUE,
      ctrl = ctrl_i,
      warm_state = warm_state,
      cfg = cfg
    )
    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    fit$method <- "SCR-PN"
    results[[i]] <- fit
    gamma_init <- fit$gamma
    Omega_init <- fit$Omega
    warm_state <- list(psd_state = fit$psd_state)
  }
  results
}

run_centered_pn_pg_path <- function(data_list, ctrl, cfg = SIM_CONFIG) {
  lambda_path <- data_list$lambda_path
  gamma_init <- data_list$gamma_init
  Omega_init <- data_list$Omega_init
  warm_state <- NULL
  results <- vector("list", nrow(lambda_path))

  for (i in seq_len(nrow(lambda_path))) {
    if (get_env_numeric("MERLIN_PATH_PROGRESS", 1L, integer = TRUE) > 0) {
      cat(sprintf("[Centered PN_PG path] step %d/%d\n", i, nrow(lambda_path)))
      flush.console()
    }
    ctrl_i <- ctrl
    ctrl_i$lambda$gamma <- lambda_path$lambda_gamma[i]
    ctrl_i$lambda$Omega <- lambda_path$lambda_Omega[i]

    fit <- centered_pn_pg_sparse_mvreg(
      data_list$X, data_list$Y,
      lambda_path$lambda_gamma[i],
      lambda_path$lambda_Omega[i],
      gamma_init = gamma_init,
      Omega_init = Omega_init,
      max_iter = ctrl$maxit,
      tol = ctrl$tol,
      track_loss = TRUE,
      ctrl = ctrl_i,
      warm_state = warm_state,
      cfg = cfg
    )
    fit$lambda_gamma <- lambda_path$lambda_gamma[i]
    fit$lambda_Omega <- lambda_path$lambda_Omega[i]
    fit$path_index <- lambda_path$step[i]
    fit$method <- "SCR-PN_PG"
    results[[i]] <- fit
    gamma_init <- fit$gamma
    Omega_init <- fit$Omega
    warm_state <- list(
      pn_psd_state = fit$pn_psd_state,
      pg_psd_state = fit$pg_psd_state
    )
  }
  results
}

fit_legacy_scr_paths <- function(train, solver_cfg, study_cfg, lambda_path_override = NULL) {
  lambda_path <- if (is.null(lambda_path_override)) {
    build_scr_lambda_path(train$X_aug, train$Y, study_cfg$K, study_cfg$ratio_lambda)
  } else {
    lambda_path_override
  }
  data_list <- build_scr_data_list(train, lambda_path, solver_cfg)
  ctrl_pn <- build_solver_ctrl(lambda_path, solver_cfg, algorithm = "pn")
  ctrl_pg <- build_solver_ctrl(lambda_path, solver_cfg, algorithm = "pg")

  pn_raw <- run_pn_path(
    data_list = data_list,
    ctrl = ctrl_pn,
    track_diagnostics = FALSE,
    cfg = solver_cfg
  )
  pg_raw <- run_pg_path(
    data_list = data_list,
    ctrl = ctrl_pg,
    cfg = solver_cfg
  )

  pn <- lapply(pn_raw, convert_legacy_fit_to_estimator, x_bar = train$x_bar)
  pg <- lapply(pg_raw, convert_legacy_fit_to_estimator, x_bar = train$x_bar)

  list(
    lambda_path = lambda_path,
    pn_raw = pn_raw,
    pg_raw = pg_raw,
    pn = pn,
    pg = pg
  )
}

fit_centered_scr_paths <- function(train, solver_cfg, study_cfg, lambda_path_override = NULL) {
  lambda_path <- if (is.null(lambda_path_override)) {
    build_centered_scr_lambda_path(train$Xc, train$Yc, study_cfg$K, study_cfg$ratio_lambda)
  } else {
    lambda_path_override
  }
  data_list <- build_centered_scr_data_list(train, lambda_path, solver_cfg)
  ctrl_pn <- build_solver_ctrl(lambda_path, solver_cfg, algorithm = "pn")
  ctrl_pg <- build_solver_ctrl(lambda_path, solver_cfg, algorithm = "pg")

  pn_raw <- run_centered_pn_path(
    data_list = data_list,
    ctrl = ctrl_pn,
    cfg = solver_cfg
  )
  pg_raw <- run_centered_pg_path(
    data_list = data_list,
    ctrl = ctrl_pg,
    cfg = solver_cfg
  )

  pn <- lapply(pn_raw, convert_centered_fit_to_estimator, x_bar = train$x_bar, y_bar = train$y_bar)
  pg <- lapply(pg_raw, convert_centered_fit_to_estimator, x_bar = train$x_bar, y_bar = train$y_bar)

  list(
    lambda_path = lambda_path,
    data_list = data_list,
    pn_raw = pn_raw,
    pg_raw = pg_raw,
    pn = pn,
    pg = pg
  )
}

fit_legacy_scr_algorithm_path <- function(train, solver_cfg, study_cfg, algorithm = c("pn", "pg"), lambda_path_override = NULL) {
  algorithm <- match.arg(algorithm)
  lambda_path <- if (is.null(lambda_path_override)) {
    build_scr_lambda_path(train$X_aug, train$Y, study_cfg$K, study_cfg$ratio_lambda)
  } else {
    lambda_path_override
  }
  data_list <- build_scr_data_list(train, lambda_path, solver_cfg)
  ctrl <- build_solver_ctrl(lambda_path, solver_cfg, algorithm = algorithm)

  raw_path <- if (identical(algorithm, "pn")) {
    run_pn_path(
      data_list = data_list,
      ctrl = ctrl,
      track_diagnostics = FALSE,
      cfg = solver_cfg
    )
  } else {
    run_pg_path(
      data_list = data_list,
      ctrl = ctrl,
      cfg = solver_cfg
    )
  }

  est_path <- lapply(raw_path, convert_legacy_fit_to_estimator, x_bar = train$x_bar)
  list(
    lambda_path = lambda_path,
    data_list = data_list,
    raw_path = raw_path,
    est_path = est_path
  )
}

fit_centered_scr_algorithm_path <- function(train, solver_cfg, study_cfg, algorithm = c("pn", "pg", "pn_pg"), lambda_path_override = NULL) {
  algorithm <- match.arg(algorithm)
  lambda_path <- if (is.null(lambda_path_override)) {
    build_centered_scr_lambda_path(train$Xc, train$Yc, study_cfg$K, study_cfg$ratio_lambda)
  } else {
    lambda_path_override
  }
  data_list <- build_centered_scr_data_list(train, lambda_path, solver_cfg)
  ctrl <- build_solver_ctrl(lambda_path, solver_cfg, algorithm = algorithm)

  raw_path <- if (identical(algorithm, "pn")) {
    run_centered_pn_path(
      data_list = data_list,
      ctrl = ctrl,
      cfg = solver_cfg
    )
  } else if (identical(algorithm, "pn_pg")) {
    run_centered_pn_pg_path(
      data_list = data_list,
      ctrl = ctrl,
      cfg = solver_cfg
    )
  } else {
    run_centered_pg_path(
      data_list = data_list,
      ctrl = ctrl,
      cfg = solver_cfg
    )
  }

  est_path <- lapply(raw_path, convert_centered_fit_to_estimator, x_bar = train$x_bar, y_bar = train$y_bar)
  list(
    lambda_path = lambda_path,
    data_list = data_list,
    raw_path = raw_path,
    est_path = est_path
  )
}

##  Sparse study configuration and orchestration
## =========================================================

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

safe_se <- function(x) {
  x <- x[is.finite(x)]
  n <- length(x)
  if (n <= 1) return(NA_real_)
  stats::sd(x) / sqrt(n)
}

build_sparse_study_config <- function() {
  list(
    seed = get_env_numeric("SPARSE_SEED", 20260312L, integer = TRUE),
    n_train = get_env_numeric("SPARSE_N_TRAIN", 1000L, integer = TRUE),
    n_test = get_env_numeric("SPARSE_N_TEST", 1000L, integer = TRUE),
    p = get_env_numeric("SPARSE_P", 50L, integer = TRUE),
    q = get_env_numeric("SPARSE_Q", 50L, integer = TRUE),
    K = get_env_numeric("SPARSE_PATH_LEN", 60L, integer = TRUE),
    ratio_lambda = get_env_numeric("SPARSE_RATIO_LAMBDA", 1e-4),
    R_main = get_env_numeric("SPARSE_R_MAIN", 1000L, integer = TRUE),
    R_roc = get_env_numeric("SPARSE_R_ROC", 10L, integer = TRUE),
    support_thresh = get_env_numeric("SPARSE_SUPPORT_THRESH", 1e-8),
    center_X = TRUE,
    gamma_sparsity = get_env_numeric("SPARSE_GAMMA_SPARSITY", 0.05),
    gamma_mag = c(1, 2),
    gamma_signed = TRUE,
    intercept_mode = "all_nonzero",
    intercept_mag = c(1, 2),
    intercept_signed = TRUE,
    omega_kappa = get_env_numeric("SPARSE_OMEGA_KAPPA", 60),
    omega_sparsity = get_env_numeric("SPARSE_OMEGA_SPARSITY", 0.05),
    omega_base_val = get_env_numeric("SPARSE_OMEGA_BASE", 0.5),
    checkpoint_every = get_env_numeric("SPARSE_CHECKPOINT_EVERY", 10L, integer = TRUE)
  )
}

parse_integer_csv <- function(raw, default) {
  parts <- trimws(unlist(strsplit(raw, ",", fixed = TRUE)))
  parts <- parts[nzchar(parts)]
  vals <- suppressWarnings(as.integer(parts))
  vals <- vals[is.finite(vals) & !is.na(vals) & vals > 0L]
  if (length(vals) == 0L) default else vals
}

parse_numeric_csv <- function(raw, default) {
  parts <- trimws(unlist(strsplit(raw, ",", fixed = TRUE)))
  parts <- parts[nzchar(parts)]
  vals <- suppressWarnings(as.numeric(parts))
  vals <- vals[is.finite(vals) & !is.na(vals) & vals > 0]
  if (length(vals) == 0L) default else vals
}

build_solver_benchmark_config <- function() {
  list(
    skip = as.logical(get_env_numeric("SPARSE_SKIP_SOLVER_BENCHMARK", 0L, integer = TRUE) > 0),
    skip_kappa_tol_benchmark = as.logical(get_env_numeric("SPARSE_SKIP_KAPPA_TOL_BENCHMARK", 0L, integer = TRUE) > 0),
    seed = get_env_numeric("SPARSE_BENCHMARK_SEED", 20251025L, integer = TRUE),
    n = get_env_numeric("SPARSE_BENCHMARK_N", 1000L, integer = TRUE),
    p = get_env_numeric("SPARSE_BENCHMARK_P", 50L, integer = TRUE),
    q = get_env_numeric("SPARSE_BENCHMARK_Q", 50L, integer = TRUE),
    K = get_env_numeric("SPARSE_BENCHMARK_PATH_LEN", 60L, integer = TRUE),
    ratio_lambda = get_env_numeric("SPARSE_BENCHMARK_RATIO_LAMBDA", 1e-4),
    beta_sparsity = get_env_numeric("SPARSE_BENCHMARK_BETA_SPARSITY", 0.05),
    beta_mag = c(1, 2),
    beta_signed = TRUE,
    alpha_zero = TRUE,
    omega_kappa = get_env_numeric("SPARSE_BENCHMARK_OMEGA_KAPPA", 60),
    omega_kappa_grid = parse_integer_csv(
      Sys.getenv("SPARSE_BENCHMARK_OMEGA_KAPPAS", unset = "2,10,100"),
      default = c(2L, 10L, 100L)
    ),
    omega_sparsity = get_env_numeric("SPARSE_BENCHMARK_OMEGA_SPARSITY", 0.05),
    omega_base_val = get_env_numeric("SPARSE_BENCHMARK_OMEGA_BASE", 0.5),
    pn_solver_tol = get_env_numeric("SPARSE_BENCHMARK_PN_SOLVER_TOL", 1e-4),
    pn_outer_maxit = get_env_numeric("SPARSE_BENCHMARK_PN_OUTER_MAXIT", 50L, integer = TRUE),
    pn_aggressive_omega_maxit = get_env_numeric("SPARSE_BENCHMARK_PN_AGGRESSIVE_OMEGA_MAXIT", 1L, integer = TRUE),
    pn_aggressive_omega_tol = get_env_numeric("SPARSE_BENCHMARK_PN_AGGRESSIVE_OMEGA_TOL", 1e-4),
    pn_super_aggressive_sub_maxit = get_env_numeric("SPARSE_BENCHMARK_PN_SUPER_AGGRESSIVE_SUB_MAXIT", 100L, integer = TRUE),
    pn_super_aggressive_omega_maxit = get_env_numeric("SPARSE_BENCHMARK_PN_SUPER_AGGRESSIVE_OMEGA_MAXIT", 1L, integer = TRUE),
    pn_super_aggressive_omega_tol = get_env_numeric("SPARSE_BENCHMARK_PN_SUPER_AGGRESSIVE_OMEGA_TOL", 1e-4),
    pg_solver_tols = parse_numeric_csv(
      Sys.getenv("SPARSE_BENCHMARK_PG_SOLVER_TOLS", unset = "1e-4,1e-5,1e-6"),
      default = c(1e-4, 1e-5, 1e-6)
    ),
    pg_single_outer_maxit = get_env_numeric("SPARSE_BENCHMARK_PG_SINGLE_OUTER_MAXIT", 1000L, integer = TRUE),
    pg_single_min_iter = get_env_numeric("SPARSE_BENCHMARK_PG_SINGLE_MIN_ITER", 10L, integer = TRUE),
    pg_single_omega_maxit = get_env_numeric("SPARSE_BENCHMARK_PG_SINGLE_OMEGA_MAXIT", 200L, integer = TRUE),
    pg_single_omega_tol = get_env_numeric("SPARSE_BENCHMARK_PG_SINGLE_OMEGA_TOL", 1e-4),
    pg_single_solver_tol = get_env_numeric("SPARSE_BENCHMARK_PG_SINGLE_SOLVER_TOL", 1e-4),
    pg_aggressive_outer_maxit = get_env_numeric("SPARSE_BENCHMARK_PG_AGGRESSIVE_OUTER_MAXIT", 5000L, integer = TRUE),
    pg_aggressive_min_iter = get_env_numeric("SPARSE_BENCHMARK_PG_AGGRESSIVE_MIN_ITER", 10L, integer = TRUE),
    pg_aggressive_omega_maxit = get_env_numeric("SPARSE_BENCHMARK_PG_AGGRESSIVE_OMEGA_MAXIT", 1L, integer = TRUE),
    pg_aggressive_omega_tol = get_env_numeric("SPARSE_BENCHMARK_PG_AGGRESSIVE_OMEGA_TOL", 1e-4),
    pg_aggressive_solver_tol = get_env_numeric("SPARSE_BENCHMARK_PG_AGGRESSIVE_SOLVER_TOL", 1e-4),
    pg_budgets = parse_integer_csv(
      Sys.getenv("SPARSE_BENCHMARK_PG_BUDGETS", unset = "1000,10000"),
      default = c(1000L, 10000L)
    )
  )
}

build_pg_target_diagnostic_config <- function() {
  ref_generation <- tolower(Sys.getenv("SPARSE_DIAG_PN_REF_GENERATION", unset = "new"))
  if (!ref_generation %in% c("new", "legacy")) ref_generation <- "new"
  list(
    skip = as.logical(get_env_numeric("SPARSE_SKIP_PG_TARGET_DIAGNOSTIC", 1L, integer = TRUE) > 0),
    omega_kappa_grid = parse_integer_csv(
      Sys.getenv("SPARSE_DIAG_PG_TARGET_KAPPAS", unset = "2,10"),
      default = c(2L, 10L)
    ),
    pg_maxit = get_env_numeric("SPARSE_DIAG_PG_MAXIT", 200L, integer = TRUE),
    max_iter_omega_prox = get_env_numeric("SPARSE_DIAG_MAX_ITER_OMEGA_PROX", 200L, integer = TRUE),
    omega_prox_tol = get_env_numeric("SPARSE_DIAG_OMEGA_PROX_TOL", 1e-4),
    target_relaxation = get_env_numeric("SPARSE_DIAG_TARGET_RELAXATION", 1e-4),
    dual_gap_tol_multiplier = max(get_env_numeric("SPARSE_DIAG_DUAL_GAP_TOL_MULTIPLIER", 1), 1),
    pn_ref_generation = ref_generation,
    output_prefix = Sys.getenv("SPARSE_DIAG_OUTPUT_PREFIX", unset = "solver_pg_target_diag")
  )
}

scale_pg_dual_gap_tol <- function(cfg, multiplier) {
  out <- cfg
  mult <- if (is.finite(multiplier) && !is.na(multiplier) && multiplier > 0) multiplier else 1
  if (identical(out$omega_prox_admm_pg$stop_mode, "duality_gap")) {
    out$omega_prox_admm_pg$tol_Omega_ADMM <- out$omega_prox_admm_pg$tol_Omega_ADMM * mult
  }
  out
}

configure_solver_cfg <- function(cfg, n_obs, p, q, K, ratio_lambda, duality_gap_defaults = TRUE) {
  solver_tol <- get_env_numeric("SPARSE_SOLVER_TOL", cfg$outer_pn$tol_PN_sub)
  solver_maxit <- get_env_numeric("SPARSE_SOLVER_MAXIT", cfg$outer_pn$max_iter, integer = TRUE)
  pn_maxit <- get_env_numeric("SPARSE_PN_MAXIT", solver_maxit, integer = TRUE)
  pg_maxit <- get_env_numeric("SPARSE_PG_MAXIT", solver_maxit, integer = TRUE)
  pg_min_iter <- get_env_numeric("SPARSE_PG_MIN_ITER", min(100L, pg_maxit), integer = TRUE)

  cfg$simulation$n <- n_obs
  cfg$simulation$p <- p
  cfg$simulation$q <- q
  cfg$lambda_path$path_len <- K
  cfg$lambda_path$ratio_lambda <- ratio_lambda

  cfg$outer_pn$max_iter <- as.integer(max(1L, pn_maxit))
  cfg$outer_pn$tol_PN_sub <- solver_tol
  cfg$outer_pn$stop_modes <- "relative_change"
  cfg$outer_pn$stop_logic <- "any"
  cfg$outer_pn$progress_every <- as.integer(max(1L, get_env_numeric("SPARSE_PN_PROGRESS_EVERY", 10000L, integer = TRUE)))

  cfg$outer_pg$max_iter <- as.integer(max(1L, pg_maxit))
  cfg$outer_pg$min_iter <- as.integer(max(0L, min(pg_min_iter, cfg$outer_pg$max_iter)))
  cfg$outer_pg$tol_PG_sub <- solver_tol
  cfg$outer_pg$tol_obj <- solver_tol
  cfg$outer_pg$tol_gm <- solver_tol
  cfg$outer_pg$stop_modes <- "relative_change"
  cfg$outer_pg$stop_logic <- "any"
  cfg$outer_pg$l2_norm_tol <- solver_tol

  cfg$pn_subproblem_admm$max_iter <- as.integer(max(1L, get_env_numeric("SPARSE_PN_SUB_MAXIT", cfg$pn_subproblem_admm$max_iter, integer = TRUE)))
  cfg$omega_prox_admm_pg$max_iter <- as.integer(max(1L, get_env_numeric("SPARSE_OMEGA_ADMM_MAXIT_PG", cfg$omega_prox_admm_pg$max_iter, integer = TRUE)))
  cfg$omega_prox_admm_pn$max_iter <- as.integer(max(1L, get_env_numeric("SPARSE_OMEGA_ADMM_MAXIT_PN", cfg$omega_prox_admm_pn$max_iter, integer = TRUE)))

  cfg$omega_prox_admm_pg$tol_Omega_ADMM <- get_env_numeric("SPARSE_OMEGA_ADMM_TOL_PG", cfg$omega_prox_admm_pg$tol_Omega_ADMM)
  cfg$omega_prox_admm_pn$tol_Omega_ADMM <- get_env_numeric("SPARSE_OMEGA_ADMM_TOL_PN", cfg$omega_prox_admm_pn$tol_Omega_ADMM)

  if (duality_gap_defaults) {
    cfg$pn_subproblem_admm$stop_mode <- "duality_gap"
    cfg$omega_prox_admm_pg$stop_mode <- "duality_gap"
    cfg$omega_prox_admm_pn$stop_mode <- "duality_gap"
    cfg$pg_target$target_eps <- max(get_env_numeric("PG_TARGET_EPS", 0), 0)
  } else {
    cfg$pn_subproblem_admm$stop_mode <- "residual_plus_proxy"
    cfg$omega_prox_admm_pg$stop_mode <- "current"
    cfg$omega_prox_admm_pn$stop_mode <- "duality_gap"
  }

  set_numeric_controls(cfg)
  cfg
}

build_solver_config <- function(study_cfg) {
  configure_solver_cfg(
    cfg = get_default_sim_config(),
    n_obs = study_cfg$n_train,
    p = study_cfg$p,
    q = study_cfg$q,
    K = study_cfg$K,
    ratio_lambda = study_cfg$ratio_lambda,
    duality_gap_defaults = TRUE
  )
}

build_legacy_solver_config <- function(cfg_obj) {
  n_obs <- if (!is.null(cfg_obj$n_train)) cfg_obj$n_train else cfg_obj$n
  configure_solver_cfg(
    cfg = get_default_sim_config(),
    n_obs = n_obs,
    p = cfg_obj$p,
    q = cfg_obj$q,
    K = cfg_obj$K,
    ratio_lambda = cfg_obj$ratio_lambda,
    duality_gap_defaults = FALSE
  )
}

resolve_mrce_force_cran <- function() {
  as.logical(get_env_numeric("MERLIN_MRCE_FORCE_CRAN", 0L, integer = TRUE) > 0L)
}

resolve_mrce_requested_version <- function() {
  version <- Sys.getenv("MERLIN_MRCE_VERSION", unset = "2.4")
  if (!nzchar(version)) "2.4" else version
}

resolve_mrce_requested_lib_dir <- function(version = resolve_mrce_requested_version()) {
  lib_dir <- Sys.getenv("MERLIN_MRCE_LIB_DIR", unset = "")
  if (nzchar(lib_dir)) {
    return(lib_dir)
  }
  file.path(SCRIPT_DIR, "cran_r_libs", sprintf("MRCE_%s", version))
}

resolve_mrce_tarball_candidates <- function(version = resolve_mrce_requested_version()) {
  override_url <- Sys.getenv("MERLIN_MRCE_TARBALL_URL", unset = "")
  candidates <- c(
    override_url,
    sprintf("https://cran.r-project.org/src/contrib/MRCE_%s.tar.gz", version),
    sprintf("https://cran.r-project.org/src/contrib/Archive/MRCE/MRCE_%s.tar.gz", version)
  )
  unique(candidates[nzchar(candidates)])
}

package_description_safe <- function(pkg, lib.loc = NULL) {
  desc <- tryCatch(
    suppressWarnings(utils::packageDescription(pkg, lib.loc = lib.loc)),
    error = function(e) NULL
  )
  if (is.list(desc)) desc else NULL
}

find_package_safe <- function(pkg, lib.loc = NULL) {
  tryCatch(
    find.package(pkg, lib.loc = lib.loc, quiet = TRUE),
    error = function(e) ""
  )
}

is_cran_mrce_desc <- function(desc, version) {
  is.list(desc) &&
    identical(desc$Package, "MRCE") &&
    identical(desc$Version, version) &&
    identical(desc$Repository, "CRAN")
}

download_mrce_tarball <- function(version, download_dir) {
  dir.create(download_dir, recursive = TRUE, showWarnings = FALSE)
  errors <- character()
  for (url in resolve_mrce_tarball_candidates(version)) {
    dest <- file.path(download_dir, basename(url))
    if (file.exists(dest)) unlink(dest, force = TRUE)
    ok <- tryCatch({
      suppressWarnings(utils::download.file(url, destfile = dest, mode = "wb", quiet = TRUE))
      file.exists(dest) && isTRUE(file.info(dest)$size > 0)
    }, error = function(e) {
      errors <<- c(errors, sprintf("%s :: %s", url, conditionMessage(e)))
      FALSE
    })
    if (isTRUE(ok)) {
      return(list(url = url, path = dest))
    }
  }
  stop(sprintf(
    "Failed to download MRCE %s from CRAN candidates. Details: %s",
    version,
    paste(errors, collapse = " | ")
  ))
}

install_cran_mrce_into_lib <- function(lib_dir, version) {
  download_dir <- file.path(lib_dir, "downloads")
  tarball <- download_mrce_tarball(version, download_dir)
  install_ok <- tryCatch({
    utils::install.packages(
      pkgs = tarball$path,
      repos = NULL,
      type = "source",
      lib = lib_dir,
      quiet = TRUE
    )
    TRUE
  }, error = function(e) {
    stop(sprintf("Failed to install MRCE %s from %s: %s", version, tarball$url, conditionMessage(e)))
  })
  if (!isTRUE(install_ok)) {
    stop(sprintf("Failed to install MRCE %s from %s.", version, tarball$url))
  }
  tarball
}

ensure_cran_mrce_package <- function(version = resolve_mrce_requested_version(),
                                     lib_dir = resolve_mrce_requested_lib_dir(version)) {
  dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)
  lib_dir_norm <- normalizePath(lib_dir, winslash = "/", mustWork = TRUE)
  desc <- package_description_safe("MRCE", lib.loc = lib_dir_norm)
  pkg_path <- find_package_safe("MRCE", lib.loc = lib_dir_norm)
  reused_existing <- is_cran_mrce_desc(desc, version) &&
    nzchar(pkg_path) &&
    startsWith(normalizePath(pkg_path, winslash = "/", mustWork = TRUE), lib_dir_norm)
  tarball <- NULL
  if (!reused_existing) {
    tarball <- install_cran_mrce_into_lib(lib_dir_norm, version)
    desc <- package_description_safe("MRCE", lib.loc = lib_dir_norm)
    pkg_path <- find_package_safe("MRCE", lib.loc = lib_dir_norm)
  }
  if (!is_cran_mrce_desc(desc, version)) {
    stop(sprintf(
      "Dedicated MRCE library does not contain CRAN MRCE %s. Found version=%s repository=%s.",
      version,
      if (!is.null(desc$Version)) desc$Version else "NA",
      if (!is.null(desc$Repository)) desc$Repository else "NA"
    ))
  }
  if (!nzchar(pkg_path)) {
    stop(sprintf("MRCE %s was not found in the dedicated library %s.", version, lib_dir_norm))
  }
  list(
    version = version,
    lib_dir = lib_dir_norm,
    package_path = normalizePath(pkg_path, winslash = "/", mustWork = TRUE),
    tarball_url = if (!is.null(tarball)) tarball$url else NA_character_,
    tarball_path = if (!is.null(tarball)) normalizePath(tarball$path, winslash = "/", mustWork = TRUE) else NA_character_,
    install_status = if (!is.null(tarball)) "installed" else "reused_existing"
  )
}

build_mrce_provenance <- function(desc, namespace_path, package_path,
                                  force_cran, requested_version,
                                  requested_lib_dir, install_info = NULL) {
  list(
    force_cran_requested = force_cran,
    requested_version = requested_version,
    requested_lib_dir = requested_lib_dir,
    version = if (!is.null(desc$Version)) desc$Version else NA_character_,
    repository = if (!is.null(desc$Repository)) desc$Repository else NA_character_,
    package_path = package_path,
    namespace_path = namespace_path,
    install_status = if (!is.null(install_info$install_status)) install_info$install_status else "system",
    source_url = if (!is.null(install_info$tarball_url)) install_info$tarball_url else Sys.getenv("MERLIN_MRCE_TARBALL_URL", unset = NA_character_),
    tarball_path = if (!is.null(install_info$tarball_path)) install_info$tarball_path else NA_character_,
    built = if (!is.null(desc$Built)) desc$Built else NA_character_,
    packaged = if (!is.null(desc$Packaged)) desc$Packaged else NA_character_
  )
}

load_mrce_fun <- function() {
  force_cran <- resolve_mrce_force_cran()
  requested_version <- resolve_mrce_requested_version()
  requested_lib_dir <- resolve_mrce_requested_lib_dir(requested_version)

  install_info <- NULL
  lib_loc <- NULL

  if (isTRUE(force_cran)) {
    install_info <- ensure_cran_mrce_package(requested_version, requested_lib_dir)
    lib_loc <- install_info$lib_dir
    .libPaths(unique(c(lib_loc, .libPaths())))
    if ("MRCE" %in% loadedNamespaces()) {
      loaded_path <- tryCatch(getNamespaceInfo(asNamespace("MRCE"), "path"), error = function(e) "")
      if (!startsWith(normalizePath(loaded_path, winslash = "/", mustWork = FALSE), lib_loc)) {
        try(unloadNamespace("MRCE"), silent = TRUE)
      }
    }
  } else if (!requireNamespace("MRCE", quietly = TRUE)) {
    stop("Package 'MRCE' is required. Install or make it available in this R environment.")
  }

  ns <- if (isTRUE(force_cran)) {
    loadNamespace("MRCE", lib.loc = lib_loc)
  } else {
    loadNamespace("MRCE")
  }
  namespace_path <- normalizePath(getNamespaceInfo(ns, "path"), winslash = "/", mustWork = TRUE)
  package_path <- if (isTRUE(force_cran)) {
    install_info$package_path
  } else {
    normalizePath(find.package("MRCE"), winslash = "/", mustWork = TRUE)
  }
  desc <- if (isTRUE(force_cran)) {
    package_description_safe("MRCE", lib.loc = lib_loc)
  } else {
    package_description_safe("MRCE")
  }

  if (isTRUE(force_cran)) {
    if (!is_cran_mrce_desc(desc, requested_version)) {
      stop(sprintf(
        "Forced CRAN MRCE check failed: expected version %s from CRAN, found version=%s repository=%s.",
        requested_version,
        if (!is.null(desc$Version)) desc$Version else "NA",
        if (!is.null(desc$Repository)) desc$Repository else "NA"
      ))
    }
    if (!startsWith(namespace_path, install_info$lib_dir) || !startsWith(package_path, install_info$lib_dir)) {
      stop(sprintf(
        "Forced CRAN MRCE check failed: namespace path %s is outside dedicated library %s.",
        namespace_path, install_info$lib_dir
      ))
    }
  }

  fun <- getExportedValue("MRCE", "mrce")
  attr(fun, "provenance") <- build_mrce_provenance(
    desc = desc,
    namespace_path = namespace_path,
    package_path = package_path,
    force_cran = force_cran,
    requested_version = requested_version,
    requested_lib_dir = requested_lib_dir,
    install_info = install_info
  )
  fun
}

sanitize_omega <- function(Omega, eig_floor = 1e-8) {
  O <- symmetrize(Omega)
  if (any(!is.finite(O))) {
    return(matrix(NA_real_, nrow(O), ncol(O)))
  }
  clip_eig(O, eps = eig_floor)
}

generate_truth <- function(seed_truth, cfg) {
  set.seed(seed_truth)
  p_aug <- cfg$p + 1L
  gamma_aug_true <- generate_sparse_gamma(
    p_aug = p_aug,
    q = cfg$q,
    sparsity = cfg$gamma_sparsity,
    mag_range = cfg$gamma_mag,
    intercept_mode = cfg$intercept_mode,
    intercept_mag = cfg$intercept_mag,
    intercept_signed = cfg$intercept_signed,
    signed = cfg$gamma_signed
  )
  Omega_true <- generate_sparse_omega(
    q = cfg$q,
    kappa_target = cfg$omega_kappa,
    offdiag_prob = cfg$omega_sparsity,
    base_val = cfg$omega_base_val
  )
  Omega_true <- sanitize_omega(Omega_true)
  Oinv_true <- safe_inv_psd(Omega_true)
  alpha_true <- gamma_aug_true[1, , drop = FALSE] %*% Oinv_true
  beta_true <- gamma_aug_true[-1, , drop = FALSE] %*% Oinv_true
  gamma_centered_true <- beta_true %*% Omega_true
  list(
    gamma = gamma_aug_true,
    gamma_centered = gamma_centered_true,
    Omega = Omega_true,
    Oinv = Oinv_true,
    alpha = alpha_true,
    B = beta_true,
    truth_record = make_truth_record(alpha_true, beta_true, Omega_true)
  )
}

generate_dataset_from_truth <- function(seed_data, truth, n, p, q, center_X = TRUE) {
  set.seed(seed_data)
  X_draw <- matrix(rnorm(n * p), nrow = n, ncol = p)
  X_raw <- if (isTRUE(center_X)) scale(X_draw, center = TRUE, scale = FALSE) else X_draw
  x_bar <- matrix(colMeans(X_raw), nrow = 1L)
  Xc <- scale(X_raw, center = TRUE, scale = FALSE)
  E <- MASS::mvrnorm(n = n, mu = rep(0, q), Sigma = truth$Oinv)
  Y_raw <- matrix(1, n, 1) %*% truth$alpha + X_raw %*% truth$B + E
  y_bar <- matrix(colMeans(Y_raw), nrow = 1L)
  Yc <- scale(Y_raw, center = TRUE, scale = FALSE)
  list(
    X_raw = X_raw,
    Y_raw = Y_raw,
    Xc = Xc,
    Yc = Yc,
    x_bar = x_bar,
    y_bar = y_bar,
    X_aug = cbind(1, Xc),
    Y = Y_raw
  )
}

generate_benchmark_truth <- function(seed_truth, cfg) {
  set.seed(seed_truth)
  beta_true <- matrix(0, cfg$p, cfg$q)
  nnz_per_col <- max(1L, round(cfg$beta_sparsity * cfg$p))
  for (j in seq_len(cfg$q)) {
    active <- sample(seq_len(cfg$p), nnz_per_col)
    vals <- runif(nnz_per_col, min(cfg$beta_mag), max(cfg$beta_mag))
    if (isTRUE(cfg$beta_signed)) {
      vals <- vals * sample(c(-1, 1), nnz_per_col, replace = TRUE)
    }
    beta_true[active, j] <- vals
  }
  alpha_true <- matrix(0, nrow = 1L, ncol = cfg$q)
  if (!isTRUE(cfg$alpha_zero)) {
    alpha_true <- matrix(runif(cfg$q, -1, 1), nrow = 1L)
  }
  Omega_true <- generate_sparse_omega(
    q = cfg$q,
    kappa_target = cfg$omega_kappa,
    offdiag_prob = cfg$omega_sparsity,
    base_val = cfg$omega_base_val
  )
  Omega_true <- sanitize_omega(Omega_true)
  Oinv_true <- safe_inv_psd(Omega_true)
  list(
    alpha = alpha_true,
    beta = beta_true,
    gamma_centered = beta_true %*% Omega_true,
    Omega = Omega_true,
    Oinv = Oinv_true,
    truth_record = make_truth_record(alpha_true, beta_true, Omega_true)
  )
}

generate_benchmark_dataset <- function(seed_data, truth, n, p, q) {
  set.seed(seed_data)
  X_raw <- matrix(rnorm(n * p), nrow = n, ncol = p)
  E <- MASS::mvrnorm(n = n, mu = rep(0, q), Sigma = truth$Oinv)
  Y_raw <- matrix(1, n, 1) %*% truth$alpha + X_raw %*% truth$beta + E
  x_bar <- matrix(colMeans(X_raw), nrow = 1L)
  y_bar <- matrix(colMeans(Y_raw), nrow = 1L)
  Xc <- scale(X_raw, center = TRUE, scale = FALSE)
  Yc <- scale(Y_raw, center = TRUE, scale = FALSE)
  list(
    X_raw = X_raw,
    Y_raw = Y_raw,
    Xc = Xc,
    Yc = Yc,
    x_bar = x_bar,
    y_bar = y_bar,
    X_aug = cbind(1, Xc),
    Y = Y_raw
  )
}

build_scr_lambda_path <- function(X_aug, Y, K, ratio_lambda) {
  n <- nrow(X_aug)
  Sxy <- crossprod(X_aug, Y) / n
  Syy <- crossprod(Y) / n

  lambda_gamma_0 <- 2 * max(abs(Sxy[-1, , drop = FALSE]))
  tmp_off <- Syy - diag(diag(Syy))
  lambda_Omega_0 <- 2 * max(abs(tmp_off))

  lambda_gamma_0 <- ifelse(is.finite(lambda_gamma_0) && lambda_gamma_0 > 0, lambda_gamma_0, 1)
  lambda_Omega_0 <- ifelse(is.finite(lambda_Omega_0) && lambda_Omega_0 > 0, lambda_Omega_0, 1)

  lambda_gamma_seq <- exp(seq(log(lambda_gamma_0), log(lambda_gamma_0 * ratio_lambda), length.out = K))
  lambda_Omega_seq <- exp(seq(log(lambda_Omega_0), log(lambda_Omega_0 * ratio_lambda), length.out = K))

  data.frame(
    step = seq_len(K),
    lambda_gamma = lambda_gamma_seq,
    lambda_Omega = lambda_Omega_seq
  )
}

build_mrce_lambda_path <- function(X_raw, Y_raw, K, ratio_lambda) {
  n <- nrow(X_raw)
  Xc <- scale(X_raw, center = TRUE, scale = FALSE)
  Yc <- scale(Y_raw, center = TRUE, scale = FALSE)
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n

  lambda_beta_0 <- 2 * max(abs(Sxy))
  tmp_off <- Syy - diag(diag(Syy))
  lambda_Omega_0 <- 2 * max(abs(tmp_off))

  lambda_beta_0 <- ifelse(is.finite(lambda_beta_0) && lambda_beta_0 > 0, lambda_beta_0, 1)
  lambda_Omega_0 <- ifelse(is.finite(lambda_Omega_0) && lambda_Omega_0 > 0, lambda_Omega_0, 1)

  lambda_beta_seq <- exp(seq(log(lambda_beta_0), log(lambda_beta_0 * ratio_lambda), length.out = K))
  lambda_Omega_seq <- exp(seq(log(lambda_Omega_0), log(lambda_Omega_0 * ratio_lambda), length.out = K))

  data.frame(
    step = seq_len(K),
    lambda_beta = lambda_beta_seq,
    lambda_Omega = lambda_Omega_seq
  )
}

build_scr_data_list <- function(train, lambda_path, solver_cfg) {
  n <- nrow(train$X_aug)
  Sxx <- crossprod(train$X_aug) / n
  Sxy <- crossprod(train$X_aug, train$Y) / n
  Syy <- crossprod(train$Y) / n
  init <- compute_null_corner_init(
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    unpenalized = 1L,
    eps = solver_cfg$numerics$null_corner_eps
  )
  list(
    X = train$X_aug,
    Y = train$Y,
    lambda_path = lambda_path,
    gamma_init = init$gamma,
    Omega_init = init$Omega,
    Sxx = Sxx,
    Sxy = Sxy,
    Syy = Syy,
    n = n
  )
}

build_solver_ctrl <- function(lambda_path, solver_cfg, algorithm = c("pn", "pg", "pn_pg")) {
  algorithm <- match.arg(algorithm)
  use_pn_outer <- identical(algorithm, "pn") || identical(algorithm, "pn_pg")
  list(
    lambda = list(
      gamma = lambda_path$lambda_gamma[1],
      Omega = lambda_path$lambda_Omega[1]
    ),
    maxit = if (use_pn_outer) solver_cfg$outer_pn$max_iter else solver_cfg$outer_pg$max_iter,
    min_iter = solver_cfg$outer_pg$min_iter,
    tol = if (use_pn_outer) solver_cfg$outer_pn$tol_PN_sub else solver_cfg$outer_pg$tol_PG_sub,
    L0 = solver_cfg$outer_pg$L0,
    stop_modes = if (use_pn_outer) solver_cfg$outer_pn$stop_modes else solver_cfg$outer_pg$stop_modes,
    stop_logic = if (use_pn_outer) solver_cfg$outer_pn$stop_logic else solver_cfg$outer_pg$stop_logic,
    l2_norm_tol = solver_cfg$outer_pg$l2_norm_tol
  )
}

override_outer_solver_tol <- function(solver_cfg, algorithm = c("pn", "pg"), tol) {
  algorithm <- match.arg(algorithm)
  cfg <- solver_cfg
  if (identical(algorithm, "pn")) {
    cfg$outer_pn$tol_PN_sub <- tol
    cfg$outer_pn$stop_modes <- "relative_change"
    cfg$outer_pn$stop_logic <- "any"
  } else {
    cfg$outer_pg$tol_PG_sub <- tol
    cfg$outer_pg$tol_obj <- tol
    cfg$outer_pg$tol_gm <- tol
    cfg$outer_pg$l2_norm_tol <- tol
    cfg$outer_pg$stop_modes <- "relative_change"
    cfg$outer_pg$stop_logic <- "any"
  }
  cfg
}

format_solver_tol <- function(tol) {
  out <- sprintf("%.0e", tol)
  out <- gsub("e\\+0*", "e+", out)
  out <- gsub("e-0*", "e-", out)
  out
}

fit_mrce_path_1d <- function(train, lambda_path_mrce, mrce_fun, cfg_solver) {
  p <- ncol(train$X_raw)
  q <- ncol(train$Y_raw)
  mrce_formals <- formals(mrce_fun)
  mrce_default_numeric <- function(arg_name, fallback, integer = FALSE) {
    val <- suppressWarnings(as.numeric(mrce_formals[[arg_name]]))
    if (!is.finite(val) || is.na(val)) {
      val <- fallback
    }
    if (integer) {
      as.integer(max(1L, round(val)))
    } else {
      val
    }
  }

  mrce_maxit_out <- as.integer(max(1L, get_env_numeric(
    "MERLIN_MRCE_MAXIT_OUT",
    mrce_default_numeric("maxit.out", 1000L, integer = TRUE),
    integer = TRUE
  )))
  mrce_maxit_in <- as.integer(max(1L, get_env_numeric(
    "MERLIN_MRCE_MAXIT_IN",
    mrce_default_numeric("maxit.in", 1000L, integer = TRUE),
    integer = TRUE
  )))
  mrce_tol_out <- get_env_numeric(
    "MERLIN_MRCE_TOL_OUT",
    mrce_default_numeric("tol.out", 1e-8)
  )
  mrce_tol_in <- get_env_numeric(
    "MERLIN_MRCE_TOL_IN",
    mrce_default_numeric("tol.in", 1e-8)
  )
  mrce_cov_maxit <- as.integer(max(1L, get_env_numeric(
    "MERLIN_MRCE_COV_MAXIT",
    mrce_default_numeric("cov.maxit", 1000L, integer = TRUE),
    integer = TRUE
  )))
  mrce_cov_tol <- get_env_numeric(
    "MERLIN_MRCE_COV_TOL",
    mrce_default_numeric("cov.tol", 1e-4)
  )
  detected_cores <- suppressWarnings(parallel::detectCores(logical = TRUE))
  if (!is.finite(detected_cores) || is.na(detected_cores) || detected_cores < 1L) {
    detected_cores <- 1L
  }
  mrce_grid_cores <- as.integer(max(
    1L,
    min(
      nrow(lambda_path_mrce),
      detected_cores,
      get_env_numeric("MERLIN_MRCE_GRID_N_CORES", 1L, integer = TRUE)
    )
  ))

  fit_one_lambda <- function(k) {
    lam_beta <- lambda_path_mrce$lambda_beta[k]
    lam_omega <- lambda_path_mrce$lambda_Omega[k]
    fit_elapsed <- system.time({
      fit <- tryCatch(
        mrce_fun(
          X = train$X_raw,
          Y = train$Y_raw,
          lam1 = lam_omega,
          lam2 = lam_beta,
          method = "single",
          cov.tol = mrce_cov_tol,
          cov.maxit = mrce_cov_maxit,
          maxit.out = mrce_maxit_out,
          maxit.in = mrce_maxit_in,
          tol.out = mrce_tol_out,
          tol.in = mrce_tol_in,
          silent = TRUE,
          eps = 1e-5,
          standardize = FALSE
        ),
        error = function(e) NULL
      )
    })[["elapsed"]]

    if (is.null(fit) || is.null(fit$Bhat) || is.null(fit$omega) || is.null(fit$muhat)) {
      alpha_hat <- matrix(NA_real_, nrow = 1L, ncol = q)
      beta_hat <- matrix(NA_real_, nrow = p, ncol = q)
      Omega_hat <- matrix(NA_real_, nrow = q, ncol = q)
    } else {
      alpha_hat <- matrix(as.numeric(fit$muhat), nrow = 1L)
      beta_hat <- fit$Bhat
      Omega_hat <- sanitize_omega(fit$omega)
      if (any(!is.finite(alpha_hat)) || any(!is.finite(beta_hat)) || any(!is.finite(Omega_hat))) {
        alpha_hat <- matrix(NA_real_, nrow = 1L, ncol = q)
        beta_hat <- matrix(NA_real_, nrow = p, ncol = q)
        Omega_hat <- matrix(NA_real_, nrow = q, ncol = q)
      }
    }

    make_estimator_record(
      alpha_hat = alpha_hat,
      beta_hat = beta_hat,
      Omega_hat = Omega_hat,
      gamma_hat = beta_hat %*% Omega_hat,
      method = "MRCE",
      path_index = lambda_path_mrce$step[k],
      lambda_primary = lam_beta,
      lambda_omega = lam_omega,
      diagnostics = list(
        elapsed_time_sec = fit_elapsed,
        converged = !is.null(fit),
        outer_iters = if (!is.null(fit$iter)) fit$iter else NA_real_,
        pn_inner_admm_iters_total = NA_real_,
        omega_prox_admm_iters_total = NA_real_,
        stop_reason = if (is.null(fit)) "mrce_fit_error" else "mrce_fit_completed"
      )
    )
  }

  if (.Platform$OS.type == "windows" || mrce_grid_cores <= 1L || nrow(lambda_path_mrce) <= 1L) {
    out <- lapply(seq_len(nrow(lambda_path_mrce)), fit_one_lambda)
  } else {
    out <- parallel::mclapply(
      seq_len(nrow(lambda_path_mrce)),
      fit_one_lambda,
      mc.cores = mrce_grid_cores,
      mc.preschedule = TRUE
    )
  }

  out
}

evaluate_path_mse <- function(est_path, X_raw_test, Y_test) {
  mses <- rep(Inf, length(est_path))
  for (k in seq_along(est_path)) {
    mu_hat <- conditional_mean_matrix_estimator(est_path[[k]], X_raw_test, Y_test)
    if (all(is.finite(mu_hat))) {
      mse_k <- mean((Y_test - mu_hat)^2)
      if (is.finite(mse_k)) mses[k] <- mse_k
    }
  }
  finite_idx <- which(is.finite(mses))
  if (length(finite_idx) == 0L) {
    list(mses = mses, k_star = 1L, mse_star = NA_real_)
  } else {
    k_star <- which.min(mses)
    list(mses = mses, k_star = as.integer(k_star), mse_star = mses[k_star])
  }
}

evaluate_path_simple_mse <- function(est_path, X_raw_test, Y_test) {
  mses <- rep(Inf, length(est_path))
  for (k in seq_along(est_path)) {
    # Raw held-out prediction: Y_hat = 1 * alpha_hat + X_raw * beta_raw_hat.
    # Held-out MSE: mean((Y_raw_split - Y_hat)^2) = ||Y_raw_split - Y_hat||_F^2 / (n_split * q).
    y_hat <- mean_response_matrix_estimator(est_path[[k]], X_raw_test)
    if (all(is.finite(y_hat))) {
      mse_k <- mean((Y_test - y_hat)^2)
      if (is.finite(mse_k)) mses[k] <- mse_k
    }
  }
  finite_idx <- which(is.finite(mses))
  if (length(finite_idx) == 0L) {
    list(mses = mses, k_star = 1L, mse_star = NA_real_)
  } else {
    k_star <- which.min(mses)
    list(mses = mses, k_star = as.integer(k_star), mse_star = mses[k_star])
  }
}

evaluate_path_lraw <- function(est_path, X_raw_split, Y_raw_split,
                               method = c("direct", "centered_moments")) {
  method <- match.arg(method)
  losses <- rep(Inf, length(est_path))
  for (k in seq_along(est_path)) {
    loss_k <- tryCatch(
      raw_gaussian_loss_from_estimator(
        estimator = est_path[[k]],
        X_raw = X_raw_split,
        Y_raw = Y_raw_split,
        method = method
      ),
      error = function(e) NA_real_
    )
    if (is.finite(loss_k)) {
      losses[k] <- loss_k
    }
  }
  finite_idx <- which(is.finite(losses))
  if (length(finite_idx) == 0L) {
    list(losses = losses, k_star = 1L, loss_star = NA_real_)
  } else {
    k_star <- which.min(losses)
    list(losses = losses, k_star = as.integer(k_star), loss_star = losses[k_star])
  }
}

compute_coordinate_kl <- function(estimator, truth_record, X_raw_test, Y_test) {
  mu_true <- conditional_mean_matrix_estimator(truth_record, X_raw_test, Y_test)
  mu_hat <- conditional_mean_matrix_estimator(estimator, X_raw_test, Y_test)

  q <- ncol(Y_test)
  kl_by_j <- rep(NA_real_, q)

  sigma_true <- 1 / pmax(diag(truth_record$Omega_hat), 1e-10)
  sigma_hat <- 1 / pmax(diag(sanitize_omega(estimator$Omega_hat)), 1e-10)

  for (j in seq_len(q)) {
    delta2 <- (mu_hat[, j] - mu_true[, j])^2
    val <- 0.5 * (
      log(sigma_true[j] / sigma_hat[j]) +
        (sigma_hat[j] + delta2) / sigma_true[j] - 1
    )
    val[!is.finite(val)] <- NA_real_
    val <- pmax(val, 0)
    kl_by_j[j] <- safe_mean(val)
  }
  kl_by_j
}

compute_rates <- function(true_vec, est_vec) {
  tp <- sum(true_vec == 1 & est_vec == 1)
  fn <- sum(true_vec == 1 & est_vec == 0)
  fp <- sum(true_vec == 0 & est_vec == 1)
  tn <- sum(true_vec == 0 & est_vec == 0)

  tpr <- if ((tp + fn) > 0) tp / (tp + fn) else NA_real_
  fpr <- if ((fp + tn) > 0) fp / (fp + tn) else NA_real_

  list(tpr = tpr, fpr = fpr)
}

roc_points_for_path <- function(est_path, truth, support_thresh, support_type = c("gamma", "omega"), tuned_k) {
  support_type <- match.arg(support_type)
  rows <- vector("list", length(est_path))

  if (identical(support_type, "gamma")) {
    true_vec <- as.integer(abs(truth$gamma_centered) > support_thresh)
  } else {
    idx <- upper.tri(truth$Omega, diag = FALSE)
    true_vec <- as.integer(abs(truth$Omega[idx]) > support_thresh)
  }

  for (k in seq_along(est_path)) {
    est <- est_path[[k]]
    if (identical(support_type, "gamma")) {
      est_vec <- as.integer(abs(est$gamma_hat) > support_thresh)
    } else {
      O <- extract_support_omega(est)
      idx <- upper.tri(O, diag = FALSE)
      est_vec <- as.integer(abs(O[idx]) > support_thresh)
    }
    rates <- compute_rates(true_vec, est_vec)
    rows[[k]] <- data.frame(
      method = est$method,
      path_index = est$path_index,
      lambda_primary = est$lambda_primary,
      lambda_omega = est$lambda_omega,
      fpr = rates$fpr,
      tpr = rates$tpr,
      is_tuned_point = as.integer(k == tuned_k),
      stringsAsFactors = FALSE
    )
  }

  bind_rows_safe(rows)
}

fit_scr_paths <- function(train, solver_cfg, study_cfg) {
  fit_centered_scr_paths(train = train, solver_cfg = solver_cfg, study_cfg = study_cfg)
}

run_single_main_replication <- function(rep_id, study_cfg, solver_cfg, mrce_fun) {
  seed_base <- as.integer(study_cfg$seed + rep_id * 10000L)
  truth <- generate_truth(seed_truth = seed_base + 1L, cfg = study_cfg)

  train <- generate_dataset_from_truth(
    seed_data = seed_base + 2L,
    truth = truth,
    n = study_cfg$n_train,
    p = study_cfg$p,
    q = study_cfg$q,
    center_X = study_cfg$center_X
  )
  test <- generate_dataset_from_truth(
    seed_data = seed_base + 3L,
    truth = truth,
    n = study_cfg$n_test,
    p = study_cfg$p,
    q = study_cfg$q,
    center_X = study_cfg$center_X
  )

  scr <- fit_scr_paths(train = train, solver_cfg = solver_cfg, study_cfg = study_cfg)
  lambda_path_mrce <- build_mrce_lambda_path(train$X_raw, train$Y_raw, study_cfg$K, study_cfg$ratio_lambda)
  mrce_path <- fit_mrce_path_1d(train, lambda_path_mrce, mrce_fun, solver_cfg)

  mse_mrce <- evaluate_path_mse(mrce_path, test$X_raw, test$Y_raw)
  mse_pn <- evaluate_path_mse(scr$pn, test$X_raw, test$Y_raw)
  mse_pg <- evaluate_path_mse(scr$pg, test$X_raw, test$Y_raw)

  tuned_mrce <- mrce_path[[mse_mrce$k_star]]
  tuned_pn <- scr$pn[[mse_pn$k_star]]
  tuned_pg <- scr$pg[[mse_pg$k_star]]

  nz_mrce <- support_ratio_metrics_centered(tuned_mrce$gamma_hat, tuned_mrce$Omega_hat, support_thresh = study_cfg$support_thresh)
  nz_pn <- support_ratio_metrics_centered(tuned_pn$gamma_hat, tuned_pn$Omega_hat, support_thresh = study_cfg$support_thresh)
  nz_pg <- support_ratio_metrics_centered(tuned_pg$gamma_hat, tuned_pg$Omega_hat, support_thresh = study_cfg$support_thresh)

  best_rows <- data.frame(
    replication_id = rep_id,
    method = c("MRCE", "SCR-PN", "SCR-PG"),
    k_star = c(mse_mrce$k_star, mse_pn$k_star, mse_pg$k_star),
    mse_test_cond = c(mse_mrce$mse_star, mse_pn$mse_star, mse_pg$mse_star),
    gamma_nonzero_ratio = c(nz_mrce$gamma_nonzero_ratio, nz_pn$gamma_nonzero_ratio, nz_pg$gamma_nonzero_ratio),
    omega_nonzero_ratio = c(nz_mrce$omega_nonzero_ratio, nz_pn$omega_nonzero_ratio, nz_pg$omega_nonzero_ratio),
    lambda_primary_star = c(tuned_mrce$lambda_primary, tuned_pn$lambda_primary, tuned_pg$lambda_primary),
    lambda_omega_star = c(tuned_mrce$lambda_omega, tuned_pn$lambda_omega, tuned_pg$lambda_omega),
    stringsAsFactors = FALSE
  )

  kl_mrce <- compute_coordinate_kl(tuned_mrce, truth$truth_record, test$X_raw, test$Y_raw)
  kl_pn <- compute_coordinate_kl(tuned_pn, truth$truth_record, test$X_raw, test$Y_raw)

  kl_rows <- rbind(
    data.frame(replication_id = rep_id, method = "MRCE", j = seq_len(study_cfg$q), kl_mean_over_test_rows = kl_mrce, stringsAsFactors = FALSE),
    data.frame(replication_id = rep_id, method = "SCR-PN", j = seq_len(study_cfg$q), kl_mean_over_test_rows = kl_pn, stringsAsFactors = FALSE)
  )

  list(best_rows = best_rows, kl_rows = kl_rows)
}

run_single_roc_replication <- function(rep_id, study_cfg, solver_cfg, mrce_fun) {
  seed_base <- as.integer(study_cfg$seed + 5000000L + rep_id * 10000L)
  truth <- generate_truth(seed_truth = seed_base + 1L, cfg = study_cfg)

  train <- generate_dataset_from_truth(
    seed_data = seed_base + 2L,
    truth = truth,
    n = study_cfg$n_train,
    p = study_cfg$p,
    q = study_cfg$q,
    center_X = study_cfg$center_X
  )
  test <- generate_dataset_from_truth(
    seed_data = seed_base + 3L,
    truth = truth,
    n = study_cfg$n_test,
    p = study_cfg$p,
    q = study_cfg$q,
    center_X = study_cfg$center_X
  )

  scr <- fit_centered_scr_paths(train = train, solver_cfg = solver_cfg, study_cfg = study_cfg)
  lambda_path_mrce <- build_mrce_lambda_path(train$X_raw, train$Y_raw, study_cfg$K, study_cfg$ratio_lambda)
  mrce_path <- fit_mrce_path_1d(train, lambda_path_mrce, mrce_fun, solver_cfg)

  mse_mrce <- evaluate_path_mse(mrce_path, test$X_raw, test$Y_raw)
  mse_pg <- evaluate_path_mse(scr$pg, test$X_raw, test$Y_raw)

  roc_gamma_mrce <- roc_points_for_path(mrce_path, truth, study_cfg$support_thresh, support_type = "gamma", tuned_k = mse_mrce$k_star)
  roc_gamma_pg <- roc_points_for_path(scr$pg, truth, study_cfg$support_thresh, support_type = "gamma", tuned_k = mse_pg$k_star)
  roc_omega_mrce <- roc_points_for_path(mrce_path, truth, study_cfg$support_thresh, support_type = "omega", tuned_k = mse_mrce$k_star)
  roc_omega_pg <- roc_points_for_path(scr$pg, truth, study_cfg$support_thresh, support_type = "omega", tuned_k = mse_pg$k_star)

  roc_gamma <- bind_rows_safe(list(roc_gamma_mrce, roc_gamma_pg))
  roc_omega <- bind_rows_safe(list(roc_omega_mrce, roc_omega_pg))

  if (nrow(roc_gamma) > 0) roc_gamma$replication_id <- rep_id
  if (nrow(roc_omega) > 0) roc_omega$replication_id <- rep_id

  list(roc_gamma = roc_gamma, roc_omega = roc_omega)
}

collect_solver_path_metrics <- function(est_path, data_list, solver_generation, algorithm) {
  rows <- vector("list", length(est_path))
  for (k in seq_along(est_path)) {
    est <- est_path[[k]]
    profiled_metrics <- profiled_metrics_from_estimator(
      estimator = est,
      Sxx = data_list$Sxx,
      Sxy = data_list$Sxy,
      Syy = data_list$Syy,
      n = data_list$n,
      lambda_gamma = est$lambda_primary,
      lambda_Omega = est$lambda_omega
    )
    cond <- matrix_condition_stats(est$Omega_hat)
    rows[[k]] <- data.frame(
      solver_generation = solver_generation,
      algorithm = algorithm,
      method = paste(solver_generation, algorithm, sep = "-"),
      path_index = est$path_index,
      lambda_gamma = est$lambda_primary,
      lambda_omega = est$lambda_omega,
      smooth_loss_profiled = profiled_metrics$smooth_loss_profiled,
      penalized_objective_profiled = profiled_metrics$penalized_objective_profiled,
      elapsed_time_sec = if (!is.null(est$elapsed_time_sec)) est$elapsed_time_sec else NA_real_,
      outer_iters = if (!is.null(est$outer_iters)) est$outer_iters else NA_real_,
      pn_inner_admm_iters_total = if (!is.null(est$pn_inner_admm_iters_total)) est$pn_inner_admm_iters_total else NA_real_,
      omega_prox_admm_iters_total = if (!is.null(est$omega_prox_admm_iters_total)) est$omega_prox_admm_iters_total else NA_real_,
      converged = if (!is.null(est$converged)) est$converged else NA,
      stop_reason = if (!is.null(est$stop_reason)) est$stop_reason else NA_character_,
      min_eig = cond$min_eig,
      max_eig = cond$max_eig,
      kappa = cond$kappa,
      stringsAsFactors = FALSE
    )
  }
  bind_rows_safe(rows)
}

collect_kappa_tol_path_metrics <- function(est_path, data_list, solver_generation, algorithm,
                                           kappa_target, solver_tol, method_curve) {
  rows <- vector("list", length(est_path))
  for (k in seq_along(est_path)) {
    est <- est_path[[k]]
    profiled_metrics <- profiled_metrics_from_estimator(
      estimator = est,
      Sxx = data_list$Sxx,
      Sxy = data_list$Sxy,
      Syy = data_list$Syy,
      n = data_list$n,
      lambda_gamma = est$lambda_primary,
      lambda_Omega = est$lambda_omega
    )
    cond <- matrix_condition_stats(est$Omega_hat)
    rows[[k]] <- data.frame(
      kappa_target = as.integer(kappa_target),
      solver_generation = solver_generation,
      algorithm = algorithm,
      method_curve = method_curve,
      solver_tol = solver_tol,
      path_index = est$path_index,
      lambda_gamma = est$lambda_primary,
      lambda_omega = est$lambda_omega,
      penalized_objective_profiled = profiled_metrics$penalized_objective_profiled,
      elapsed_time_sec = if (!is.null(est$elapsed_time_sec)) est$elapsed_time_sec else NA_real_,
      outer_iters = if (!is.null(est$outer_iters)) est$outer_iters else NA_real_,
      pn_inner_admm_iters_total = if (!is.null(est$pn_inner_admm_iters_total)) est$pn_inner_admm_iters_total else NA_real_,
      omega_prox_admm_iters_total = if (!is.null(est$omega_prox_admm_iters_total)) est$omega_prox_admm_iters_total else NA_real_,
      converged = if (!is.null(est$converged)) est$converged else NA,
      stop_reason = if (!is.null(est$stop_reason)) est$stop_reason else NA_character_,
      min_eig = cond$min_eig,
      max_eig = cond$max_eig,
      kappa = cond$kappa,
      log_lambda_gamma = log(est$lambda_primary),
      curve_label = method_curve,
      stringsAsFactors = FALSE
    )
  }
  bind_rows_safe(rows)
}

summarize_solver_pairwise <- function(metrics_df) {
  algos <- unique(metrics_df$algorithm)
  rows <- vector("list", length(algos))
  for (i in seq_along(algos)) {
    algo <- algos[[i]]
    sub <- metrics_df[metrics_df$algorithm == algo, , drop = FALSE]
    legacy <- sub[sub$solver_generation == "legacy", , drop = FALSE]
    modern <- sub[sub$solver_generation == "new", , drop = FALSE]
    merged <- merge(
      legacy,
      modern,
      by = c("path_index", "algorithm"),
      suffixes = c("_legacy", "_new"),
      all = FALSE
    )
    rows[[i]] <- data.frame(
      algorithm = algo,
      path_points = nrow(merged),
      mean_abs_objective_gap = safe_mean(abs(merged$penalized_objective_profiled_new - merged$penalized_objective_profiled_legacy)),
      mean_rel_objective_gap = safe_mean(abs(merged$penalized_objective_profiled_new - merged$penalized_objective_profiled_legacy) /
                                           pmax(1, abs(merged$penalized_objective_profiled_legacy))),
      count_new_no_worse = sum(merged$penalized_objective_profiled_new <= merged$penalized_objective_profiled_legacy, na.rm = TRUE),
      median_time_ratio_new_over_legacy = stats::median(merged$elapsed_time_sec_new / pmax(merged$elapsed_time_sec_legacy, 1e-12), na.rm = TRUE),
      median_outer_iter_ratio_new_over_legacy = stats::median(merged$outer_iters_new / pmax(merged$outer_iters_legacy, 1e-12), na.rm = TRUE),
      median_kappa_diff_new_minus_legacy = stats::median(merged$kappa_new - merged$kappa_legacy, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
  bind_rows_safe(rows)
}

summarize_solver_time_table <- function(metrics_df) {
  groups <- split(metrics_df, metrics_df$method, drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      method = df$method[1],
      solver_generation = df$solver_generation[1],
      algorithm = df$algorithm[1],
      path_points = nrow(df),
      total_elapsed_time_sec = sum(df$elapsed_time_sec, na.rm = TRUE),
      mean_elapsed_time_sec = safe_mean(df$elapsed_time_sec),
      median_elapsed_time_sec = stats::median(df$elapsed_time_sec, na.rm = TRUE),
      mean_outer_iters = safe_mean(df$outer_iters),
      median_outer_iters = stats::median(df$outer_iters, na.rm = TRUE),
      mean_pn_inner_admm_iters_total = safe_mean(df$pn_inner_admm_iters_total),
      mean_omega_prox_admm_iters_total = safe_mean(df$omega_prox_admm_iters_total),
      mean_smooth_loss_profiled = safe_mean(df$smooth_loss_profiled),
      mean_penalized_objective_profiled = safe_mean(df$penalized_objective_profiled),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe(rows)
  if (nrow(out) > 0) {
    out <- out[order(out$algorithm, out$solver_generation), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

summarize_kappa_tol_time_by_combo <- function(metrics_df) {
  groups <- split(metrics_df, interaction(metrics_df$kappa_target, metrics_df$solver_generation,
                                          metrics_df$algorithm, metrics_df$solver_tol, drop = TRUE), drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      kappa_target = df$kappa_target[1],
      solver_generation = df$solver_generation[1],
      algorithm = df$algorithm[1],
      solver_tol = df$solver_tol[1],
      method_curve = df$method_curve[1],
      path_points = nrow(df),
      total_elapsed_time_sec = sum(df$elapsed_time_sec, na.rm = TRUE),
      mean_elapsed_time_sec = safe_mean(df$elapsed_time_sec),
      median_elapsed_time_sec = stats::median(df$elapsed_time_sec, na.rm = TRUE),
      mean_outer_iters = safe_mean(df$outer_iters),
      median_outer_iters = stats::median(df$outer_iters, na.rm = TRUE),
      mean_pn_inner_admm_iters_total = safe_mean(df$pn_inner_admm_iters_total),
      mean_omega_prox_admm_iters_total = safe_mean(df$omega_prox_admm_iters_total),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe(rows)
  if (nrow(out) > 0) {
    out <- out[order(out$kappa_target, out$solver_generation, out$algorithm, out$solver_tol), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

summarize_kappa_tol_time_overall <- function(combo_df) {
  groups <- split(combo_df, interaction(combo_df$solver_generation, combo_df$algorithm, combo_df$solver_tol, drop = TRUE), drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      solver_generation = df$solver_generation[1],
      algorithm = df$algorithm[1],
      solver_tol = df$solver_tol[1],
      method_curve = df$method_curve[1],
      kappa_count = nrow(df),
      total_elapsed_time_sec_all_kappa = sum(df$total_elapsed_time_sec, na.rm = TRUE),
      mean_total_elapsed_time_sec_per_kappa = safe_mean(df$total_elapsed_time_sec),
      mean_elapsed_time_sec_per_path_point = safe_mean(df$mean_elapsed_time_sec),
      mean_outer_iters = safe_mean(df$mean_outer_iters),
      mean_pn_inner_admm_iters_total = safe_mean(df$mean_pn_inner_admm_iters_total),
      mean_omega_prox_admm_iters_total = safe_mean(df$mean_omega_prox_admm_iters_total),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe(rows)
  if (nrow(out) > 0) {
    out <- out[order(out$solver_generation, out$algorithm, out$solver_tol), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

override_pg_benchmark_settings <- function(solver_cfg,
                                           outer_maxit = NULL,
                                           min_iter = NULL,
                                           omega_maxit = NULL,
                                           omega_tol = NULL,
                                           omega_stop_mode = NULL,
                                           solver_tol = NULL) {
  cfg <- solver_cfg
  if (!is.null(outer_maxit) && is.finite(outer_maxit) && !is.na(outer_maxit)) {
    cfg$outer_pg$max_iter <- as.integer(max(1L, outer_maxit))
    cfg$outer_pg$min_iter <- as.integer(min(cfg$outer_pg$min_iter, cfg$outer_pg$max_iter))
  }
  if (!is.null(min_iter) && is.finite(min_iter) && !is.na(min_iter)) {
    min_iter_int <- as.integer(max(0L, min_iter))
    cfg$outer_pg$min_iter <- as.integer(min(min_iter_int, cfg$outer_pg$max_iter))
  }
  if (!is.null(omega_maxit) && is.finite(omega_maxit) && !is.na(omega_maxit)) {
    cfg$omega_prox_admm_pg$max_iter <- as.integer(max(1L, omega_maxit))
  }
  if (!is.null(omega_tol) && is.finite(omega_tol) && !is.na(omega_tol) && omega_tol > 0) {
    cfg$omega_prox_admm_pg$tol_Omega_ADMM <- omega_tol
  }
  if (!is.null(omega_stop_mode) && nzchar(omega_stop_mode)) {
    cfg$omega_prox_admm_pg$stop_mode <- omega_stop_mode
  }
  if (!is.null(solver_tol) && is.finite(solver_tol) && !is.na(solver_tol) && solver_tol > 0) {
    cfg <- override_outer_solver_tol(cfg, algorithm = "pg", tol = solver_tol)
  } else {
    cfg$outer_pg$stop_modes <- "relative_change"
    cfg$outer_pg$stop_logic <- "any"
  }
  cfg
}

override_pn_benchmark_settings <- function(solver_cfg,
                                           outer_maxit = NULL,
                                           min_iter = NULL,
                                           solver_tol = NULL,
                                           pn_sub_maxit = NULL,
                                           omega_maxit = NULL,
                                           omega_tol = NULL,
                                           omega_stop_mode = NULL) {
  cfg <- solver_cfg
  if (!is.null(outer_maxit) && is.finite(outer_maxit) && !is.na(outer_maxit)) {
    cfg$outer_pn$max_iter <- as.integer(max(1L, outer_maxit))
    cfg$outer_pn$min_iter <- as.integer(min(max(0L, cfg$outer_pn$min_iter), cfg$outer_pn$max_iter))
  }
  if (!is.null(min_iter) && is.finite(min_iter) && !is.na(min_iter)) {
    min_iter_int <- as.integer(max(0L, min_iter))
    cfg$outer_pn$min_iter <- as.integer(min(min_iter_int, cfg$outer_pn$max_iter))
  }
  if (!is.null(solver_tol) && is.finite(solver_tol) && !is.na(solver_tol) && solver_tol > 0) {
    cfg <- override_outer_solver_tol(cfg, algorithm = "pn", tol = solver_tol)
  } else {
    cfg$outer_pn$stop_modes <- "relative_change"
    cfg$outer_pn$stop_logic <- "any"
  }
  if (!is.null(pn_sub_maxit) && is.finite(pn_sub_maxit) && !is.na(pn_sub_maxit)) {
    cfg$pn_subproblem_admm$max_iter <- as.integer(max(1L, pn_sub_maxit))
  }
  if (!is.null(omega_maxit) && is.finite(omega_maxit) && !is.na(omega_maxit)) {
    cfg$omega_prox_admm_pn$max_iter <- as.integer(max(1L, omega_maxit))
  }
  if (!is.null(omega_tol) && is.finite(omega_tol) && !is.na(omega_tol) && omega_tol > 0) {
    cfg$omega_prox_admm_pn$tol_Omega_ADMM <- omega_tol
  }
  if (!is.null(omega_stop_mode) && nzchar(omega_stop_mode)) {
    cfg$omega_prox_admm_pn$stop_mode <- omega_stop_mode
  }
  cfg
}

read_existing_metrics_subset <- function(path, algorithm = NULL, solver_generation = NULL) {
  if (!file.exists(path)) return(data.frame())
  df <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(df) == 0) return(df)
  if (!is.null(algorithm)) {
    df <- df[df$algorithm %in% algorithm, , drop = FALSE]
  }
  if (!is.null(solver_generation)) {
    df <- df[df$solver_generation %in% solver_generation, , drop = FALSE]
  }
  df
}

summarize_pn_pairwise <- function(metrics_df, a = "new", b = "aggressive_PN") {
  a_df <- metrics_df[metrics_df$solver_generation == a, , drop = FALSE]
  b_df <- metrics_df[metrics_df$solver_generation == b, , drop = FALSE]
  merged <- merge(
    a_df,
    b_df,
    by = c("kappa_target", "path_index"),
    suffixes = c("_a", "_b"),
    all = FALSE
  )
  if (nrow(merged) == 0) return(data.frame())
  groups <- split(merged, merged$kappa_target, drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      kappa_target = df$kappa_target[1],
      pair = sprintf("%s_vs_%s", a, b),
      path_points = nrow(df),
      mean_abs_objective_gap = safe_mean(abs(df$penalized_objective_profiled_a - df$penalized_objective_profiled_b)),
      mean_rel_objective_gap = safe_mean(abs(df$penalized_objective_profiled_a - df$penalized_objective_profiled_b) /
                                           pmax(1, abs(df$penalized_objective_profiled_a))),
      count_b_no_worse = sum(df$penalized_objective_profiled_b <= df$penalized_objective_profiled_a, na.rm = TRUE),
      count_a_no_worse = sum(df$penalized_objective_profiled_a <= df$penalized_objective_profiled_b, na.rm = TRUE),
      total_elapsed_time_a = sum(df$elapsed_time_sec_a, na.rm = TRUE),
      total_elapsed_time_b = sum(df$elapsed_time_sec_b, na.rm = TRUE),
      median_time_ratio_b_over_a = stats::median(df$elapsed_time_sec_b / pmax(df$elapsed_time_sec_a, .Machine$double.eps), na.rm = TRUE),
      median_outer_iter_ratio_b_over_a = stats::median(df$outer_iters_b / pmax(df$outer_iters_a, 1), na.rm = TRUE),
      median_pn_inner_ratio_b_over_a = stats::median(df$pn_inner_admm_iters_total_b / pmax(df$pn_inner_admm_iters_total_a, 1), na.rm = TRUE),
      median_omega_inner_ratio_b_over_a = stats::median(df$omega_prox_admm_iters_total_b / pmax(df$omega_prox_admm_iters_total_a, 1), na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  overall <- data.frame(
    kappa_target = "overall",
    pair = sprintf("%s_vs_%s", a, b),
    path_points = nrow(merged),
    mean_abs_objective_gap = safe_mean(abs(merged$penalized_objective_profiled_a - merged$penalized_objective_profiled_b)),
    mean_rel_objective_gap = safe_mean(abs(merged$penalized_objective_profiled_a - merged$penalized_objective_profiled_b) /
                                         pmax(1, abs(merged$penalized_objective_profiled_a))),
    count_b_no_worse = sum(merged$penalized_objective_profiled_b <= merged$penalized_objective_profiled_a, na.rm = TRUE),
    count_a_no_worse = sum(merged$penalized_objective_profiled_a <= merged$penalized_objective_profiled_b, na.rm = TRUE),
    total_elapsed_time_a = sum(merged$elapsed_time_sec_a, na.rm = TRUE),
    total_elapsed_time_b = sum(merged$elapsed_time_sec_b, na.rm = TRUE),
    median_time_ratio_b_over_a = stats::median(merged$elapsed_time_sec_b / pmax(merged$elapsed_time_sec_a, .Machine$double.eps), na.rm = TRUE),
    median_outer_iter_ratio_b_over_a = stats::median(merged$outer_iters_b / pmax(merged$outer_iters_a, 1), na.rm = TRUE),
    median_pn_inner_ratio_b_over_a = stats::median(merged$pn_inner_admm_iters_total_b / pmax(merged$pn_inner_admm_iters_total_a, 1), na.rm = TRUE),
    median_omega_inner_ratio_b_over_a = stats::median(merged$omega_prox_admm_iters_total_b / pmax(merged$omega_prox_admm_iters_total_a, 1), na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  bind_rows_safe(c(rows, list(overall)))
}

write_pn_aggressive_metric_plot <- function(metrics_df, y_col, out_file, title_txt, y_lab) {
  curve_levels <- c("new_PN", "aggressive_PN_omega1")
  metrics_df <- metrics_df[metrics_df$method_curve %in% curve_levels, , drop = FALSE]
  metrics_df$method_curve <- factor(metrics_df$method_curve, levels = curve_levels)
  metrics_df$kappa_target <- factor(metrics_df$kappa_target, levels = sort(unique(metrics_df$kappa_target)))

  p <- ggplot(metrics_df, aes(x = log(lambda_gamma), y = .data[[y_col]], color = method_curve,
                              linetype = method_curve, shape = method_curve, group = interaction(method_curve, kappa_target))) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.9, stroke = 1) +
    facet_grid(kappa_target ~ ., labeller = label_both) +
    scale_color_manual(values = c("new_PN" = "#1f77b4", "aggressive_PN_omega1" = "#d95f02"), drop = FALSE) +
    scale_linetype_manual(values = c("new_PN" = "solid", "aggressive_PN_omega1" = "solid"), drop = FALSE) +
    scale_shape_manual(values = c("new_PN" = 17, "aggressive_PN_omega1" = 4), drop = FALSE) +
    labs(
      title = title_txt,
      x = "log(lambda_gamma)",
      y = y_lab,
      color = "Curve",
      linetype = "Curve",
      shape = "Curve"
    ) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 10, height = 9, dpi = 300)
}

write_pn_aggressive_report <- function(metrics_df, combo_df, overall_df, pairwise_df, benchmark_cfg, out_file) {
  esc <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  fmt_num <- function(x, digits = 6) {
    if (!is.finite(x)) return("NA")
    formatC(x, digits = digits, format = "fg", flag = "#")
  }
  df_to_html <- function(df) {
    if (is.null(df) || nrow(df) == 0) return("<p>No rows available.</p>")
    headers <- paste(sprintf("<th>%s</th>", esc(names(df))), collapse = "")
    rows <- apply(df, 1, function(row) {
      vals <- paste(sprintf("<td>%s</td>", esc(as.character(row))), collapse = "")
      sprintf("<tr>%s</tr>", vals)
    })
    sprintf("<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", headers, paste(rows, collapse = ""))
  }
  build_pn_new_vs_super_assets <- function() {
    metrics_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_metrics.csv")
    pairwise_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_pairwise_summary.csv")
    overall_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_overall.csv")
    combo_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_by_kappa.csv")
    if (!file.exists(metrics_file) || !file.exists(pairwise_file) ||
        !file.exists(overall_file) || !file.exists(combo_file)) {
      return(NULL)
    }

    pn_metrics <- tryCatch(read.csv(metrics_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    pn_pairwise <- tryCatch(read.csv(pairwise_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    pn_overall <- tryCatch(read.csv(overall_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    pn_combo <- tryCatch(read.csv(combo_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(pn_metrics) == 0) return(NULL)

    super_curve <- unique(pn_metrics$method_curve[pn_metrics$solver_generation == "super_aggressive_PN"])
    super_curve <- super_curve[nzchar(super_curve)]
    if (length(super_curve) == 0) return(NULL)
    super_curve <- super_curve[1]

    pn_metrics <- pn_metrics[pn_metrics$solver_generation %in% c("new", "super_aggressive_PN"), , drop = FALSE]
    if (nrow(pn_metrics) == 0) return(NULL)
    pn_metrics$method_curve <- factor(pn_metrics$method_curve, levels = c("new_PN", super_curve))
    pn_metrics$kappa_target <- factor(pn_metrics$kappa_target, levels = sort(unique(pn_metrics$kappa_target)))

    write_subset_plot <- function(y_col, out_file, title_txt, y_lab) {
      p <- ggplot(
        pn_metrics,
        aes(
          x = log(lambda_gamma),
          y = .data[[y_col]],
          color = method_curve,
          linetype = method_curve,
          shape = method_curve,
          group = interaction(method_curve, kappa_target)
        )
      ) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 1.9, stroke = 1) +
        facet_grid(kappa_target ~ ., labeller = label_both) +
        scale_color_manual(values = setNames(c("#1f77b4", "#7570b3"), c("new_PN", super_curve)), drop = FALSE) +
        scale_linetype_manual(values = setNames(c("solid", "solid"), c("new_PN", super_curve)), drop = FALSE) +
        scale_shape_manual(values = setNames(c(17, 15), c("new_PN", super_curve)), drop = FALSE) +
        labs(
          title = title_txt,
          x = "log(lambda_gamma)",
          y = y_lab,
          color = "Curve",
          linetype = "Curve",
          shape = "Curve"
        ) +
        theme_minimal(base_size = 12)
      ggsave(out_file, p, width = 10, height = 9, dpi = 300)
    }

    loss_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_penalized_loss_vs_loglambda.png")
    time_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_time_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    write_subset_plot(
      y_col = "penalized_objective_profiled",
      out_file = loss_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN penalized training loss",
      y_lab = "Penalized training loss"
    )
    write_subset_plot(
      y_col = "elapsed_time_sec",
      out_file = time_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN elapsed time",
      y_lab = "Elapsed time (sec)"
    )
    write_subset_plot(
      y_col = "outer_iters",
      out_file = outer_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN outer iterations",
      y_lab = "Outer iterations"
    )
    write_subset_plot(
      y_col = "pn_inner_admm_iters_total",
      out_file = inner_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN PN inner ADMM iterations",
      y_lab = "PN inner ADMM iterations"
    )

    list(
      loss_plot = basename(loss_plot),
      time_plot = basename(time_plot),
      outer_plot = basename(outer_plot),
      inner_plot = basename(inner_plot),
      pairwise = pn_pairwise[pn_pairwise$pair == "new_vs_super_aggressive_PN", , drop = FALSE],
      overall = pn_overall[pn_overall$solver_generation %in% c("new", "super_aggressive_PN"), , drop = FALSE],
      combo = pn_combo[pn_combo$solver_generation %in% c("new", "super_aggressive_PN"), , drop = FALSE]
    )
  }

  total_rows <- nrow(metrics_df)
  aggregate_time <- sum(metrics_df$elapsed_time_sec, na.rm = TRUE)
  new_total <- sum(metrics_df$elapsed_time_sec[metrics_df$solver_generation == "new"], na.rm = TRUE)
  aggressive_total <- sum(metrics_df$elapsed_time_sec[metrics_df$solver_generation == "aggressive_PN"], na.rm = TRUE)
  overall_row <- if (nrow(pairwise_df) > 0) pairwise_df[pairwise_df$kappa_target == "overall", , drop = FALSE] else data.frame()

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "<meta charset='utf-8' />",
    "<title>New PN vs aggressive_PN</title>",
    "<style>",
    "body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; background: #f7f2ea; }",
    "main { max-width: 1120px; margin: 0 auto; }",
    "h1, h2 { margin-bottom: 0.35em; }",
    "p, li { line-height: 1.45; }",
    ".card { background: #fffdfa; border: 1px solid #d9cfbf; padding: 18px 20px; margin: 18px 0; box-shadow: 0 1px 0 rgba(0,0,0,0.04); }",
    "img { max-width: 100%; height: auto; border: 1px solid #d6d6d6; background: white; }",
    "table { width: 100%; border-collapse: collapse; margin-top: 12px; font-size: 14px; }",
    "th, td { border: 1px solid #d8d1c4; padding: 7px 8px; text-align: left; }",
    "th { background: #efe5d6; }",
    "code { background: #efe8df; padding: 1px 4px; border-radius: 3px; }",
    "</style>",
    "</head>",
    "<body>",
    "<main>",
    "  <h1>new PN vs aggressive_PN</h1>",
    sprintf("  <p>Generated on %s using the full benchmark grid <code>kappa in {%s}</code> with <code>K = %d</code>.</p>",
            esc(format(Sys.time(), "%Y-%m-%d")), esc(paste(benchmark_cfg$omega_kappa_grid, collapse = ", ")), benchmark_cfg$K),
    "  <section class='card'>",
    "    <h2>Configuration</h2>",
    "    <ul>",
    sprintf("      <li><code>new PN</code> uses the current centered PN baseline with outer tolerance <code>%s</code>.</li>", esc(format(benchmark_cfg$pn_solver_tol, scientific = TRUE))),
    sprintf("      <li><code>aggressive_PN</code> keeps the same centered PN solver but sets <code>omega_prox_admm_pn$max_iter = %d</code>.</li>", as.integer(benchmark_cfg$pn_aggressive_omega_maxit)),
    sprintf("      <li><code>omega_prox_admm_pn$tol_Omega_ADMM = %.1e</code>.</li>", benchmark_cfg$pn_aggressive_omega_tol),
    "      <li>All existing PN warm starts are preserved.</li>",
    "    </ul>",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Headline Numbers</h2>",
    "    <ul>",
    sprintf("      <li>Total path rows: <code>%d</code>.</li>", total_rows),
    sprintf("      <li>Aggregate elapsed time across both solvers: <code>%s</code> seconds.</li>", fmt_num(aggregate_time, 6)),
    sprintf("      <li><code>new PN</code> total time: <code>%s</code> seconds.</li>", fmt_num(new_total, 6)),
    sprintf("      <li><code>aggressive_PN</code> total time: <code>%s</code> seconds.</li>", fmt_num(aggressive_total, 6)),
    if (nrow(overall_row) > 0) sprintf("      <li>Overall mean relative penalized-objective gap: <code>%s</code>.</li>", fmt_num(overall_row$mean_rel_objective_gap[1], 6)) else NULL,
    if (nrow(overall_row) > 0) sprintf("      <li>Median time ratio <code>aggressive_PN / new PN</code>: <code>%s</code>.</li>", fmt_num(overall_row$median_time_ratio_b_over_a[1], 6)) else NULL,
    "    </ul>",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Penalized Training Loss</h2>",
    "    <img src='solver_pn_aggressive_compare_penalized_loss_vs_loglambda.png' alt='PN penalized loss vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Elapsed Time</h2>",
    "    <img src='solver_pn_aggressive_compare_time_vs_loglambda.png' alt='PN elapsed time vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Outer Iterations</h2>",
    "    <img src='solver_pn_aggressive_compare_outer_iters_vs_loglambda.png' alt='PN outer iterations vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>PN Inner ADMM Iterations</h2>",
    "    <img src='solver_pn_aggressive_compare_pn_inner_iters_vs_loglambda.png' alt='PN inner ADMM iterations vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Omega-Prox Iterations</h2>",
    "    <img src='solver_pn_aggressive_compare_omega_iters_vs_loglambda.png' alt='PN omega prox iterations vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Pairwise Summary</h2>",
    df_to_html(pairwise_df),
    "  </section>",
    "  <section class='card'>",
    "    <h2>Overall Time Summary</h2>",
    df_to_html(overall_df),
    "  </section>",
    "  <section class='card'>",
    "    <h2>Detailed Time Summary</h2>",
    df_to_html(combo_df),
    "  </section>",
    "</main>",
    "</body>",
    "</html>"
  )
  writeLines(Filter(Negate(is.null), lines), out_file)
}

read_existing_kappa_tol_pn_metrics <- function(path) {
  if (!file.exists(path)) return(data.frame())
  df <- tryCatch(read.csv(path, stringsAsFactors = FALSE), error = function(e) data.frame())
  if (nrow(df) == 0) return(df)
  df[df$algorithm == "PN", , drop = FALSE]
}

write_kappa_tol_full_report <- function(metrics_df, combo_df, overall_df, benchmark_cfg, out_file) {
  esc <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  fmt_num <- function(x, digits = 6) {
    if (!is.finite(x)) return("NA")
    formatC(x, digits = digits, format = "fg", flag = "#")
  }
  df_to_html <- function(df) {
    if (is.null(df) || nrow(df) == 0) return("<p>No rows available.</p>")
    headers <- paste(sprintf("<th>%s</th>", esc(names(df))), collapse = "")
    rows <- apply(df, 1, function(row) {
      vals <- paste(sprintf("<td>%s</td>", esc(as.character(row))), collapse = "")
      sprintf("<tr>%s</tr>", vals)
    })
    sprintf("<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", headers, paste(rows, collapse = ""))
  }
  build_pn_new_vs_super_assets <- function() {
    metrics_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_metrics.csv")
    pairwise_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_pairwise_summary.csv")
    overall_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_overall.csv")
    combo_file <- file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_by_kappa.csv")
    if (!file.exists(metrics_file) || !file.exists(pairwise_file) ||
        !file.exists(overall_file) || !file.exists(combo_file)) {
      return(NULL)
    }

    pn_metrics <- tryCatch(read.csv(metrics_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    pn_pairwise <- tryCatch(read.csv(pairwise_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    pn_overall <- tryCatch(read.csv(overall_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    pn_combo <- tryCatch(read.csv(combo_file, stringsAsFactors = FALSE), error = function(e) data.frame())
    if (nrow(pn_metrics) == 0) return(NULL)

    super_curve <- unique(pn_metrics$method_curve[pn_metrics$solver_generation == "super_aggressive_PN"])
    super_curve <- super_curve[nzchar(super_curve)]
    if (length(super_curve) == 0) return(NULL)
    super_curve <- super_curve[1]

    pn_metrics <- pn_metrics[pn_metrics$solver_generation %in% c("new", "super_aggressive_PN"), , drop = FALSE]
    if (nrow(pn_metrics) == 0) return(NULL)
    pn_metrics$method_curve <- factor(pn_metrics$method_curve, levels = c("new_PN", super_curve))
    pn_metrics$kappa_target <- factor(pn_metrics$kappa_target, levels = sort(unique(pn_metrics$kappa_target)))

    write_subset_plot <- function(y_col, out_file, title_txt, y_lab) {
      p <- ggplot(
        pn_metrics,
        aes(
          x = log(lambda_gamma),
          y = .data[[y_col]],
          color = method_curve,
          linetype = method_curve,
          shape = method_curve,
          group = interaction(method_curve, kappa_target)
        )
      ) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 1.9, stroke = 1) +
        facet_grid(kappa_target ~ ., labeller = label_both) +
        scale_color_manual(values = setNames(c("#1f77b4", "#7570b3"), c("new_PN", super_curve)), drop = FALSE) +
        scale_linetype_manual(values = setNames(c("solid", "solid"), c("new_PN", super_curve)), drop = FALSE) +
        scale_shape_manual(values = setNames(c(17, 15), c("new_PN", super_curve)), drop = FALSE) +
        labs(
          title = title_txt,
          x = "log(lambda_gamma)",
          y = y_lab,
          color = "Curve",
          linetype = "Curve",
          shape = "Curve"
        ) +
        theme_minimal(base_size = 12)
      ggsave(out_file, p, width = 10, height = 9, dpi = 300)
    }

    loss_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_penalized_loss_vs_loglambda.png")
    time_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_time_vs_loglambda.png")
    outer_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_outer_iters_vs_loglambda.png")
    inner_plot <- file.path(OUTPUT_DIR, "solver_kappa_tol_pn_new_vs_super_pn_inner_iters_vs_loglambda.png")
    write_subset_plot(
      y_col = "penalized_objective_profiled",
      out_file = loss_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN penalized training loss",
      y_lab = "Penalized training loss"
    )
    write_subset_plot(
      y_col = "elapsed_time_sec",
      out_file = time_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN elapsed time",
      y_lab = "Elapsed time (sec)"
    )
    write_subset_plot(
      y_col = "outer_iters",
      out_file = outer_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN outer iterations",
      y_lab = "Outer iterations"
    )
    write_subset_plot(
      y_col = "pn_inner_admm_iters_total",
      out_file = inner_plot,
      title_txt = "PN comparison: new_PN vs super_aggressive_PN PN inner ADMM iterations",
      y_lab = "PN inner ADMM iterations"
    )

    list(
      loss_plot = basename(loss_plot),
      time_plot = basename(time_plot),
      outer_plot = basename(outer_plot),
      inner_plot = basename(inner_plot),
      pairwise = pn_pairwise[pn_pairwise$pair == "new_vs_super_aggressive_PN", , drop = FALSE],
      overall = pn_overall[pn_overall$solver_generation %in% c("new", "super_aggressive_PN"), , drop = FALSE],
      combo = pn_combo[pn_combo$solver_generation %in% c("new", "super_aggressive_PN"), , drop = FALSE]
    )
  }

  total_rows <- nrow(metrics_df)
  aggregate_time <- sum(metrics_df$elapsed_time_sec, na.rm = TRUE)
  pn_total_legacy <- sum(metrics_df$elapsed_time_sec[metrics_df$algorithm == "PN" & metrics_df$solver_generation == "legacy"], na.rm = TRUE)
  pn_total_new <- sum(metrics_df$elapsed_time_sec[metrics_df$algorithm == "PN" & metrics_df$solver_generation == "new"], na.rm = TRUE)
  pg_totals <- overall_df[overall_df$algorithm == "PG", , drop = FALSE]
  pg_totals <- pg_totals[order(match(pg_totals$solver_generation, c("legacy", "aggressive", "legacy_new", "new"))), , drop = FALSE]
  pg_lines <- if (nrow(pg_totals) > 0) {
    vapply(seq_len(nrow(pg_totals)), function(i) {
      sprintf("<li>PG total time for <code>%s</code>: <code>%s</code> seconds.</li>",
              esc(pg_totals$solver_generation[i]), fmt_num(pg_totals$total_elapsed_time_sec_all_kappa[i], 6))
    }, character(1))
  } else character(0)
  pn_extra <- build_pn_new_vs_super_assets()
  pn_extra_lines <- if (!is.null(pn_extra) && nrow(pn_extra$pairwise) > 0) {
    overall_row <- pn_extra$pairwise[pn_extra$pairwise$kappa_target == "overall", , drop = FALSE]
    if (nrow(overall_row) > 0) {
      c(
        sprintf("      <li><code>super_aggressive_PN</code> sets <code>pn_subproblem_admm$max_iter = %d</code> and <code>omega_prox_admm_pn$max_iter = %d</code>.</li>",
                as.integer(benchmark_cfg$pn_super_aggressive_sub_maxit), as.integer(benchmark_cfg$pn_super_aggressive_omega_maxit)),
        sprintf("      <li><code>new_PN</code> vs <code>super_aggressive_PN</code> mean relative penalized-objective gap: <code>%s</code>.</li>",
                fmt_num(overall_row$mean_rel_objective_gap[1], 6)),
        sprintf("      <li><code>super_aggressive_PN / new_PN</code> median time ratio: <code>%s</code>.</li>",
                fmt_num(overall_row$median_time_ratio_b_over_a[1], 6))
      )
    } else character(0)
  } else character(0)
  pn_extra_sections <- if (!is.null(pn_extra)) {
    c(
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: new_PN vs super_aggressive_PN</h2>",
      "    <p>This section reuses the saved full PN benchmark outputs and focuses on the reference solver <code>new_PN</code> versus the truncated inner-solver variant <code>super_aggressive_PN</code>.</p>",
      sprintf("    <img src='%s' alt='PN penalized training loss for new_PN vs super_aggressive_PN' />", esc(pn_extra$loss_plot)),
      "  </section>",
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: Elapsed Time</h2>",
      sprintf("    <img src='%s' alt='PN elapsed time for new_PN vs super_aggressive_PN' />", esc(pn_extra$time_plot)),
      "  </section>",
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: Outer Iterations</h2>",
      sprintf("    <img src='%s' alt='PN outer iterations for new_PN vs super_aggressive_PN' />", esc(pn_extra$outer_plot)),
      "  </section>",
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: PN Inner ADMM Iterations</h2>",
      sprintf("    <img src='%s' alt='PN inner ADMM iterations for new_PN vs super_aggressive_PN' />", esc(pn_extra$inner_plot)),
      "  </section>",
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: Overall Time Summary</h2>",
      df_to_html(pn_extra$overall),
      "  </section>",
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: Time By Kappa</h2>",
      df_to_html(pn_extra$combo),
      "  </section>",
      "",
      "  <section class='card'>",
      "    <h2>PN Comparison: Pairwise Summary</h2>",
      df_to_html(pn_extra$pairwise),
      "  </section>"
    )
  } else character(0)

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "<meta charset='utf-8' />",
    "<title>Full Kappa x Tolerance Benchmark Report</title>",
    "<style>",
    "body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; background: #f7f2ea; }",
    "main { max-width: 1180px; margin: 0 auto; }",
    "h1, h2 { margin-bottom: 0.35em; }",
    "p, li { line-height: 1.45; }",
    ".card { background: #fffdfa; border: 1px solid #d9cfbf; padding: 18px 20px; margin: 18px 0; box-shadow: 0 1px 0 rgba(0,0,0,0.04); }",
    "img { max-width: 100%; height: auto; border: 1px solid #d6d6d6; background: white; }",
    "table { width: 100%; border-collapse: collapse; margin-top: 12px; font-size: 14px; }",
    "th, td { border: 1px solid #d8d1c4; padding: 7px 8px; text-align: left; }",
    "th { background: #efe5d6; }",
    "code { background: #efe8df; padding: 1px 4px; border-radius: 3px; }",
    ".small { color: #555; font-size: 14px; }",
    "</style>",
    "</head>",
    "<body>",
    "<main>",
    "  <h1>Full Kappa x Solver-Tolerance Benchmark</h1>",
    sprintf("  <p class='small'>Generated on %s from the refreshed full 60-lambda benchmark outputs in <code>March12_simulation/outputs_sparse</code>.</p>",
            esc(format(Sys.time(), "%Y-%m-%d"))),
    "",
    "  <section class='card'>",
    "    <h2>Configuration</h2>",
    "    <ul>",
    sprintf("      <li><code>n = %d</code>, <code>p = %d</code>, <code>q = %d</code>, <code>K = %d</code>, <code>ratio_lambda = %s</code>.</li>",
            benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q, benchmark_cfg$K, esc(format(benchmark_cfg$ratio_lambda, scientific = TRUE))),
    sprintf("      <li><code>omega_kappa in {%s}</code>.</li>", esc(paste(benchmark_cfg$omega_kappa_grid, collapse = ", "))),
    "      <li><code>PN</code> rows were kept unchanged from the prior full run and remain only for <code>legacy</code> and <code>new</code>.</li>",
    sprintf("      <li><code>PG</code> was rerun for <code>legacy</code>, <code>aggressive</code>, and <code>new</code>. The baseline PG setting is <code>outer max_iter = %d</code>, <code>min_iter = %d</code>, <code>omega prox max_iter = %d</code>, <code>tol_Omega_ADMM = %.1e</code>; the aggressive PG setting is <code>outer max_iter = %d</code>, <code>min_iter = %d</code>, <code>omega prox max_iter = %d</code>, <code>tol_Omega_ADMM = %.1e</code>.</li>",
            as.integer(benchmark_cfg$pg_single_outer_maxit), as.integer(benchmark_cfg$pg_single_min_iter), as.integer(benchmark_cfg$pg_single_omega_maxit), benchmark_cfg$pg_single_omega_tol,
            as.integer(benchmark_cfg$pg_aggressive_outer_maxit), as.integer(benchmark_cfg$pg_aggressive_min_iter), as.integer(benchmark_cfg$pg_aggressive_omega_maxit), benchmark_cfg$pg_aggressive_omega_tol),
    sprintf("      <li><code>PG</code> outer stopping remains <code>relative_change</code> with outer solver tolerance <code>%s</code>.</li>",
            esc(format(benchmark_cfg$pg_single_solver_tol, scientific = TRUE))),
    "      <li><code>aggressive</code> uses the legacy PG formulation with aggressive warm-started omega updates; its panels reuse the unchanged legacy PN baseline for visual comparison.</li>",
    pn_extra_lines,
    "    </ul>",
    "  </section>",
    "",
    "  <section class='card'>",
    "    <h2>Headline Numbers</h2>",
    "    <ul>",
    sprintf("      <li>Total path-metric rows: <code>%d</code>.</li>", total_rows),
    sprintf("      <li>Aggregate solver time across all retained PN rows and refreshed PG rows: <code>%s</code> seconds.</li>", fmt_num(aggregate_time, 6)),
    sprintf("      <li>Legacy PN total time: <code>%s</code> seconds.</li>", fmt_num(pn_total_legacy, 6)),
    sprintf("      <li>New PN total time: <code>%s</code> seconds.</li>", fmt_num(pn_total_new, 6)),
    pg_lines,
    "    </ul>",
    "  </section>",
    "",
    "  <section class='card'>",
    "    <h2>Penalized Training Loss</h2>",
    "    <img src='solver_kappa_tol_penalized_loss_vs_loglambda.png' alt='Penalized profiled training loss vs log lambda' />",
    "    <p>The aggressive column reuses the unchanged legacy PN baseline for comparison against the refreshed aggressive PG curve.</p>",
    "  </section>",
    "",
    "  <section class='card'>",
    "    <h2>Outer Iterations</h2>",
    "    <img src='solver_kappa_tol_outer_iters_vs_loglambda.png' alt='Outer iterations vs log lambda' />",
    "  </section>",
    "",
    "  <section class='card'>",
    "    <h2>Elapsed Time</h2>",
    "    <img src='solver_kappa_tol_time_vs_loglambda.png' alt='Elapsed time vs log lambda' />",
    "  </section>",
    "",
    "  <section class='card'>",
    "    <h2>Overall Time Summary</h2>",
         df_to_html(overall_df),
    "  </section>",
    "",
    "  <section class='card'>",
    "    <h2>Detailed Time Summary</h2>",
         df_to_html(combo_df),
    "  </section>",
    pn_extra_sections,
    "",
    "</main>",
    "</body>",
    "</html>"
  )
  writeLines(lines, out_file)
}

write_kappa_tol_summary <- function(metrics_df, combo_df, out_file) {
  lines <- c(
    "# Kappa x solver-tolerance benchmark summary",
    "",
    "Each section below summarizes one `(kappa_target, solver_generation)` panel.",
    ""
  )

  panel_keys <- unique(metrics_df[, c("kappa_target", "solver_generation"), drop = FALSE])
  panel_keys <- panel_keys[order(panel_keys$kappa_target, panel_keys$solver_generation), , drop = FALSE]

  for (i in seq_len(nrow(panel_keys))) {
    kappa_target <- panel_keys$kappa_target[i]
    solver_generation <- panel_keys$solver_generation[i]
    sub_metrics <- metrics_df[metrics_df$kappa_target == kappa_target & metrics_df$solver_generation == solver_generation, , drop = FALSE]
    sub_combo <- combo_df[combo_df$kappa_target == kappa_target & combo_df$solver_generation == solver_generation, , drop = FALSE]
    pg_combo <- sub_combo[sub_combo$algorithm == "PG", , drop = FALSE]
    pn_row <- sub_combo[sub_combo$algorithm == "PN", , drop = FALSE]

    fastest_pg <- if (nrow(pg_combo) > 0) pg_combo$method_curve[which.min(pg_combo$total_elapsed_time_sec)] else NA_character_
    lowest_pg_obj <- if (nrow(pg_combo) > 0) {
      pg_obj <- split(sub_metrics$penalized_objective_profiled[sub_metrics$algorithm == "PG"],
                      sub_metrics$method_curve[sub_metrics$algorithm == "PG"])
      pg_means <- vapply(pg_obj, safe_mean, numeric(1))
      names(pg_means)[which.min(pg_means)]
    } else {
      NA_character_
    }
    pn_vs_pg <- if (nrow(pn_row) > 0 && nrow(pg_combo) > 0) {
      if (pn_row$total_elapsed_time_sec[1] < min(pg_combo$total_elapsed_time_sec)) {
        "PN is faster than all PG variants."
      } else if (pn_row$total_elapsed_time_sec[1] > max(pg_combo$total_elapsed_time_sec)) {
        "PN is slower than all PG variants."
      } else {
        "PN is between the fastest and slowest PG variants."
      }
    } else {
      "Undetermined."
    }

    pg_combo <- pg_combo[order(pg_combo$solver_tol), , drop = FALSE]
    pg_tradeoff <- if (nrow(pg_combo) >= 2) {
      time_delta <- diff(pg_combo$total_elapsed_time_sec)
      iter_delta <- diff(pg_combo$mean_outer_iters)
      if (all(time_delta >= -1e-8, na.rm = TRUE) && all(iter_delta >= -1e-8, na.rm = TRUE)) {
        "Tighter PG tolerances generally increase both runtime and outer iterations."
      } else {
        "The PG runtime/iteration tradeoff is not monotone across tolerances."
      }
    } else {
      "Not enough PG tolerance levels to summarize the tradeoff."
    }

    lines <- c(
      lines,
      sprintf("## kappa = %s, solver_generation = %s", kappa_target, solver_generation),
      sprintf("- Fastest PG tolerance on total path time: %s", fastest_pg),
      sprintf("- Lowest mean penalized objective among PG variants: %s", lowest_pg_obj),
      sprintf("- PN vs PG total path time: %s", pn_vs_pg),
      sprintf("- PG tolerance tradeoff: %s", pg_tradeoff),
      ""
    )
  }
  writeLines(lines, out_file)
}

collect_pg_target_metrics <- function(est_path, pn_target_vec, budget, data_list) {
  rows <- vector("list", length(est_path))
  for (k in seq_along(est_path)) {
    est <- est_path[[k]]
    profiled_metrics <- profiled_metrics_from_estimator(
      estimator = est,
      Sxx = data_list$Sxx,
      Sxy = data_list$Sxy,
      Syy = data_list$Syy,
      n = data_list$n,
      lambda_gamma = est$lambda_primary,
      lambda_Omega = est$lambda_omega
    )
    rows[[k]] <- data.frame(
      pg_budget = budget,
      path_index = est$path_index,
      lambda_gamma = est$lambda_primary,
      lambda_omega = est$lambda_omega,
      pn_target_loss = pn_target_vec[k],
      pg_penalized_objective_profiled = profiled_metrics$penalized_objective_profiled,
      pg_smooth_loss_profiled = profiled_metrics$smooth_loss_profiled,
      objective_gap_pg_minus_pn = profiled_metrics$penalized_objective_profiled - pn_target_vec[k],
      target_reached = isTRUE(est$target_reached) || profiled_metrics$penalized_objective_profiled <= pn_target_vec[k],
      elapsed_time_sec = if (!is.null(est$elapsed_time_sec)) est$elapsed_time_sec else NA_real_,
      outer_iters = if (!is.null(est$outer_iters)) est$outer_iters else NA_real_,
      omega_prox_admm_iters_total = if (!is.null(est$omega_prox_admm_iters_total)) est$omega_prox_admm_iters_total else NA_real_,
      stop_reason = if (!is.null(est$stop_reason)) est$stop_reason else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  bind_rows_safe(rows)
}

collect_pg_target_diagnostic_metrics <- function(est_path, target_vec, data_list,
                                                 solver_generation, kappa_target,
                                                 reference_generation, target_relaxation) {
  rows <- vector("list", length(est_path))
  for (k in seq_along(est_path)) {
    est <- est_path[[k]]
    profiled_metrics <- profiled_metrics_from_estimator(
      estimator = est,
      Sxx = data_list$Sxx,
      Sxy = data_list$Sxy,
      Syy = data_list$Syy,
      n = data_list$n,
      lambda_gamma = est$lambda_primary,
      lambda_Omega = est$lambda_omega
    )
    target_reached_flag <- isTRUE(est$target_reached) ||
      profiled_metrics$penalized_objective_profiled <= target_vec[k]
    rows[[k]] <- data.frame(
      kappa_target = kappa_target,
      solver_generation = solver_generation,
      reference_generation = reference_generation,
      target_relaxation = target_relaxation,
      path_index = est$path_index,
      lambda_gamma = est$lambda_primary,
      lambda_omega = est$lambda_omega,
      target_loss_ref = target_vec[k],
      pg_penalized_objective_profiled = profiled_metrics$penalized_objective_profiled,
      pg_smooth_loss_profiled = profiled_metrics$smooth_loss_profiled,
      objective_gap_pg_minus_target = profiled_metrics$penalized_objective_profiled - target_vec[k],
      target_reached = target_reached_flag,
      elapsed_time_sec = if (!is.null(est$elapsed_time_sec)) est$elapsed_time_sec else NA_real_,
      outer_iters = if (!is.null(est$outer_iters)) est$outer_iters else NA_real_,
      omega_prox_admm_iters_total = if (!is.null(est$omega_prox_admm_iters_total)) est$omega_prox_admm_iters_total else NA_real_,
      stop_reason = if (!is.null(est$stop_reason)) est$stop_reason else NA_character_,
      stringsAsFactors = FALSE
    )
  }
  bind_rows_safe(rows)
}

summarize_pg_target_diagnostic_time <- function(metrics_df) {
  groups <- split(metrics_df, interaction(metrics_df$kappa_target, metrics_df$solver_generation, drop = TRUE), drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      kappa_target = df$kappa_target[1],
      solver_generation = df$solver_generation[1],
      path_points = nrow(df),
      target_reached_count = sum(df$target_reached, na.rm = TRUE),
      total_elapsed_time_sec = sum(df$elapsed_time_sec, na.rm = TRUE),
      mean_elapsed_time_sec = safe_mean(df$elapsed_time_sec),
      median_elapsed_time_sec = stats::median(df$elapsed_time_sec, na.rm = TRUE),
      mean_outer_iters = safe_mean(df$outer_iters),
      median_outer_iters = stats::median(df$outer_iters, na.rm = TRUE),
      mean_omega_prox_admm_iters_total = safe_mean(df$omega_prox_admm_iters_total),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe(rows)
  if (nrow(out) > 0) {
    out <- out[order(out$kappa_target, out$solver_generation), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

summarize_pg_target_diagnostic_time_overall <- function(time_summary_df) {
  groups <- split(time_summary_df, time_summary_df$solver_generation, drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      solver_generation = df$solver_generation[1],
      kappa_count = nrow(df),
      path_points = sum(df$path_points, na.rm = TRUE),
      target_reached_count = sum(df$target_reached_count, na.rm = TRUE),
      total_elapsed_time_sec = sum(df$total_elapsed_time_sec, na.rm = TRUE),
      mean_elapsed_time_sec_per_path_point = sum(df$total_elapsed_time_sec, na.rm = TRUE) / max(1, sum(df$path_points, na.rm = TRUE)),
      mean_outer_iters = safe_mean(df$mean_outer_iters),
      mean_omega_prox_admm_iters_total = safe_mean(df$mean_omega_prox_admm_iters_total),
      stringsAsFactors = FALSE
    )
  })
  out <- bind_rows_safe(rows)
  if (nrow(out) > 0) {
    out <- out[order(out$solver_generation), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

summarize_pg_target_diagnostic_pairwise <- function(metrics_df) {
  kappa_vals <- sort(unique(metrics_df$kappa_target))
  solver_levels <- sort(unique(metrics_df$solver_generation))
  pair_mat <- utils::combn(solver_levels, 2, simplify = FALSE)
  rows <- vector("list", length(kappa_vals) * length(pair_mat))
  idx <- 1L
  for (kappa_target in kappa_vals) {
    sub <- metrics_df[metrics_df$kappa_target == kappa_target, , drop = FALSE]
    for (pair in pair_mat) {
      solver_a <- pair[1]
      solver_b <- pair[2]
      df_a <- sub[sub$solver_generation == solver_a, , drop = FALSE]
      df_b <- sub[sub$solver_generation == solver_b, , drop = FALSE]
      merged <- merge(
        df_a, df_b,
        by = c("kappa_target", "path_index", "lambda_gamma", "lambda_omega", "target_loss_ref"),
        suffixes = c("_a", "_b"),
        all = FALSE
      )
      both_reached <- merged$target_reached_a & merged$target_reached_b
      both_df <- merged[both_reached, , drop = FALSE]
      rows[[idx]] <- data.frame(
        kappa_target = kappa_target,
        solver_a = solver_a,
        solver_b = solver_b,
        path_points = nrow(merged),
        solver_a_target_reached_count = sum(merged$target_reached_a, na.rm = TRUE),
        solver_b_target_reached_count = sum(merged$target_reached_b, na.rm = TRUE),
        both_target_reached_count = sum(both_reached, na.rm = TRUE),
        solver_a_total_elapsed_time_sec = sum(merged$elapsed_time_sec_a, na.rm = TRUE),
        solver_b_total_elapsed_time_sec = sum(merged$elapsed_time_sec_b, na.rm = TRUE),
        solver_a_total_elapsed_time_both_reached = sum(both_df$elapsed_time_sec_a, na.rm = TRUE),
        solver_b_total_elapsed_time_both_reached = sum(both_df$elapsed_time_sec_b, na.rm = TRUE),
        median_time_ratio_b_over_a_both_reached = if (nrow(both_df) > 0) {
          stats::median(both_df$elapsed_time_sec_b / pmax(both_df$elapsed_time_sec_a, .Machine$double.eps), na.rm = TRUE)
        } else NA_real_,
        median_outer_iter_ratio_b_over_a_both_reached = if (nrow(both_df) > 0) {
          stats::median(both_df$outer_iters_b / pmax(both_df$outer_iters_a, 1), na.rm = TRUE)
        } else NA_real_,
        solver_b_faster_count_both_reached = if (nrow(both_df) > 0) sum(both_df$elapsed_time_sec_b < both_df$elapsed_time_sec_a, na.rm = TRUE) else 0L,
        solver_a_faster_count_both_reached = if (nrow(both_df) > 0) sum(both_df$elapsed_time_sec_a < both_df$elapsed_time_sec_b, na.rm = TRUE) else 0L,
        comparable_count_both_reached = if (nrow(both_df) > 0) sum(abs(both_df$elapsed_time_sec_b - both_df$elapsed_time_sec_a) <= 1e-10, na.rm = TRUE) else 0L,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }
  out <- bind_rows_safe(rows)
  if (nrow(out) > 0) {
    out <- out[order(out$kappa_target, out$solver_a, out$solver_b), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

write_pg_target_diagnostic_plot <- function(metrics_df, y_col, out_file, title_txt, y_lab) {
  metrics_df$solver_generation <- factor(metrics_df$solver_generation, levels = c("legacy", "legacy_new", "new"))
  metrics_df$kappa_target <- factor(metrics_df$kappa_target, levels = sort(unique(metrics_df$kappa_target)))
  p <- ggplot(metrics_df, aes(x = log(lambda_gamma), y = .data[[y_col]],
                              color = solver_generation, shape = solver_generation, group = solver_generation)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2, stroke = 1) +
    facet_wrap(~ kappa_target, ncol = 1, scales = "free_y", labeller = label_both) +
    scale_color_manual(values = c("legacy" = "#d95f02", "legacy_new" = "#6c5ce7", "new" = "#1f77b4")) +
    scale_shape_manual(values = c("legacy" = 4, "legacy_new" = 17, "new" = 16)) +
    labs(
      title = title_txt,
      x = "log(lambda_gamma)",
      y = y_lab,
      color = "PG Solver",
      shape = "PG Solver"
    ) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 10, height = 8, dpi = 300)
}

write_pg_target_diagnostic_html <- function(diag_cfg, time_summary, overall_time, pairwise_summary, out_file) {
  esc <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  fmt_num <- function(x, digits = 6) {
    if (!is.finite(x)) return("NA")
    formatC(x, digits = digits, format = "fg", flag = "#")
  }
  df_to_html <- function(df) {
    if (is.null(df) || nrow(df) == 0) return("<p>No rows available.</p>")
    headers <- paste(sprintf("<th>%s</th>", esc(names(df))), collapse = "")
    rows <- apply(df, 1, function(row) {
      vals <- paste(sprintf("<td>%s</td>", esc(as.character(row))), collapse = "")
      sprintf("<tr>%s</tr>", vals)
    })
    sprintf("<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", headers, paste(rows, collapse = ""))
  }

  out_prefix <- diag_cfg$output_prefix
  lines <- c(
    "<!DOCTYPE html>",
    "<html><head><meta charset='utf-8' />",
    "<title>PG Target Diagnostic</title>",
    "<style>",
    "body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; background: #f7f2ea; }",
    "main { max-width: 1100px; margin: 0 auto; }",
    ".card { background: #fffdfa; border: 1px solid #d9cfbf; padding: 18px 20px; margin: 18px 0; box-shadow: 0 1px 0 rgba(0,0,0,0.04); }",
    "table { width: 100%; border-collapse: collapse; font-size: 14px; }",
    "th, td { border: 1px solid #d8d1c4; padding: 7px 8px; text-align: left; }",
    "th { background: #efe5d6; }",
    "img { max-width: 100%; height: auto; border: 1px solid #d6d6d6; background: white; }",
    "code { background: #efe8df; padding: 1px 4px; border-radius: 3px; }",
    "</style></head><body><main>",
    "<h1>PG Diagnostic vs PN Reference</h1>",
    "<div class='card'>",
    "<h2>Configuration</h2>",
    sprintf("<p>Reference PN generation: <code>%s</code>. Target at each lambda is <code>F_PN * (1 + %.1e)</code>. PG max_iter is <code>%d</code>. Kappa grid is <code>%s</code>.</p>",
            esc(diag_cfg$pn_ref_generation), diag_cfg$target_relaxation, diag_cfg$pg_maxit,
            esc(paste(diag_cfg$omega_kappa_grid, collapse = ", "))),
    sprintf("<p>Diagnostic PG-only caps: <code>outer_pg_max_iter = %d</code>, <code>max_iter_omega_prox = %d</code>, <code>tol_Omega_ADMM = %.3e</code>.</p>",
            as.integer(diag_cfg$pg_maxit), as.integer(diag_cfg$max_iter_omega_prox), diag_cfg$omega_prox_tol),
    "<p>Compared PG solvers: <code>legacy</code>, <code>legacy_new</code> (legacy formulation with omega-prox duality-gap stop), and <code>new</code>.</p>",
    "<p>The legacy and legacy_new PG target loops are evaluated against the same common profiled centered objective as the new PG for this diagnostic.</p>",
    sprintf("<p>PG omega-prox inner stop rules: <code>legacy</code> uses <code>%s</code>; <code>legacy_new</code> uses <code>%s</code>; <code>new</code> uses <code>%s</code>. The dual-gap tolerance multiplier for this run is <code>%.3g</code>.</p>",
            esc(diag_cfg$legacy_omega_stop_mode), esc(diag_cfg$legacy_new_omega_stop_mode), esc(diag_cfg$new_omega_stop_mode),
            diag_cfg$dual_gap_tol_multiplier),
    sprintf("<p>Effective PG omega-prox tolerances: <code>legacy</code> = <code>%.3e</code>, <code>legacy_new</code> = <code>%.3e</code>, <code>new</code> = <code>%.3e</code>. Effective omega-prox max iterations: <code>legacy</code> = <code>%d</code>, <code>legacy_new</code> = <code>%d</code>, <code>new</code> = <code>%d</code>. All inner omega ADMM loops also stop at their max iteration cap if the stop criterion is not met, and they are skipped entirely when the soft-thresholded matrix is already positive definite.</p>",
            diag_cfg$legacy_omega_tol, diag_cfg$legacy_new_omega_tol, diag_cfg$new_omega_tol,
            as.integer(diag_cfg$legacy_omega_max_iter), as.integer(diag_cfg$legacy_new_omega_max_iter), as.integer(diag_cfg$new_omega_max_iter)),
    "</div>",
    "<div class='card'><h2>Terminated Profiled Penalized Loss vs log(lambda)</h2>",
    sprintf("<img src='%s_terminated_training_loss_vs_loglambda.png' alt='PG diagnostic terminated profiled penalized loss' />", esc(out_prefix)),
    "</div>",
    "<div class='card'><h2>Elapsed Time vs log(lambda)</h2>",
    sprintf("<img src='%s_time_vs_loglambda.png' alt='PG diagnostic elapsed time' />", esc(out_prefix)),
    "</div>",
    "<div class='card'><h2>Outer Iterations vs log(lambda)</h2>",
    sprintf("<img src='%s_outer_iters_vs_loglambda.png' alt='PG diagnostic outer iterations' />", esc(out_prefix)),
    "</div>",
    "<div class='card'><h2>Overall Time Summary</h2>",
    df_to_html(overall_time),
    "</div>",
    "<div class='card'><h2>Total Time Summary</h2>",
    df_to_html(time_summary),
    "</div>",
    "<div class='card'><h2>Pairwise PG Summary</h2>",
    df_to_html(pairwise_summary),
    "</div>",
    "</main></body></html>"
  )
  writeLines(lines, out_file)
}

write_markdown_table <- function(df, out_file, digits = 6) {
  if (is.null(df) || nrow(df) == 0) {
    writeLines(c("# Table", "", "No rows available."), out_file)
    return(invisible(NULL))
  }
  format_cell <- function(x) {
    if (is.numeric(x)) {
      ifelse(is.finite(x), formatC(x, digits = digits, format = "fg", flag = "#"), "NA")
    } else {
      as.character(x)
    }
  }
  df_fmt <- as.data.frame(lapply(df, format_cell), stringsAsFactors = FALSE)
  header <- paste(names(df_fmt), collapse = " | ")
  sep <- paste(rep("---", ncol(df_fmt)), collapse = " | ")
  body <- apply(df_fmt, 1, function(row) paste(row, collapse = " | "))
  lines <- c(
    paste0("| ", header, " |"),
    paste0("| ", sep, " |"),
    paste0("| ", body, " |")
  )
  writeLines(lines, out_file)
  invisible(NULL)
}

write_kappa_tol_metric_plot <- function(metrics_df, y_col, out_file, title_txt, y_lab) {
  if (any(unique(metrics_df$solver_generation) %in% c("legacy_new", "aggressive"))) {
    legacy_pn <- metrics_df[metrics_df$solver_generation == "legacy" & metrics_df$algorithm == "PN", , drop = FALSE]
    for (sg in c("legacy_new", "aggressive")) {
      if (sg %in% unique(metrics_df$solver_generation)) {
        sg_pn_present <- any(metrics_df$solver_generation == sg & metrics_df$algorithm == "PN")
        if (nrow(legacy_pn) > 0 && !sg_pn_present) {
          sg_pn <- legacy_pn
          sg_pn$solver_generation <- sg
          metrics_df <- bind_rows_safe(list(metrics_df, sg_pn))
        }
      }
    }
  }

  preferred_levels <- c("PN_tol_1e-4", "PG_tol_1e-4", "PG_tol_1e-5", "PG_tol_1e-6",
                        "PG_cfg_1000_200_1e-4", "PG_aggressive_5000_1_1e-4")
  curve_levels <- unique(c(preferred_levels[preferred_levels %in% unique(metrics_df$method_curve)],
                           setdiff(unique(metrics_df$method_curve), preferred_levels)))
  color_candidates <- c(
    "PN_tol_1e-4" = "#1f77b4",
    "PG_tol_1e-4" = "#d95f02",
    "PG_tol_1e-5" = "#7570b3",
    "PG_tol_1e-6" = "#1b9e77",
    "PG_cfg_1000_200_1e-4" = "#d95f02",
    "PG_aggressive_5000_1_1e-4" = "#6c5ce7"
  )
  linetype_candidates <- c(
    "PN_tol_1e-4" = "solid",
    "PG_tol_1e-4" = "solid",
    "PG_tol_1e-5" = "dashed",
    "PG_tol_1e-6" = "dotdash",
    "PG_cfg_1000_200_1e-4" = "solid",
    "PG_aggressive_5000_1_1e-4" = "solid"
  )
  shape_candidates <- c(
    "PN_tol_1e-4" = 17,
    "PG_tol_1e-4" = 4,
    "PG_tol_1e-5" = 4,
    "PG_tol_1e-6" = 4,
    "PG_cfg_1000_200_1e-4" = 4,
    "PG_aggressive_5000_1_1e-4" = 4
  )

  color_map <- color_candidates[curve_levels]
  linetype_map <- linetype_candidates[curve_levels]
  shape_map <- shape_candidates[curve_levels]

  metrics_df$method_curve <- factor(metrics_df$method_curve, levels = curve_levels)
  metrics_df$solver_generation <- factor(metrics_df$solver_generation, levels = c("legacy", "aggressive", "legacy_new", "new"))
  metrics_df$kappa_target <- factor(metrics_df$kappa_target, levels = sort(unique(metrics_df$kappa_target)))

  p <- ggplot(metrics_df, aes(x = log(lambda_gamma), y = .data[[y_col]],
                              color = method_curve, linetype = method_curve, shape = method_curve,
                              group = interaction(method_curve, kappa_target, solver_generation))) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.7) +
    facet_grid(kappa_target ~ solver_generation, labeller = label_both) +
    scale_color_manual(values = color_map, drop = FALSE) +
    scale_linetype_manual(values = linetype_map, drop = FALSE) +
    scale_shape_manual(values = shape_map, drop = FALSE) +
    labs(
      title = title_txt,
      x = "log(lambda_gamma)",
      y = y_lab,
      color = "Curve",
      linetype = "Curve",
      shape = "Curve"
    ) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 12, height = 9, dpi = 300)
}

write_solver_metric_plot <- function(metrics_df, y_col, out_file, title_txt, y_lab) {
  shape_map <- c(
    "legacy-PG" = 4,
    "legacy-PN" = 4,
    "new-PG" = 16,
    "new-PN" = 16
  )
  p <- ggplot(metrics_df, aes(x = log(lambda_gamma), y = .data[[y_col]], color = method, group = method, shape = method)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 2, stroke = 1) +
    scale_shape_manual(values = shape_map, drop = FALSE) +
    labs(
      title = title_txt,
      x = "log(lambda_gamma)",
      y = y_lab,
      color = "Method",
      shape = "Method"
    ) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 9, height = 5, dpi = 300)
}

write_solver_benchmark_summary <- function(pairwise_summary, target_tables, out_file) {
  compare_label <- function(value, prefer_smaller = TRUE) {
    if (!is.finite(value)) return("undetermined")
    if (prefer_smaller) {
      if (value < 1 - 1e-8) return("new")
      if (value > 1 + 1e-8) return("legacy")
    } else {
      if (value < -1e-8) return("new")
      if (value > 1e-8) return("legacy")
    }
    "comparable"
  }
  lines <- c(
    "# Solver benchmark summary",
    "",
    "All legacy-vs-new comparisons below use the same profiled centered penalized objective on the same realized training sample.",
    ""
  )
  for (i in seq_len(nrow(pairwise_summary))) {
    row <- pairwise_summary[i, , drop = FALSE]
    time_winner <- compare_label(row$median_time_ratio_new_over_legacy, prefer_smaller = TRUE)
    iter_winner <- compare_label(row$median_outer_iter_ratio_new_over_legacy, prefer_smaller = TRUE)
    kappa_winner <- compare_label(row$median_kappa_diff_new_minus_legacy, prefer_smaller = FALSE)
    loss_match <- if (is.finite(row$mean_rel_objective_gap) && row$mean_rel_objective_gap <= 1e-3) {
      "yes"
    } else {
      "not exactly"
    }
    lines <- c(
      lines,
      sprintf("## %s", row$algorithm),
      sprintf("- More time-efficient on median: %s", time_winner),
      sprintf("- Fewer outer iterations on median: %s", iter_winner),
      sprintf("- Similar profiled training loss level: %s", loss_match),
      sprintf("- Better median kappa(Omega): %s", kappa_winner),
      sprintf("- Mean absolute profiled-objective gap (new vs legacy): %.6e", row$mean_abs_objective_gap),
      sprintf("- Mean relative profiled-objective gap (new vs legacy): %.6e", row$mean_rel_objective_gap),
      sprintf("- Path points where new objective <= legacy objective: %d / %d", row$count_new_no_worse, row$path_points),
      sprintf("- Median time ratio new/legacy: %.6f", row$median_time_ratio_new_over_legacy),
      sprintf("- Median outer-iteration ratio new/legacy: %.6f", row$median_outer_iter_ratio_new_over_legacy),
      sprintf("- Median kappa(Omega) difference new-legacy: %.6e", row$median_kappa_diff_new_minus_legacy),
      ""
    )
  }
  for (nm in names(target_tables)) {
    tab <- target_tables[[nm]]
    lines <- c(
      lines,
      sprintf("## PG target budget %s", nm),
      sprintf("- Target reached under F_PG <= F_PN on %d / %d path points", sum(tab$target_reached, na.rm = TRUE), nrow(tab)),
      sprintf("- Median elapsed time: %.6f", stats::median(tab$elapsed_time_sec, na.rm = TRUE)),
      sprintf("- Median outer iterations: %.6f", stats::median(tab$outer_iters, na.rm = TRUE)),
      sprintf("- Mean final target gap (PG - PN): %.6e", safe_mean(tab$objective_gap_pg_minus_pn)),
      ""
    )
  }
  writeLines(lines, out_file)
}

run_solver_benchmark <- function(benchmark_cfg, solver_cfg, legacy_solver_cfg) {
  if (isTRUE(benchmark_cfg$skip)) {
    return(invisible(NULL))
  }

  cat("\n=== Solver benchmark ===\n")
  print(benchmark_cfg)
  flush.console()

  truth <- generate_benchmark_truth(benchmark_cfg$seed + 1L, benchmark_cfg)
  train <- generate_benchmark_dataset(benchmark_cfg$seed + 2L, truth, benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q)
  bench_study_cfg <- list(K = benchmark_cfg$K, ratio_lambda = benchmark_cfg$ratio_lambda, support_thresh = 1e-8)

  common_lambda_path <- build_centered_scr_lambda_path(train$Xc, train$Yc, benchmark_cfg$K, benchmark_cfg$ratio_lambda)
  centered_data_list <- build_centered_scr_data_list(train, common_lambda_path, solver_cfg)
  ctrl <- build_solver_ctrl(common_lambda_path, solver_cfg, algorithm = "pg")

  legacy_paths <- fit_legacy_scr_paths(train, legacy_solver_cfg, bench_study_cfg, lambda_path_override = common_lambda_path)
  modern_paths <- fit_centered_scr_paths(train, solver_cfg, bench_study_cfg, lambda_path_override = common_lambda_path)

  metrics_df <- bind_rows_safe(list(
    collect_solver_path_metrics(legacy_paths$pn, centered_data_list, "legacy", "PN"),
    collect_solver_path_metrics(modern_paths$pn, centered_data_list, "new", "PN"),
    collect_solver_path_metrics(legacy_paths$pg, centered_data_list, "legacy", "PG"),
    collect_solver_path_metrics(modern_paths$pg, centered_data_list, "new", "PG")
  ))
  write.csv(metrics_df, file.path(OUTPUT_DIR, "solver_benchmark_path_metrics.csv"), row.names = FALSE)

  pairwise_summary <- summarize_solver_pairwise(metrics_df)
  write.csv(pairwise_summary, file.path(OUTPUT_DIR, "solver_benchmark_pairwise_summary.csv"), row.names = FALSE)
  time_table <- summarize_solver_time_table(metrics_df)
  write.csv(time_table, file.path(OUTPUT_DIR, "solver_benchmark_time_table.csv"), row.names = FALSE)
  write_markdown_table(time_table, file.path(OUTPUT_DIR, "solver_benchmark_time_table.md"))

  pn_target_vec <- vapply(modern_paths$pn, function(est) {
    profiled_metrics_from_estimator(est, centered_data_list$Sxx, centered_data_list$Sxy, centered_data_list$Syy,
                                    centered_data_list$n, est$lambda_primary, est$lambda_omega)$penalized_objective_profiled
  }, numeric(1))

  target_tables <- list()
  for (budget in benchmark_cfg$pg_budgets) {
    ctrl_budget <- ctrl
    ctrl_budget$maxit <- as.integer(budget)
    pg_target_raw <- run_centered_pg_path_to_targets(centered_data_list, ctrl_budget, pn_target_vec, cfg = solver_cfg)
    pg_target_est <- lapply(pg_target_raw, convert_centered_fit_to_estimator, x_bar = train$x_bar, y_bar = train$y_bar)
    target_df <- collect_pg_target_metrics(pg_target_est, pn_target_vec, budget, centered_data_list)
    target_tables[[as.character(budget)]] <- target_df
    write.csv(target_df,
              file.path(OUTPUT_DIR, sprintf("solver_benchmark_pg_to_pn_target_budget_%d.csv", budget)),
              row.names = FALSE)
  }

  write_solver_metric_plot(metrics_df, "smooth_loss_profiled",
                           file.path(OUTPUT_DIR, "solver_benchmark_terminated_training_loss_vs_loglambda.png"),
                           "Solver benchmark: terminated profiled training loss",
                           "Profiled training loss at termination")
  write_solver_metric_plot(metrics_df, "penalized_objective_profiled",
                           file.path(OUTPUT_DIR, "solver_benchmark_objective_vs_loglambda.png"),
                           "Solver benchmark: profiled penalized objective",
                           "Profiled penalized objective")
  write_solver_metric_plot(metrics_df, "elapsed_time_sec",
                           file.path(OUTPUT_DIR, "solver_benchmark_time_vs_loglambda.png"),
                           "Solver benchmark: elapsed time",
                           "Elapsed time (sec)")
  write_solver_metric_plot(metrics_df, "outer_iters",
                           file.path(OUTPUT_DIR, "solver_benchmark_iters_vs_loglambda.png"),
                           "Solver benchmark: outer iterations",
                           "Outer iterations")
  write_solver_metric_plot(metrics_df, "kappa",
                           file.path(OUTPUT_DIR, "solver_benchmark_condition_vs_loglambda.png"),
                           "Solver benchmark: kappa(Omega)",
                           "kappa(Omega)")

  write_solver_benchmark_summary(
    pairwise_summary = pairwise_summary,
    target_tables = target_tables,
    out_file = file.path(OUTPUT_DIR, "solver_benchmark_summary.md")
  )

  invisible(list(
    metrics = metrics_df,
    pairwise_summary = pairwise_summary,
    time_table = time_table,
    target_tables = target_tables
  ))
}

run_pg_target_diagnostic_benchmark <- function(diag_cfg, benchmark_cfg, solver_cfg, legacy_solver_cfg) {
  if (isTRUE(diag_cfg$skip)) {
    return(invisible(NULL))
  }

  cat("\n=== PG target diagnostic benchmark ===\n")
  print(diag_cfg)
  flush.console()

  bench_study_cfg <- list(K = benchmark_cfg$K, ratio_lambda = benchmark_cfg$ratio_lambda, support_thresh = 1e-8)
  metrics_all <- list()
  ref_rows <- list()
  idx <- 1L
  out_prefix <- diag_cfg$output_prefix
  legacy_pg_cfg <- legacy_solver_cfg
  legacy_pg_cfg$omega_prox_admm_pg$tol_Omega_ADMM <- diag_cfg$omega_prox_tol
  legacy_pg_cfg$omega_prox_admm_pg$max_iter <- as.integer(max(1L, diag_cfg$max_iter_omega_prox))
  legacy_dualitygap_pg_cfg <- legacy_pg_cfg
  legacy_dualitygap_pg_cfg$omega_prox_admm_pg$stop_mode <- "duality_gap"
  legacy_dualitygap_pg_cfg <- scale_pg_dual_gap_tol(legacy_dualitygap_pg_cfg, diag_cfg$dual_gap_tol_multiplier)
  dualgap_new_solver_cfg <- solver_cfg
  dualgap_new_solver_cfg$omega_prox_admm_pg$tol_Omega_ADMM <- diag_cfg$omega_prox_tol
  dualgap_new_solver_cfg$omega_prox_admm_pg$max_iter <- as.integer(max(1L, diag_cfg$max_iter_omega_prox))
  dualgap_new_solver_cfg <- scale_pg_dual_gap_tol(dualgap_new_solver_cfg, diag_cfg$dual_gap_tol_multiplier)
  diag_cfg$legacy_omega_stop_mode <- legacy_pg_cfg$omega_prox_admm_pg$stop_mode
  diag_cfg$legacy_new_omega_stop_mode <- legacy_dualitygap_pg_cfg$omega_prox_admm_pg$stop_mode
  diag_cfg$new_omega_stop_mode <- dualgap_new_solver_cfg$omega_prox_admm_pg$stop_mode
  diag_cfg$legacy_omega_tol <- legacy_pg_cfg$omega_prox_admm_pg$tol_Omega_ADMM
  diag_cfg$legacy_new_omega_tol <- legacy_dualitygap_pg_cfg$omega_prox_admm_pg$tol_Omega_ADMM
  diag_cfg$new_omega_tol <- dualgap_new_solver_cfg$omega_prox_admm_pg$tol_Omega_ADMM
  diag_cfg$legacy_omega_max_iter <- legacy_pg_cfg$omega_prox_admm_pg$max_iter
  diag_cfg$legacy_new_omega_max_iter <- legacy_dualitygap_pg_cfg$omega_prox_admm_pg$max_iter
  diag_cfg$new_omega_max_iter <- dualgap_new_solver_cfg$omega_prox_admm_pg$max_iter

  for (kappa_target in diag_cfg$omega_kappa_grid) {
    kappa_cfg <- benchmark_cfg
    kappa_cfg$omega_kappa <- as.numeric(kappa_target)

    truth <- generate_benchmark_truth(benchmark_cfg$seed + 1L, kappa_cfg)
    train <- generate_benchmark_dataset(benchmark_cfg$seed + 2L, truth, benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q)

    common_lambda_path <- build_centered_scr_lambda_path(train$Xc, train$Yc, benchmark_cfg$K, benchmark_cfg$ratio_lambda)
    centered_data_list <- build_centered_scr_data_list(train, common_lambda_path, solver_cfg)
    legacy_data_list <- build_scr_data_list(train, common_lambda_path, legacy_solver_cfg)

    if (identical(diag_cfg$pn_ref_generation, "legacy")) {
      pn_ref_cfg <- override_outer_solver_tol(legacy_solver_cfg, algorithm = "pn", tol = benchmark_cfg$pn_solver_tol)
      pn_ref_fit <- fit_legacy_scr_algorithm_path(train, pn_ref_cfg, bench_study_cfg, algorithm = "pn", lambda_path_override = common_lambda_path)
      pn_ref_est <- lapply(pn_ref_fit$raw_path, convert_legacy_fit_to_estimator, x_bar = train$x_bar)
    } else {
      pn_ref_cfg <- override_outer_solver_tol(solver_cfg, algorithm = "pn", tol = benchmark_cfg$pn_solver_tol)
      pn_ref_fit <- fit_centered_scr_algorithm_path(train, pn_ref_cfg, bench_study_cfg, algorithm = "pn", lambda_path_override = common_lambda_path)
      pn_ref_est <- lapply(pn_ref_fit$raw_path, convert_centered_fit_to_estimator, x_bar = train$x_bar, y_bar = train$y_bar)
    }

    pn_ref_vec <- vapply(pn_ref_est, function(est) {
      profiled_metrics_from_estimator(
        estimator = est,
        Sxx = centered_data_list$Sxx,
        Sxy = centered_data_list$Sxy,
        Syy = centered_data_list$Syy,
        n = centered_data_list$n,
        lambda_gamma = est$lambda_primary,
        lambda_Omega = est$lambda_omega
      )$penalized_objective_profiled
    }, numeric(1))
    target_vec <- pn_ref_vec * (1 + diag_cfg$target_relaxation)

    ref_rows[[idx]] <- data.frame(
      kappa_target = kappa_target,
      reference_generation = diag_cfg$pn_ref_generation,
      target_relaxation = diag_cfg$target_relaxation,
      path_index = common_lambda_path$step,
      lambda_gamma = common_lambda_path$lambda_gamma,
      lambda_omega = common_lambda_path$lambda_Omega,
      pn_reference_loss = pn_ref_vec,
      target_loss_ref = target_vec,
      stringsAsFactors = FALSE
    )
    idx <- idx + 1L

    legacy_target_cfg <- legacy_pg_cfg
    legacy_target_cfg$pg_target$max_iter <- as.integer(diag_cfg$pg_maxit)
    legacy_target_cfg$pg_target$target_eps <- 0
    legacy_ctrl <- build_solver_ctrl(common_lambda_path, legacy_target_cfg, algorithm = "pg")
    legacy_ctrl$maxit <- as.integer(diag_cfg$pg_maxit)
    legacy_ctrl$target_eps <- 0
    legacy_target_eval_fns <- lapply(seq_len(nrow(common_lambda_path)), function(i) {
      lambda_gamma_i <- common_lambda_path$lambda_gamma[i]
      lambda_omega_i <- common_lambda_path$lambda_Omega[i]
      force(lambda_gamma_i)
      force(lambda_omega_i)
      function(gamma_aug, Omega) {
        Omega_eval <- sanitize_omega(Omega)
        Oinv_eval <- safe_inv_psd(Omega_eval)
        gamma_eval <- gamma_aug[-1, , drop = FALSE]
        profiled_loss_fn(
          gamma_eval, Omega_eval,
          centered_data_list$Sxx, centered_data_list$Sxy, centered_data_list$Syy, centered_data_list$n,
          lambda_gamma_i, lambda_omega_i,
          Oinv = Oinv_eval
        )
      }
    })
    legacy_pg_target_raw <- run_pg_path_to_pn_targets(
      data_list = legacy_data_list,
      ctrl = legacy_ctrl,
      pn_target_loss_vec = target_vec,
      target_eval_fns = legacy_target_eval_fns,
      cfg = legacy_target_cfg
    )
    legacy_pg_target_est <- lapply(legacy_pg_target_raw, convert_legacy_fit_to_estimator, x_bar = train$x_bar)
    metrics_all[[idx]] <- collect_pg_target_diagnostic_metrics(
      est_path = legacy_pg_target_est,
      target_vec = target_vec,
      data_list = centered_data_list,
      solver_generation = "legacy",
      kappa_target = kappa_target,
      reference_generation = diag_cfg$pn_ref_generation,
      target_relaxation = diag_cfg$target_relaxation
    )
    idx <- idx + 1L

    legacy_new_target_cfg <- legacy_dualitygap_pg_cfg
    legacy_new_target_cfg$pg_target$max_iter <- as.integer(diag_cfg$pg_maxit)
    legacy_new_target_cfg$pg_target$target_eps <- 0
    legacy_new_ctrl <- build_solver_ctrl(common_lambda_path, legacy_new_target_cfg, algorithm = "pg")
    legacy_new_ctrl$maxit <- as.integer(diag_cfg$pg_maxit)
    legacy_new_ctrl$target_eps <- 0
    legacy_new_pg_target_raw <- run_pg_path_to_pn_targets(
      data_list = legacy_data_list,
      ctrl = legacy_new_ctrl,
      pn_target_loss_vec = target_vec,
      target_eval_fns = legacy_target_eval_fns,
      cfg = legacy_new_target_cfg
    )
    legacy_new_pg_target_est <- lapply(legacy_new_pg_target_raw, convert_legacy_fit_to_estimator, x_bar = train$x_bar)
    metrics_all[[idx]] <- collect_pg_target_diagnostic_metrics(
      est_path = legacy_new_pg_target_est,
      target_vec = target_vec,
      data_list = centered_data_list,
      solver_generation = "legacy_new",
      kappa_target = kappa_target,
      reference_generation = diag_cfg$pn_ref_generation,
      target_relaxation = diag_cfg$target_relaxation
    )
    idx <- idx + 1L

    new_target_cfg <- dualgap_new_solver_cfg
    new_target_cfg$pg_target$max_iter <- as.integer(diag_cfg$pg_maxit)
    new_target_cfg$pg_target$target_eps <- 0
    new_ctrl <- build_solver_ctrl(common_lambda_path, new_target_cfg, algorithm = "pg")
    new_ctrl$maxit <- as.integer(diag_cfg$pg_maxit)
    new_ctrl$target_eps <- 0
    new_pg_target_raw <- run_centered_pg_path_to_targets(centered_data_list, new_ctrl, target_vec, cfg = new_target_cfg)
    new_pg_target_est <- lapply(new_pg_target_raw, convert_centered_fit_to_estimator, x_bar = train$x_bar, y_bar = train$y_bar)
    metrics_all[[idx]] <- collect_pg_target_diagnostic_metrics(
      est_path = new_pg_target_est,
      target_vec = target_vec,
      data_list = centered_data_list,
      solver_generation = "new",
      kappa_target = kappa_target,
      reference_generation = diag_cfg$pn_ref_generation,
      target_relaxation = diag_cfg$target_relaxation
    )
    idx <- idx + 1L
  }

  ref_df <- bind_rows_safe(ref_rows)
  metrics_df <- bind_rows_safe(metrics_all)
  time_summary <- summarize_pg_target_diagnostic_time(metrics_df)
  overall_time <- summarize_pg_target_diagnostic_time_overall(time_summary)
  pairwise_summary <- summarize_pg_target_diagnostic_pairwise(metrics_df)

  write.csv(ref_df, file.path(OUTPUT_DIR, sprintf("%s_reference.csv", out_prefix)), row.names = FALSE)
  write.csv(metrics_df, file.path(OUTPUT_DIR, sprintf("%s_path_metrics.csv", out_prefix)), row.names = FALSE)
  write.csv(time_summary, file.path(OUTPUT_DIR, sprintf("%s_time_summary.csv", out_prefix)), row.names = FALSE)
  write.csv(overall_time, file.path(OUTPUT_DIR, sprintf("%s_time_summary_overall.csv", out_prefix)), row.names = FALSE)
  write.csv(pairwise_summary, file.path(OUTPUT_DIR, sprintf("%s_pairwise_summary.csv", out_prefix)), row.names = FALSE)
  write_markdown_table(time_summary, file.path(OUTPUT_DIR, sprintf("%s_time_summary.md", out_prefix)))
  write_markdown_table(overall_time, file.path(OUTPUT_DIR, sprintf("%s_time_summary_overall.md", out_prefix)))
  write_markdown_table(pairwise_summary, file.path(OUTPUT_DIR, sprintf("%s_pairwise_summary.md", out_prefix)))

  write_pg_target_diagnostic_plot(
    metrics_df,
    y_col = "pg_penalized_objective_profiled",
    out_file = file.path(OUTPUT_DIR, sprintf("%s_terminated_training_loss_vs_loglambda.png", out_prefix)),
    title_txt = "PG diagnostic: terminated profiled penalized loss",
    y_lab = "Profiled penalized loss at termination"
  )
  write_pg_target_diagnostic_plot(
    metrics_df,
    y_col = "elapsed_time_sec",
    out_file = file.path(OUTPUT_DIR, sprintf("%s_time_vs_loglambda.png", out_prefix)),
    title_txt = "PG diagnostic: elapsed time to PN-reference target",
    y_lab = "Elapsed time to target/stop (sec)"
  )
  write_pg_target_diagnostic_plot(
    metrics_df,
    y_col = "outer_iters",
    out_file = file.path(OUTPUT_DIR, sprintf("%s_outer_iters_vs_loglambda.png", out_prefix)),
    title_txt = "PG diagnostic: outer iterations to PN-reference target",
    y_lab = "Outer iterations to target/stop"
  )
  write_pg_target_diagnostic_html(
    diag_cfg = diag_cfg,
    time_summary = time_summary,
    overall_time = overall_time,
    pairwise_summary = pairwise_summary,
    out_file = file.path(OUTPUT_DIR, sprintf("%s.html", out_prefix))
  )

  invisible(list(
    reference = ref_df,
    metrics = metrics_df,
    time_summary = time_summary,
    overall_time = overall_time,
    pairwise_summary = pairwise_summary
  ))
}

run_kappa_tol_benchmark <- function(benchmark_cfg, solver_cfg, legacy_solver_cfg) {
  if (isTRUE(benchmark_cfg$skip_kappa_tol_benchmark)) {
    return(invisible(NULL))
  }

  cat("\n=== Kappa x solver-tolerance benchmark ===\n")
  print(list(
    omega_kappa_grid = benchmark_cfg$omega_kappa_grid,
    pn_solver_tol = benchmark_cfg$pn_solver_tol,
    pn_outer_maxit = benchmark_cfg$pn_outer_maxit,
    pg_solver_tols = benchmark_cfg$pg_solver_tols,
    pg_single_min_iter = benchmark_cfg$pg_single_min_iter,
    pg_aggressive_min_iter = benchmark_cfg$pg_aggressive_min_iter
  ))
  flush.console()

  bench_study_cfg <- list(K = benchmark_cfg$K, ratio_lambda = benchmark_cfg$ratio_lambda, support_thresh = 1e-8)
  metrics_all <- list()
  idx <- 1L

  for (kappa_target in benchmark_cfg$omega_kappa_grid) {
    kappa_cfg <- benchmark_cfg
    kappa_cfg$omega_kappa <- as.numeric(kappa_target)

    truth <- generate_benchmark_truth(benchmark_cfg$seed + 1L, kappa_cfg)
    train <- generate_benchmark_dataset(benchmark_cfg$seed + 2L, truth, benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q)

    common_lambda_path <- build_centered_scr_lambda_path(train$Xc, train$Yc, benchmark_cfg$K, benchmark_cfg$ratio_lambda)
    centered_data_list <- build_centered_scr_data_list(train, common_lambda_path, solver_cfg)

    for (solver_generation in c("legacy", "new")) {
      base_cfg <- if (identical(solver_generation, "legacy")) legacy_solver_cfg else solver_cfg

      pn_cfg <- override_pn_benchmark_settings(
        base_cfg,
        outer_maxit = benchmark_cfg$pn_outer_maxit,
        solver_tol = benchmark_cfg$pn_solver_tol
      )
      pn_fit <- if (identical(solver_generation, "legacy")) {
        fit_legacy_scr_algorithm_path(train, pn_cfg, bench_study_cfg, algorithm = "pn", lambda_path_override = common_lambda_path)
      } else {
        fit_centered_scr_algorithm_path(train, pn_cfg, bench_study_cfg, algorithm = "pn", lambda_path_override = common_lambda_path)
      }
      pn_curve <- sprintf("PN_tol_%s", format_solver_tol(benchmark_cfg$pn_solver_tol))
      metrics_all[[idx]] <- collect_kappa_tol_path_metrics(
        est_path = pn_fit$est_path,
        data_list = centered_data_list,
        solver_generation = solver_generation,
        algorithm = "PN",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pn_solver_tol,
        method_curve = pn_curve
      )
      idx <- idx + 1L

      for (pg_tol in benchmark_cfg$pg_solver_tols) {
        pg_cfg <- override_pg_benchmark_settings(
          base_cfg,
          min_iter = benchmark_cfg$pg_single_min_iter,
          solver_tol = pg_tol
        )
        pg_fit <- if (identical(solver_generation, "legacy")) {
          fit_legacy_scr_algorithm_path(train, pg_cfg, bench_study_cfg, algorithm = "pg", lambda_path_override = common_lambda_path)
        } else {
          fit_centered_scr_algorithm_path(train, pg_cfg, bench_study_cfg, algorithm = "pg", lambda_path_override = common_lambda_path)
        }
        pg_curve <- sprintf("PG_tol_%s", format_solver_tol(pg_tol))
        metrics_all[[idx]] <- collect_kappa_tol_path_metrics(
          est_path = pg_fit$est_path,
          data_list = centered_data_list,
          solver_generation = solver_generation,
          algorithm = "PG",
          kappa_target = kappa_target,
          solver_tol = pg_tol,
          method_curve = pg_curve
        )
        idx <- idx + 1L
      }
    }
  }

  metrics_df <- bind_rows_safe(metrics_all)
  write.csv(metrics_df, file.path(OUTPUT_DIR, "solver_kappa_tol_path_metrics.csv"), row.names = FALSE)

  combo_time <- summarize_kappa_tol_time_by_combo(metrics_df)
  write.csv(combo_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_by_combo.csv"), row.names = FALSE)
  write_markdown_table(combo_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_by_combo.md"))

  overall_time <- summarize_kappa_tol_time_overall(combo_time)
  write.csv(overall_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_overall.csv"), row.names = FALSE)
  write_markdown_table(overall_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_overall.md"))

  write_kappa_tol_metric_plot(
    metrics_df,
    y_col = "penalized_objective_profiled",
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_penalized_loss_vs_loglambda.png"),
    title_txt = "Kappa x solver-tolerance benchmark: penalized training loss",
    y_lab = "Penalized training loss"
  )
  write_kappa_tol_metric_plot(
    metrics_df,
    y_col = "outer_iters",
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_outer_iters_vs_loglambda.png"),
    title_txt = "Kappa x solver-tolerance benchmark: outer iterations",
    y_lab = "Outer iterations"
  )
  write_kappa_tol_metric_plot(
    metrics_df,
    y_col = "elapsed_time_sec",
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_time_vs_loglambda.png"),
    title_txt = "Kappa x solver-tolerance benchmark: elapsed time",
    y_lab = "Elapsed time (sec)"
  )

  write_kappa_tol_summary(
    metrics_df = metrics_df,
    combo_df = combo_time,
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_summary.md")
  )

  invisible(list(
    metrics = metrics_df,
    combo_time = combo_time,
    overall_time = overall_time
  ))
}

refresh_kappa_tol_full_report_pg_only <- function(benchmark_cfg, solver_cfg, legacy_solver_cfg,
                                                  existing_metrics_file = file.path(OUTPUT_DIR, "solver_kappa_tol_path_metrics.csv")) {
  cat("\n=== Refresh kappa-tol full report: PG only ===\n")
  print(list(
    omega_kappa_grid = benchmark_cfg$omega_kappa_grid,
    pg_single_outer_maxit = benchmark_cfg$pg_single_outer_maxit,
    pg_single_min_iter = benchmark_cfg$pg_single_min_iter,
    pg_single_omega_maxit = benchmark_cfg$pg_single_omega_maxit,
    pg_single_omega_tol = benchmark_cfg$pg_single_omega_tol,
    pg_single_solver_tol = benchmark_cfg$pg_single_solver_tol,
    pg_aggressive_outer_maxit = benchmark_cfg$pg_aggressive_outer_maxit,
    pg_aggressive_min_iter = benchmark_cfg$pg_aggressive_min_iter,
    pg_aggressive_omega_maxit = benchmark_cfg$pg_aggressive_omega_maxit,
    pg_aggressive_omega_tol = benchmark_cfg$pg_aggressive_omega_tol,
    pg_aggressive_solver_tol = benchmark_cfg$pg_aggressive_solver_tol
  ))
  flush.console()

  pn_metrics <- read_existing_kappa_tol_pn_metrics(existing_metrics_file)
  if (nrow(pn_metrics) == 0) {
    stop("Existing PN metrics were not found in ", existing_metrics_file, ". PN should remain unchanged for this refresh.")
  }

  bench_study_cfg <- list(K = benchmark_cfg$K, ratio_lambda = benchmark_cfg$ratio_lambda, support_thresh = 1e-8)
  pg_metrics_all <- list()
  idx <- 1L

  for (kappa_target in benchmark_cfg$omega_kappa_grid) {
    kappa_cfg <- benchmark_cfg
    kappa_cfg$omega_kappa <- as.numeric(kappa_target)

    truth <- generate_benchmark_truth(benchmark_cfg$seed + 1L, kappa_cfg)
    train <- generate_benchmark_dataset(benchmark_cfg$seed + 2L, truth, benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q)

    common_lambda_path <- build_centered_scr_lambda_path(train$Xc, train$Yc, benchmark_cfg$K, benchmark_cfg$ratio_lambda)
    centered_data_list <- build_centered_scr_data_list(train, common_lambda_path, solver_cfg)

    legacy_pg_cfg <- override_pg_benchmark_settings(
      legacy_solver_cfg,
      outer_maxit = benchmark_cfg$pg_single_outer_maxit,
      min_iter = benchmark_cfg$pg_single_min_iter,
      omega_maxit = benchmark_cfg$pg_single_omega_maxit,
      omega_tol = benchmark_cfg$pg_single_omega_tol,
      omega_stop_mode = legacy_solver_cfg$omega_prox_admm_pg$stop_mode,
      solver_tol = benchmark_cfg$pg_single_solver_tol
    )
    aggressive_pg_cfg <- override_pg_benchmark_settings(
      legacy_solver_cfg,
      outer_maxit = benchmark_cfg$pg_aggressive_outer_maxit,
      min_iter = benchmark_cfg$pg_aggressive_min_iter,
      omega_maxit = benchmark_cfg$pg_aggressive_omega_maxit,
      omega_tol = benchmark_cfg$pg_aggressive_omega_tol,
      omega_stop_mode = "duality_gap",
      solver_tol = benchmark_cfg$pg_aggressive_solver_tol
    )
    new_pg_cfg <- override_pg_benchmark_settings(
      solver_cfg,
      outer_maxit = benchmark_cfg$pg_single_outer_maxit,
      min_iter = benchmark_cfg$pg_single_min_iter,
      omega_maxit = benchmark_cfg$pg_single_omega_maxit,
      omega_tol = benchmark_cfg$pg_single_omega_tol,
      omega_stop_mode = solver_cfg$omega_prox_admm_pg$stop_mode,
      solver_tol = benchmark_cfg$pg_single_solver_tol
    )

    pg_curve <- "PG_cfg_1000_200_1e-4"
    legacy_pg_fit <- fit_legacy_scr_algorithm_path(train, legacy_pg_cfg, bench_study_cfg, algorithm = "pg", lambda_path_override = common_lambda_path)
    pg_metrics_all[[idx]] <- collect_kappa_tol_path_metrics(
      est_path = legacy_pg_fit$est_path,
      data_list = centered_data_list,
      solver_generation = "legacy",
      algorithm = "PG",
      kappa_target = kappa_target,
      solver_tol = benchmark_cfg$pg_single_solver_tol,
      method_curve = pg_curve
    )
    idx <- idx + 1L

    aggressive_curve <- "PG_aggressive_5000_1_1e-4"
    aggressive_pg_fit <- fit_legacy_scr_algorithm_path(train, aggressive_pg_cfg, bench_study_cfg, algorithm = "pg", lambda_path_override = common_lambda_path)
    pg_metrics_all[[idx]] <- collect_kappa_tol_path_metrics(
      est_path = aggressive_pg_fit$est_path,
      data_list = centered_data_list,
      solver_generation = "aggressive",
      algorithm = "PG",
      kappa_target = kappa_target,
      solver_tol = benchmark_cfg$pg_aggressive_solver_tol,
      method_curve = aggressive_curve
    )
    idx <- idx + 1L

    new_pg_fit <- fit_centered_scr_algorithm_path(train, new_pg_cfg, bench_study_cfg, algorithm = "pg", lambda_path_override = common_lambda_path)
    pg_metrics_all[[idx]] <- collect_kappa_tol_path_metrics(
      est_path = new_pg_fit$est_path,
      data_list = centered_data_list,
      solver_generation = "new",
      algorithm = "PG",
      kappa_target = kappa_target,
      solver_tol = benchmark_cfg$pg_single_solver_tol,
      method_curve = pg_curve
    )
    idx <- idx + 1L
  }

  metrics_df <- bind_rows_safe(c(list(pn_metrics), pg_metrics_all))
  combo_time <- summarize_kappa_tol_time_by_combo(metrics_df)
  overall_time <- summarize_kappa_tol_time_overall(combo_time)

  write.csv(metrics_df, file.path(OUTPUT_DIR, "solver_kappa_tol_path_metrics.csv"), row.names = FALSE)
  write.csv(combo_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_by_combo.csv"), row.names = FALSE)
  write_markdown_table(combo_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_by_combo.md"))
  write.csv(overall_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_overall.csv"), row.names = FALSE)
  write_markdown_table(overall_time, file.path(OUTPUT_DIR, "solver_kappa_tol_time_totals_overall.md"))

    write_kappa_tol_metric_plot(
    metrics_df,
    y_col = "penalized_objective_profiled",
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_penalized_loss_vs_loglambda.png"),
    title_txt = "Kappa benchmark: PN baseline, PG(1000,200,1e-4), and aggressive PG(5000,1,1e-4)",
    y_lab = "Penalized training loss"
  )
  write_kappa_tol_metric_plot(
    metrics_df,
    y_col = "outer_iters",
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_outer_iters_vs_loglambda.png"),
    title_txt = "Kappa benchmark: outer iterations for PN baseline, PG(1000,200,1e-4), and aggressive PG(5000,1,1e-4)",
    y_lab = "Outer iterations"
  )
  write_kappa_tol_metric_plot(
    metrics_df,
    y_col = "elapsed_time_sec",
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_time_vs_loglambda.png"),
    title_txt = "Kappa benchmark: elapsed time for PN baseline, PG(1000,200,1e-4), and aggressive PG(5000,1,1e-4)",
    y_lab = "Elapsed time (sec)"
  )
  write_kappa_tol_summary(
    metrics_df = metrics_df,
    combo_df = combo_time,
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_summary.md")
  )
  write_kappa_tol_full_report(
    metrics_df = metrics_df,
    combo_df = combo_time,
    overall_df = overall_time,
    benchmark_cfg = benchmark_cfg,
    out_file = file.path(OUTPUT_DIR, "solver_kappa_tol_full_report.html")
  )
  write_kappa_tol_full_report(
    metrics_df = metrics_df,
    combo_df = combo_time,
    overall_df = overall_time,
    benchmark_cfg = benchmark_cfg,
    out_file = file.path(OUTPUT_DIR, sprintf("solver_kappa_tol_full_report_%s.html", format(Sys.time(), "%B%d")))
  )

  invisible(list(
    metrics = metrics_df,
    combo_time = combo_time,
    overall_time = overall_time
  ))
}

run_aggressive_pn_comparison <- function(benchmark_cfg, solver_cfg,
                                         existing_metrics_file = file.path(OUTPUT_DIR, "solver_kappa_tol_path_metrics.csv")) {
  cat("\n=== aggressive_PN comparison ===\n")
  print(list(
    omega_kappa_grid = benchmark_cfg$omega_kappa_grid,
    pn_solver_tol = benchmark_cfg$pn_solver_tol,
    pn_outer_maxit = benchmark_cfg$pn_outer_maxit,
    pn_aggressive_omega_maxit = benchmark_cfg$pn_aggressive_omega_maxit,
    pn_aggressive_omega_tol = benchmark_cfg$pn_aggressive_omega_tol
  ))
  flush.console()

  bench_study_cfg <- list(K = benchmark_cfg$K, ratio_lambda = benchmark_cfg$ratio_lambda, support_thresh = 1e-8)
  existing_new_pn <- read_existing_metrics_subset(existing_metrics_file, algorithm = "PN", solver_generation = "new")
  if (nrow(existing_new_pn) > 0) {
    existing_new_pn$method_curve <- "new_PN"
    existing_new_pn$curve_label <- "new_PN"
  }

  aggressive_pn_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol,
    omega_maxit = benchmark_cfg$pn_aggressive_omega_maxit,
    omega_tol = benchmark_cfg$pn_aggressive_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  )
  new_pn_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol
  )

  aggressive_metrics <- list()
  new_metrics_fallback <- list()
  idx <- 1L
  idx_new <- 1L

  for (kappa_target in benchmark_cfg$omega_kappa_grid) {
    kappa_cfg <- benchmark_cfg
    kappa_cfg$omega_kappa <- as.numeric(kappa_target)
    truth <- generate_benchmark_truth(benchmark_cfg$seed + 1L, kappa_cfg)
    train <- generate_benchmark_dataset(benchmark_cfg$seed + 2L, truth, benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q)
    common_lambda_path <- build_centered_scr_lambda_path(train$Xc, train$Yc, benchmark_cfg$K, benchmark_cfg$ratio_lambda)
    centered_data_list <- build_centered_scr_data_list(train, common_lambda_path, solver_cfg)

    existing_kappa_rows <- existing_new_pn[existing_new_pn$kappa_target == as.integer(kappa_target), , drop = FALSE]
    if (nrow(existing_kappa_rows) != nrow(common_lambda_path)) {
      new_pn_fit <- fit_centered_scr_algorithm_path(train, new_pn_cfg, bench_study_cfg, algorithm = "pn", lambda_path_override = common_lambda_path)
      new_metrics_fallback[[idx_new]] <- collect_kappa_tol_path_metrics(
        est_path = new_pn_fit$est_path,
        data_list = centered_data_list,
        solver_generation = "new",
        algorithm = "PN",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pn_solver_tol,
        method_curve = "new_PN"
      )
      idx_new <- idx_new + 1L
    }

    aggressive_fit <- fit_centered_scr_algorithm_path(train, aggressive_pn_cfg, bench_study_cfg, algorithm = "pn", lambda_path_override = common_lambda_path)
    aggressive_metrics[[idx]] <- collect_kappa_tol_path_metrics(
      est_path = aggressive_fit$est_path,
      data_list = centered_data_list,
      solver_generation = "aggressive_PN",
      algorithm = "PN",
      kappa_target = kappa_target,
      solver_tol = benchmark_cfg$pn_solver_tol,
      method_curve = "aggressive_PN_omega1"
    )
    idx <- idx + 1L
  }

  new_metrics_df <- if (length(new_metrics_fallback) > 0) bind_rows_safe(new_metrics_fallback) else existing_new_pn
  aggressive_df <- bind_rows_safe(aggressive_metrics)
  metrics_df <- bind_rows_safe(list(new_metrics_df, aggressive_df))
  metrics_df <- metrics_df[order(metrics_df$kappa_target, metrics_df$solver_generation, metrics_df$path_index), , drop = FALSE]
  rownames(metrics_df) <- NULL

  combo_time <- summarize_kappa_tol_time_by_combo(metrics_df)
  overall_time <- summarize_kappa_tol_time_overall(combo_time)
  pairwise_summary <- summarize_pn_pairwise(metrics_df, a = "new", b = "aggressive_PN")

  write.csv(metrics_df, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_metrics.csv"), row.names = FALSE)
  write.csv(combo_time, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_time_by_kappa.csv"), row.names = FALSE)
  write.csv(overall_time, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_time_overall.csv"), row.names = FALSE)
  write.csv(pairwise_summary, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_pairwise_summary.csv"), row.names = FALSE)
  write_markdown_table(combo_time, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_time_by_kappa.md"))
  write_markdown_table(overall_time, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_time_overall.md"))
  write_markdown_table(pairwise_summary, file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_pairwise_summary.md"))

  write_pn_aggressive_metric_plot(
    metrics_df,
    y_col = "penalized_objective_profiled",
    out_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_penalized_loss_vs_loglambda.png"),
    title_txt = "new PN vs aggressive_PN: penalized training loss",
    y_lab = "Penalized training loss"
  )
  write_pn_aggressive_metric_plot(
    metrics_df,
    y_col = "elapsed_time_sec",
    out_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_time_vs_loglambda.png"),
    title_txt = "new PN vs aggressive_PN: elapsed time",
    y_lab = "Elapsed time (sec)"
  )
  write_pn_aggressive_metric_plot(
    metrics_df,
    y_col = "outer_iters",
    out_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_outer_iters_vs_loglambda.png"),
    title_txt = "new PN vs aggressive_PN: outer iterations",
    y_lab = "Outer iterations"
  )
  write_pn_aggressive_metric_plot(
    metrics_df,
    y_col = "pn_inner_admm_iters_total",
    out_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_pn_inner_iters_vs_loglambda.png"),
    title_txt = "new PN vs aggressive_PN: PN inner ADMM iterations",
    y_lab = "PN inner ADMM iterations"
  )
  write_pn_aggressive_metric_plot(
    metrics_df,
    y_col = "omega_prox_admm_iters_total",
    out_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_omega_iters_vs_loglambda.png"),
    title_txt = "new PN vs aggressive_PN: omega-prox iterations",
    y_lab = "Omega-prox iterations"
  )
  write_pn_aggressive_report(
    metrics_df = metrics_df,
    combo_df = combo_time,
    overall_df = overall_time,
    pairwise_df = pairwise_summary,
    benchmark_cfg = benchmark_cfg,
    out_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare.html")
  )

  cat(sprintf("\nWrote aggressive_PN comparison outputs in %s\n", OUTPUT_DIR))
  invisible(list(
    metrics = metrics_df,
    combo_time = combo_time,
    overall_time = overall_time,
    pairwise = pairwise_summary
  ))
}

write_pn_threeway_metric_plot <- function(metrics_df, y_col, out_file, title_txt, y_lab,
                                          aggressive_curve, super_curve) {
  curve_levels <- c("new_PN", aggressive_curve, super_curve)
  plot_df <- metrics_df[metrics_df$method_curve %in% curve_levels, , drop = FALSE]
  plot_df$method_curve <- factor(plot_df$method_curve, levels = curve_levels)
  plot_df$kappa_target <- factor(plot_df$kappa_target, levels = sort(unique(plot_df$kappa_target)))
  color_values <- setNames(c("#1f77b4", "#d95f02", "#7570b3"), curve_levels)
  linetype_values <- setNames(c("solid", "solid", "solid"), curve_levels)
  shape_values <- setNames(c(17, 4, 15), curve_levels)

  p <- ggplot(
    plot_df,
    aes(
      x = log(lambda_gamma),
      y = .data[[y_col]],
      color = method_curve,
      linetype = method_curve,
      shape = method_curve,
      group = interaction(method_curve, kappa_target)
    )
  ) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.9, stroke = 1) +
    facet_grid(kappa_target ~ ., labeller = label_both) +
    scale_color_manual(values = color_values, drop = FALSE) +
    scale_linetype_manual(values = linetype_values, drop = FALSE) +
    scale_shape_manual(values = shape_values, drop = FALSE) +
    labs(
      title = title_txt,
      x = "log(lambda_gamma)",
      y = y_lab,
      color = "Curve",
      linetype = "Curve",
      shape = "Curve"
    ) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 10, height = 10, dpi = 300)
}

write_pn_threeway_report <- function(metrics_df, combo_df, overall_df, pairwise_df, benchmark_cfg, out_file,
                                     aggressive_curve, super_curve) {
  esc <- function(x) {
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    gsub(">", "&gt;", x, fixed = TRUE)
  }
  fmt_num <- function(x, digits = 6) {
    if (!is.finite(x)) return("NA")
    formatC(x, digits = digits, format = "fg", flag = "#")
  }
  df_to_html <- function(df) {
    if (is.null(df) || nrow(df) == 0) return("<p>No rows available.</p>")
    headers <- paste(sprintf("<th>%s</th>", esc(names(df))), collapse = "")
    rows <- apply(df, 1, function(row) {
      vals <- paste(sprintf("<td>%s</td>", esc(as.character(row))), collapse = "")
      sprintf("<tr>%s</tr>", vals)
    })
    sprintf("<table><thead><tr>%s</tr></thead><tbody>%s</tbody></table>", headers, paste(rows, collapse = ""))
  }

  total_rows <- nrow(metrics_df)
  aggregate_time <- sum(metrics_df$elapsed_time_sec, na.rm = TRUE)
  new_total <- sum(metrics_df$elapsed_time_sec[metrics_df$solver_generation == "new"], na.rm = TRUE)
  aggressive_total <- sum(metrics_df$elapsed_time_sec[metrics_df$solver_generation == "aggressive_PN"], na.rm = TRUE)
  super_total <- sum(metrics_df$elapsed_time_sec[metrics_df$solver_generation == "super_aggressive_PN"], na.rm = TRUE)
  pair_new_vs_aggr <- pairwise_df[pairwise_df$pair == "new_vs_aggressive_PN" & pairwise_df$kappa_target == "overall", , drop = FALSE]
  pair_new_vs_super <- pairwise_df[pairwise_df$pair == "new_vs_super_aggressive_PN" & pairwise_df$kappa_target == "overall", , drop = FALSE]
  pair_aggr_vs_super <- pairwise_df[pairwise_df$pair == "aggressive_PN_vs_super_aggressive_PN" & pairwise_df$kappa_target == "overall", , drop = FALSE]

  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "<meta charset='utf-8' />",
    "<title>new_PN vs aggressive_PN vs super_aggressive_PN</title>",
    "<style>",
    "body { font-family: Georgia, 'Times New Roman', serif; margin: 28px; color: #222; background: #f7f2ea; }",
    "main { max-width: 1120px; margin: 0 auto; }",
    "h1, h2 { margin-bottom: 0.35em; }",
    "p, li { line-height: 1.45; }",
    ".card { background: #fffdfa; border: 1px solid #d9cfbf; padding: 18px 20px; margin: 18px 0; box-shadow: 0 1px 0 rgba(0,0,0,0.04); }",
    "img { max-width: 100%; height: auto; border: 1px solid #d6d6d6; background: white; }",
    "table { width: 100%; border-collapse: collapse; margin-top: 12px; font-size: 14px; }",
    "th, td { border: 1px solid #d8d1c4; padding: 7px 8px; text-align: left; }",
    "th { background: #efe5d6; }",
    "code { background: #efe8df; padding: 1px 4px; border-radius: 3px; }",
    "</style>",
    "</head>",
    "<body>",
    "<main>",
    "  <h1>new_PN vs aggressive_PN vs super_aggressive_PN</h1>",
    sprintf(
      "  <p>Generated on %s using the full benchmark grid <code>kappa in {%s}</code> with <code>K = %d</code>.</p>",
      esc(format(Sys.time(), "%Y-%m-%d")),
      esc(paste(benchmark_cfg$omega_kappa_grid, collapse = ", ")),
      benchmark_cfg$K
    ),
    "  <section class='card'>",
    "    <h2>Configuration</h2>",
    "    <ul>",
    sprintf("      <li><code>new_PN</code> uses the centered PN baseline with outer tolerance <code>%s</code>.</li>", esc(format(benchmark_cfg$pn_solver_tol, scientific = TRUE))),
    sprintf("      <li><code>%s</code> keeps the same centered PN solver but sets <code>omega_prox_admm_pn$max_iter = %d</code>.</li>", esc(aggressive_curve), as.integer(benchmark_cfg$pn_aggressive_omega_maxit)),
    sprintf("      <li><code>%s</code> sets <code>pn_subproblem_admm$max_iter = %d</code> and <code>omega_prox_admm_pn$max_iter = %d</code>.</li>", esc(super_curve), as.integer(benchmark_cfg$pn_super_aggressive_sub_maxit), as.integer(benchmark_cfg$pn_super_aggressive_omega_maxit)),
    sprintf("      <li><code>omega_prox_admm_pn$tol_Omega_ADMM = %.1e</code> for both aggressive variants.</li>", benchmark_cfg$pn_super_aggressive_omega_tol),
    "      <li>All existing PN and omega-prox warm starts are preserved.</li>",
    "    </ul>",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Headline Numbers</h2>",
    "    <ul>",
    sprintf("      <li>Total path rows: <code>%d</code>.</li>", total_rows),
    sprintf("      <li>Aggregate elapsed time across all three solvers: <code>%s</code> seconds.</li>", fmt_num(aggregate_time, 6)),
    sprintf("      <li><code>new_PN</code> total time: <code>%s</code> seconds.</li>", fmt_num(new_total, 6)),
    sprintf("      <li><code>%s</code> total time: <code>%s</code> seconds.</li>", esc(aggressive_curve), fmt_num(aggressive_total, 6)),
    sprintf("      <li><code>%s</code> total time: <code>%s</code> seconds.</li>", esc(super_curve), fmt_num(super_total, 6)),
    if (nrow(pair_new_vs_aggr) > 0) sprintf("      <li><code>%s / new_PN</code> median time ratio: <code>%s</code>.</li>", esc(aggressive_curve), fmt_num(pair_new_vs_aggr$median_time_ratio_b_over_a[1], 6)) else NULL,
    if (nrow(pair_new_vs_super) > 0) sprintf("      <li><code>%s / new_PN</code> median time ratio: <code>%s</code>.</li>", esc(super_curve), fmt_num(pair_new_vs_super$median_time_ratio_b_over_a[1], 6)) else NULL,
    if (nrow(pair_aggr_vs_super) > 0) sprintf("      <li><code>%s / %s</code> median time ratio: <code>%s</code>.</li>", esc(super_curve), esc(aggressive_curve), fmt_num(pair_aggr_vs_super$median_time_ratio_b_over_a[1], 6)) else NULL,
    "    </ul>",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Penalized Training Loss</h2>",
    "    <img src='solver_pn_threeway_compare_penalized_loss_vs_loglambda.png' alt='PN penalized loss vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Elapsed Time</h2>",
    "    <img src='solver_pn_threeway_compare_time_vs_loglambda.png' alt='PN elapsed time vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Outer Iterations</h2>",
    "    <img src='solver_pn_threeway_compare_outer_iters_vs_loglambda.png' alt='PN outer iterations vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>PN Inner ADMM Iterations</h2>",
    "    <img src='solver_pn_threeway_compare_pn_inner_iters_vs_loglambda.png' alt='PN inner ADMM iterations vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Omega-Prox Iterations</h2>",
    "    <img src='solver_pn_threeway_compare_omega_iters_vs_loglambda.png' alt='PN omega prox iterations vs log lambda' />",
    "  </section>",
    "  <section class='card'>",
    "    <h2>Pairwise Summary</h2>",
    df_to_html(pairwise_df),
    "  </section>",
    "  <section class='card'>",
    "    <h2>Overall Time Summary</h2>",
    df_to_html(overall_df),
    "  </section>",
    "  <section class='card'>",
    "    <h2>Time By Kappa</h2>",
    df_to_html(combo_df),
    "  </section>",
    "</main>",
    "</body>",
    "</html>"
  )

  writeLines(lines, out_file, useBytes = TRUE)
}

run_pn_threeway_comparison <- function(benchmark_cfg, solver_cfg,
                                       existing_new_metrics_file = file.path(OUTPUT_DIR, "solver_kappa_tol_path_metrics.csv"),
                                       existing_aggressive_metrics_file = file.path(OUTPUT_DIR, "solver_pn_aggressive_compare_metrics.csv")) {
  cat("\n=== PN three-way comparison ===\n")
  print(list(
    omega_kappa_grid = benchmark_cfg$omega_kappa_grid,
    pn_solver_tol = benchmark_cfg$pn_solver_tol,
    pn_outer_maxit = benchmark_cfg$pn_outer_maxit,
    pn_aggressive_omega_maxit = benchmark_cfg$pn_aggressive_omega_maxit,
    pn_aggressive_omega_tol = benchmark_cfg$pn_aggressive_omega_tol,
    pn_super_aggressive_sub_maxit = benchmark_cfg$pn_super_aggressive_sub_maxit,
    pn_super_aggressive_omega_maxit = benchmark_cfg$pn_super_aggressive_omega_maxit,
    pn_super_aggressive_omega_tol = benchmark_cfg$pn_super_aggressive_omega_tol
  ))
  flush.console()

  aggressive_curve <- sprintf("aggressive_PN_omega%d", as.integer(benchmark_cfg$pn_aggressive_omega_maxit))
  super_curve <- sprintf(
    "super_aggressive_PN_sub%d_omega%d",
    as.integer(benchmark_cfg$pn_super_aggressive_sub_maxit),
    as.integer(benchmark_cfg$pn_super_aggressive_omega_maxit)
  )

  bench_study_cfg <- list(K = benchmark_cfg$K, ratio_lambda = benchmark_cfg$ratio_lambda, support_thresh = 1e-8)
  existing_new_pn <- read_existing_metrics_subset(existing_new_metrics_file, algorithm = "PN", solver_generation = "new")
  if (nrow(existing_new_pn) > 0) {
    existing_new_pn$method_curve <- "new_PN"
    existing_new_pn$curve_label <- "new_PN"
  }
  existing_aggressive_pn <- read_existing_metrics_subset(existing_aggressive_metrics_file, algorithm = "PN", solver_generation = "aggressive_PN")
  if (nrow(existing_aggressive_pn) > 0) {
    existing_aggressive_pn$method_curve <- aggressive_curve
    existing_aggressive_pn$curve_label <- aggressive_curve
  }

  new_pn_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol
  )
  aggressive_pn_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol,
    omega_maxit = benchmark_cfg$pn_aggressive_omega_maxit,
    omega_tol = benchmark_cfg$pn_aggressive_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  )
  super_pn_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = benchmark_cfg$pn_outer_maxit,
    solver_tol = benchmark_cfg$pn_solver_tol,
    pn_sub_maxit = benchmark_cfg$pn_super_aggressive_sub_maxit,
    omega_maxit = benchmark_cfg$pn_super_aggressive_omega_maxit,
    omega_tol = benchmark_cfg$pn_super_aggressive_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  )

  new_metrics_fallback <- list()
  aggressive_metrics_fallback <- list()
  super_metrics <- list()
  idx_new <- 1L
  idx_aggressive <- 1L
  idx_super <- 1L

  for (kappa_target in benchmark_cfg$omega_kappa_grid) {
    kappa_cfg <- benchmark_cfg
    kappa_cfg$omega_kappa <- as.numeric(kappa_target)
    truth <- generate_benchmark_truth(benchmark_cfg$seed + 1L, kappa_cfg)
    train <- generate_benchmark_dataset(benchmark_cfg$seed + 2L, truth, benchmark_cfg$n, benchmark_cfg$p, benchmark_cfg$q)
    common_lambda_path <- build_centered_scr_lambda_path(train$Xc, train$Yc, benchmark_cfg$K, benchmark_cfg$ratio_lambda)
    centered_data_list <- build_centered_scr_data_list(train, common_lambda_path, solver_cfg)

    existing_kappa_new <- existing_new_pn[existing_new_pn$kappa_target == as.integer(kappa_target), , drop = FALSE]
    if (nrow(existing_kappa_new) != nrow(common_lambda_path)) {
      new_pn_fit <- fit_centered_scr_algorithm_path(
        train,
        new_pn_cfg,
        bench_study_cfg,
        algorithm = "pn",
        lambda_path_override = common_lambda_path
      )
      new_metrics_fallback[[idx_new]] <- collect_kappa_tol_path_metrics(
        est_path = new_pn_fit$est_path,
        data_list = centered_data_list,
        solver_generation = "new",
        algorithm = "PN",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pn_solver_tol,
        method_curve = "new_PN"
      )
      idx_new <- idx_new + 1L
    }

    existing_kappa_aggressive <- existing_aggressive_pn[existing_aggressive_pn$kappa_target == as.integer(kappa_target), , drop = FALSE]
    if (nrow(existing_kappa_aggressive) != nrow(common_lambda_path)) {
      aggressive_fit <- fit_centered_scr_algorithm_path(
        train,
        aggressive_pn_cfg,
        bench_study_cfg,
        algorithm = "pn",
        lambda_path_override = common_lambda_path
      )
      aggressive_metrics_fallback[[idx_aggressive]] <- collect_kappa_tol_path_metrics(
        est_path = aggressive_fit$est_path,
        data_list = centered_data_list,
        solver_generation = "aggressive_PN",
        algorithm = "PN",
        kappa_target = kappa_target,
        solver_tol = benchmark_cfg$pn_solver_tol,
        method_curve = aggressive_curve
      )
      idx_aggressive <- idx_aggressive + 1L
    }

    super_fit <- fit_centered_scr_algorithm_path(
      train,
      super_pn_cfg,
      bench_study_cfg,
      algorithm = "pn",
      lambda_path_override = common_lambda_path
    )
    super_metrics[[idx_super]] <- collect_kappa_tol_path_metrics(
      est_path = super_fit$est_path,
      data_list = centered_data_list,
      solver_generation = "super_aggressive_PN",
      algorithm = "PN",
      kappa_target = kappa_target,
      solver_tol = benchmark_cfg$pn_solver_tol,
      method_curve = super_curve
    )
    idx_super <- idx_super + 1L
  }

  new_metrics_df <- if (length(new_metrics_fallback) > 0) bind_rows_safe(new_metrics_fallback) else existing_new_pn
  aggressive_df <- if (length(aggressive_metrics_fallback) > 0) bind_rows_safe(aggressive_metrics_fallback) else existing_aggressive_pn
  super_df <- bind_rows_safe(super_metrics)

  metrics_df <- bind_rows_safe(list(new_metrics_df, aggressive_df, super_df))
  metrics_df <- metrics_df[order(metrics_df$kappa_target, metrics_df$solver_generation, metrics_df$path_index), , drop = FALSE]
  rownames(metrics_df) <- NULL

  combo_time <- summarize_kappa_tol_time_by_combo(metrics_df)
  overall_time <- summarize_kappa_tol_time_overall(combo_time)
  pairwise_summary <- bind_rows_safe(list(
    summarize_pn_pairwise(metrics_df, a = "new", b = "aggressive_PN"),
    summarize_pn_pairwise(metrics_df, a = "new", b = "super_aggressive_PN"),
    summarize_pn_pairwise(metrics_df, a = "aggressive_PN", b = "super_aggressive_PN")
  ))

  write.csv(metrics_df, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_metrics.csv"), row.names = FALSE)
  write.csv(combo_time, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_by_kappa.csv"), row.names = FALSE)
  write.csv(overall_time, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_overall.csv"), row.names = FALSE)
  write.csv(pairwise_summary, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_pairwise_summary.csv"), row.names = FALSE)
  write_markdown_table(combo_time, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_by_kappa.md"))
  write_markdown_table(overall_time, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_overall.md"))
  write_markdown_table(pairwise_summary, file.path(OUTPUT_DIR, "solver_pn_threeway_compare_pairwise_summary.md"))

  write_pn_threeway_metric_plot(
    metrics_df,
    y_col = "penalized_objective_profiled",
    out_file = file.path(OUTPUT_DIR, "solver_pn_threeway_compare_penalized_loss_vs_loglambda.png"),
    title_txt = "new_PN vs aggressive_PN vs super_aggressive_PN: penalized training loss",
    y_lab = "Penalized training loss",
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )
  write_pn_threeway_metric_plot(
    metrics_df,
    y_col = "elapsed_time_sec",
    out_file = file.path(OUTPUT_DIR, "solver_pn_threeway_compare_time_vs_loglambda.png"),
    title_txt = "new_PN vs aggressive_PN vs super_aggressive_PN: elapsed time",
    y_lab = "Elapsed time (sec)",
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )
  write_pn_threeway_metric_plot(
    metrics_df,
    y_col = "outer_iters",
    out_file = file.path(OUTPUT_DIR, "solver_pn_threeway_compare_outer_iters_vs_loglambda.png"),
    title_txt = "new_PN vs aggressive_PN vs super_aggressive_PN: outer iterations",
    y_lab = "Outer iterations",
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )
  write_pn_threeway_metric_plot(
    metrics_df,
    y_col = "pn_inner_admm_iters_total",
    out_file = file.path(OUTPUT_DIR, "solver_pn_threeway_compare_pn_inner_iters_vs_loglambda.png"),
    title_txt = "new_PN vs aggressive_PN vs super_aggressive_PN: PN inner ADMM iterations",
    y_lab = "PN inner ADMM iterations",
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )
  write_pn_threeway_metric_plot(
    metrics_df,
    y_col = "omega_prox_admm_iters_total",
    out_file = file.path(OUTPUT_DIR, "solver_pn_threeway_compare_omega_iters_vs_loglambda.png"),
    title_txt = "new_PN vs aggressive_PN vs super_aggressive_PN: omega-prox iterations",
    y_lab = "Omega-prox iterations",
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )
  write_pn_threeway_report(
    metrics_df = metrics_df,
    combo_df = combo_time,
    overall_df = overall_time,
    pairwise_df = pairwise_summary,
    benchmark_cfg = benchmark_cfg,
    out_file = file.path(OUTPUT_DIR, "solver_pn_threeway_compare.html"),
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )
  write_pn_threeway_report(
    metrics_df = metrics_df,
    combo_df = combo_time,
    overall_df = overall_time,
    pairwise_df = pairwise_summary,
    benchmark_cfg = benchmark_cfg,
    out_file = file.path(OUTPUT_DIR, sprintf("solver_pn_threeway_compare_%s.html", format(Sys.time(), "%B%d"))),
    aggressive_curve = aggressive_curve,
    super_curve = super_curve
  )

  cat(sprintf("\nWrote PN three-way comparison outputs in %s\n", OUTPUT_DIR))
  invisible(list(
    metrics = metrics_df,
    combo_time = combo_time,
    overall_time = overall_time,
    pairwise = pairwise_summary
  ))
}

write_conditional_kl_plot <- function(kl_summary, out_file) {
  p <- ggplot(kl_summary, aes(x = j, y = kl_mean, color = method, group = method)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.6) +
    geom_errorbar(aes(ymin = pmax(kl_mean - kl_se, 0), ymax = kl_mean + kl_se), width = 0.2, alpha = 0.75) +
    labs(
      title = "Coordinate-wise Conditional KL",
      x = "Response Coordinate (j)",
      y = "Mean KL(Q_hat || P_true)",
      color = "Method"
    ) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 9, height = 5, dpi = 300)
}

write_roc_overlay_plot <- function(roc_df, out_file, title_txt) {
  roc_df <- roc_df[is.finite(roc_df$fpr) & is.finite(roc_df$tpr), , drop = FALSE]
  if (nrow(roc_df) == 0L) {
    p <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No finite ROC points", size = 5) +
      xlim(0, 1) +
      ylim(0, 1) +
      labs(title = title_txt, x = "False Positive Rate", y = "True Positive Rate") +
      theme_minimal(base_size = 12)
    ggsave(out_file, p, width = 7, height = 6, dpi = 300)
    return(invisible(out_file))
  }
  roc_df$curve_id <- interaction(roc_df$method, roc_df$replication_id, drop = TRUE)
  tuned_df <- roc_df[roc_df$is_tuned_point == 1, , drop = FALSE]

  p <- ggplot(roc_df, aes(x = fpr, y = tpr, group = curve_id, color = method)) +
    geom_line(alpha = 0.6, linewidth = 0.7) +
    geom_point(data = tuned_df, aes(x = fpr, y = tpr, fill = method), shape = 21, color = "black", size = 2.1, stroke = 0.35) +
    labs(
      title = title_txt,
      x = "False Positive Rate",
      y = "True Positive Rate",
      color = "Method",
      fill = "Method"
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_minimal(base_size = 12)

  ggsave(out_file, p, width = 7, height = 6, dpi = 300)
  invisible(out_file)
}

run_main_sparse_study <- function(study_cfg, solver_cfg, mrce_fun) {
  best_rows_all <- vector("list", study_cfg$R_main)
  kl_rows_all <- vector("list", study_cfg$R_main)

  for (r in seq_len(study_cfg$R_main)) {
    cat(sprintf("\n[Main] replication %d / %d\n", r, study_cfg$R_main))
    flush.console()
    rep_out <- run_single_main_replication(r, study_cfg, solver_cfg, mrce_fun)
    best_rows_all[[r]] <- rep_out$best_rows
    kl_rows_all[[r]] <- rep_out$kl_rows

    if (study_cfg$checkpoint_every > 0L && (r %% study_cfg$checkpoint_every == 0L || r == study_cfg$R_main)) {
      checkpoint_best <- bind_rows_safe(best_rows_all[seq_len(r)])
      checkpoint_kl <- bind_rows_safe(kl_rows_all[seq_len(r)])
      write.csv(checkpoint_best, file.path(OUTPUT_DIR, "best_tuned_metrics_by_replication_checkpoint.csv"), row.names = FALSE)
      write.csv(checkpoint_kl, file.path(OUTPUT_DIR, "conditional_kl_by_replication_and_j_checkpoint.csv"), row.names = FALSE)
    }
  }

  best_df <- bind_rows_safe(best_rows_all)
  kl_rep_df <- bind_rows_safe(kl_rows_all)

  write.csv(best_df, file.path(OUTPUT_DIR, "best_tuned_metrics_by_replication.csv"), row.names = FALSE)
  write.csv(kl_rep_df, file.path(OUTPUT_DIR, "conditional_kl_by_replication_and_j.csv"), row.names = FALSE)

  test_mse_summary <- do.call(rbind, lapply(split(best_df$mse_test_cond, best_df$method), function(x) {
    data.frame(mean = safe_mean(x), se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  }))
  test_mse_summary$method <- rownames(test_mse_summary)
  rownames(test_mse_summary) <- NULL
  test_mse_summary <- test_mse_summary[, c("method", "mean", "se", "R")]
  write.csv(test_mse_summary, file.path(OUTPUT_DIR, "test_mse_summary.csv"), row.names = FALSE)

  gamma_ratio_summary <- do.call(rbind, lapply(split(best_df$gamma_nonzero_ratio, best_df$method), function(x) {
    data.frame(mean = safe_mean(x), se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  }))
  gamma_ratio_summary$method <- rownames(gamma_ratio_summary)
  rownames(gamma_ratio_summary) <- NULL
  gamma_ratio_summary$metric <- "gamma_nonzero_ratio"

  omega_ratio_summary <- do.call(rbind, lapply(split(best_df$omega_nonzero_ratio, best_df$method), function(x) {
    data.frame(mean = safe_mean(x), se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  }))
  omega_ratio_summary$method <- rownames(omega_ratio_summary)
  rownames(omega_ratio_summary) <- NULL
  omega_ratio_summary$metric <- "omega_nonzero_ratio"

  nonzero_ratio_summary <- rbind(gamma_ratio_summary, omega_ratio_summary)
  nonzero_ratio_summary <- nonzero_ratio_summary[, c("metric", "method", "mean", "se", "R")]
  write.csv(nonzero_ratio_summary, file.path(OUTPUT_DIR, "nonzero_ratio_summary.csv"), row.names = FALSE)

  kl_split <- split(kl_rep_df, list(kl_rep_df$method, kl_rep_df$j), drop = TRUE)
  kl_summary_rows <- lapply(kl_split, function(df) {
    data.frame(
      method = df$method[1],
      j = df$j[1],
      kl_mean = safe_mean(df$kl_mean_over_test_rows),
      kl_se = safe_se(df$kl_mean_over_test_rows),
      R = sum(is.finite(df$kl_mean_over_test_rows)),
      stringsAsFactors = FALSE
    )
  })
  kl_summary <- bind_rows_safe(kl_summary_rows)
  kl_summary <- kl_summary[order(kl_summary$method, kl_summary$j), , drop = FALSE]
  write.csv(kl_summary, file.path(OUTPUT_DIR, "conditional_kl_by_j.csv"), row.names = FALSE)
  write_conditional_kl_plot(kl_summary, file.path(OUTPUT_DIR, "conditional_kl_by_j.png"))

  roc_gamma_all <- vector("list", study_cfg$R_roc)
  roc_omega_all <- vector("list", study_cfg$R_roc)
  for (r in seq_len(study_cfg$R_roc)) {
    cat(sprintf("\n[ROC] replication %d / %d\n", r, study_cfg$R_roc))
    flush.console()
    roc_out <- run_single_roc_replication(r, study_cfg, solver_cfg, mrce_fun)
    roc_gamma_all[[r]] <- roc_out$roc_gamma
    roc_omega_all[[r]] <- roc_out$roc_omega
  }

  roc_gamma_df <- bind_rows_safe(roc_gamma_all)
  roc_omega_df <- bind_rows_safe(roc_omega_all)

  write.csv(roc_gamma_df, file.path(OUTPUT_DIR, "roc_path_points_gamma.csv"), row.names = FALSE)
  write.csv(roc_omega_df, file.path(OUTPUT_DIR, "roc_path_points_omega.csv"), row.names = FALSE)

  write_roc_overlay_plot(roc_gamma_df, file.path(OUTPUT_DIR, "roc_gamma_overlay_10reps.png"), "Gamma Support ROC Overlay (MRCE vs SCR-PG)")
  write_roc_overlay_plot(roc_omega_df, file.path(OUTPUT_DIR, "roc_omega_overlay_10reps.png"), "Omega Support ROC Overlay (MRCE vs SCR-PG)")

  invisible(list(
    best = best_df,
    kl_rep = kl_rep_df,
    kl_summary = kl_summary,
    roc_gamma = roc_gamma_df,
    roc_omega = roc_omega_df
  ))
}

run_sparse_study <- function() {
  study_cfg <- build_sparse_study_config()
  solver_cfg <- build_solver_config(study_cfg)
  legacy_solver_cfg <- build_legacy_solver_config(study_cfg)
  benchmark_cfg <- build_solver_benchmark_config()
  pg_target_diag_cfg <- build_pg_target_diagnostic_config()
  skip_main <- as.logical(get_env_numeric("SPARSE_SKIP_MAIN_STUDY", 0L, integer = TRUE) > 0)

  cat("=== Sparse Study Configuration ===\n")
  print(study_cfg)
  cat("=== Solver Configuration (new SCR) ===\n")
  print(list(
    tol = solver_cfg$outer_pn$tol_PN_sub,
    max_iter = solver_cfg$outer_pn$max_iter,
    pg_min_iter = solver_cfg$outer_pg$min_iter,
    pn_sub_maxit = solver_cfg$pn_subproblem_admm$max_iter,
    omega_pg_maxit = solver_cfg$omega_prox_admm_pg$max_iter,
    omega_pn_maxit = solver_cfg$omega_prox_admm_pn$max_iter,
    pn_sub_stop_mode = solver_cfg$pn_subproblem_admm$stop_mode,
    pg_omega_stop_mode = solver_cfg$omega_prox_admm_pg$stop_mode,
    pn_omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  ))

  out <- list()
  if (!skip_main) {
    mrce_fun <- load_mrce_fun()
    out$main <- run_main_sparse_study(study_cfg, solver_cfg, mrce_fun)
  }

  out$benchmark <- run_solver_benchmark(benchmark_cfg, solver_cfg, legacy_solver_cfg)
  out$kappa_tol_benchmark <- run_kappa_tol_benchmark(benchmark_cfg, solver_cfg, legacy_solver_cfg)
  out$pg_target_diagnostic <- run_pg_target_diagnostic_benchmark(pg_target_diag_cfg, benchmark_cfg, solver_cfg, legacy_solver_cfg)

  cat("\nOutputs written to:\n")
  cat(sprintf("  %s\n", OUTPUT_DIR))
  flush.console()
  invisible(out)
}

MERLIN_METHOD_LABEL_MRCE <- "MRCE"
MERLIN_METHOD_LABEL_PG_AGGR <- "SCR-MRCE (aggressive PG)"
MERLIN_METHOD_LABEL_PG_NEW <- "SCR-MRCE (new PG)"
MERLIN_METHOD_LABEL_PN_AGGR <- "SCR-MRCE (aggressive PN)"

MERLIN_METHOD_LEVELS <- c(
  MERLIN_METHOD_LABEL_MRCE,
  MERLIN_METHOD_LABEL_PN_AGGR
)

merlin_method_slug <- function(method_label) {
  out <- tolower(gsub("[^a-zA-Z0-9]+", "_", method_label))
  out <- gsub("^_+|_+$", "", out)
  out <- gsub("_+", "_", out)
  out
}

merlin_method_levels <- function() {
  MERLIN_METHOD_LEVELS
}

merlin_scr_method_levels <- function() {
  setdiff(merlin_method_levels(), MERLIN_METHOD_LABEL_MRCE)
}

safe_detect_cores <- function() {
  n <- suppressWarnings(parallel::detectCores(logical = TRUE))
  if (!is.finite(n) || is.na(n) || n < 1L) 1L else as.integer(n)
}

build_merlin_config <- function() {
  list(
    seed = get_env_numeric("MERLIN_SEED", 20260324L, integer = TRUE),
    n_train = get_env_numeric("MERLIN_N_TRAIN", 1000L, integer = TRUE),
    n_tune = get_env_numeric("MERLIN_N_TUNE", 1000L, integer = TRUE),
    n_test = get_env_numeric("MERLIN_N_TEST", 1000L, integer = TRUE),
    p = get_env_numeric("MERLIN_P", 50L, integer = TRUE),
    q = get_env_numeric("MERLIN_Q", 50L, integer = TRUE),
    K = get_env_numeric("MERLIN_PATH_LEN", 60L, integer = TRUE),
    ratio_lambda = get_env_numeric("MERLIN_RATIO_LAMBDA", 1e-4),
    R_main = get_env_numeric("MERLIN_R_MAIN", 100L, integer = TRUE),
    R_roc = get_env_numeric("MERLIN_R_ROC", 10L, integer = TRUE),
    support_thresh = get_env_numeric("MERLIN_SUPPORT_THRESH", 1e-8),
    center_X = TRUE,
    gamma_sparsity = get_env_numeric("MERLIN_GAMMA_SPARSITY", 0.05),
    gamma_mag = c(1, 2),
    gamma_signed = TRUE,
    intercept_mode = "all_nonzero",
    intercept_mag = c(1, 2),
    intercept_signed = TRUE,
    omega_kappa = get_env_numeric("MERLIN_OMEGA_KAPPA", 60),
    omega_sparsity = get_env_numeric("MERLIN_OMEGA_SPARSITY", 0.05),
    omega_base_val = get_env_numeric("MERLIN_OMEGA_BASE", 0.5),
    scr_pg_solver_tol = get_env_numeric("MERLIN_SCR_PG_SOLVER_TOL", 1e-8),
    scr_pg_min_iter = get_env_numeric("MERLIN_SCR_PG_MIN_ITER", 3000L, integer = TRUE),
    scr_pg_outer_maxit = get_env_numeric("MERLIN_SCR_PG_OUTER_MAXIT", 10000L, integer = TRUE),
    scr_pg_omega_maxit = get_env_numeric("MERLIN_SCR_PG_OMEGA_MAXIT", 1L, integer = TRUE),
    scr_pg_omega_tol = get_env_numeric("MERLIN_SCR_PG_OMEGA_TOL", 1e-4),
    scr_pg_new_solver_tol = get_env_numeric("MERLIN_SCR_PG_NEW_SOLVER_TOL", 1e-8),
    scr_pg_new_min_iter = get_env_numeric("MERLIN_SCR_PG_NEW_MIN_ITER", 10L, integer = TRUE),
    scr_pg_new_outer_maxit = get_env_numeric("MERLIN_SCR_PG_NEW_OUTER_MAXIT", 1000L, integer = TRUE),
    scr_pg_new_omega_maxit = get_env_numeric("MERLIN_SCR_PG_NEW_OMEGA_MAXIT", 200L, integer = TRUE),
    scr_pg_new_omega_tol = get_env_numeric("MERLIN_SCR_PG_NEW_OMEGA_TOL", 1e-4),
    scr_pn_solver_tol = get_env_numeric("MERLIN_SCR_PN_SOLVER_TOL", 1e-8),
    scr_pn_min_iter = get_env_numeric("MERLIN_SCR_PN_MIN_ITER", 0L, integer = TRUE),
    scr_pn_outer_maxit = get_env_numeric("MERLIN_SCR_PN_OUTER_MAXIT", 50L, integer = TRUE),
    scr_pn_sub_maxit = get_env_numeric("MERLIN_SCR_PN_SUB_MAXIT", 100L, integer = TRUE),
    scr_pn_omega_maxit = get_env_numeric("MERLIN_SCR_PN_OMEGA_MAXIT", 1L, integer = TRUE),
    scr_pn_omega_tol = get_env_numeric("MERLIN_SCR_PN_OMEGA_TOL", 1e-4),
    scr_pn_final_full_enabled = as.logical(get_env_numeric("MERLIN_SCR_PN_FINAL_FULL_ENABLED", 1L, integer = TRUE) > 0),
    final_omega_refine_enabled = as.logical(get_env_numeric("MERLIN_FINAL_OMEGA_REFINE_ENABLED", 1L, integer = TRUE) > 0),
    final_omega_refine_mode = Sys.getenv("MERLIN_FINAL_OMEGA_REFINE_MODE", unset = "pg_stop"),
    final_omega_refine_maxit = get_env_numeric("MERLIN_FINAL_OMEGA_REFINE_MAXIT", 2000L, integer = TRUE),
    final_omega_refine_tol = get_env_numeric("MERLIN_FINAL_OMEGA_REFINE_TOL", 1e-8),
    grid_size = get_env_numeric("MERLIN_2D_GRID_SIZE", 7L, integer = TRUE),
    n_cores = get_env_numeric("MERLIN_N_CORES", safe_detect_cores(), integer = TRUE)
  )
}

build_merlin_study_shim <- function(cfg) {
  list(
    K = cfg$K,
    ratio_lambda = cfg$ratio_lambda,
    support_thresh = cfg$support_thresh
  )
}

combine_merlin_datasets <- function(...) {
  parts <- list(...)
  X_raw <- do.call(rbind, lapply(parts, function(x) x$X_raw))
  Y_raw <- do.call(rbind, lapply(parts, function(x) x$Y_raw))
  x_bar <- matrix(colMeans(X_raw), nrow = 1L)
  y_bar <- matrix(colMeans(Y_raw), nrow = 1L)
  Xc <- scale(X_raw, center = TRUE, scale = FALSE)
  Yc <- scale(Y_raw, center = TRUE, scale = FALSE)
  list(
    X_raw = X_raw,
    Y_raw = Y_raw,
    Xc = Xc,
    Yc = Yc,
    x_bar = x_bar,
    y_bar = y_bar,
    X_aug = cbind(1, Xc),
    Y = Y_raw
  )
}

relabel_estimator_path <- function(est_path, label) {
  lapply(est_path, function(est) {
    est$method <- label
    est
  })
}

build_merlin_pg_solver_config <- function(cfg) {
  solver_cfg <- build_solver_config(list(
    n_train = cfg$n_train,
    p = cfg$p,
    q = cfg$q,
    K = cfg$K,
    ratio_lambda = cfg$ratio_lambda
  ))
  solver_cfg <- override_pg_benchmark_settings(
    solver_cfg,
    outer_maxit = cfg$scr_pg_outer_maxit,
    min_iter = cfg$scr_pg_min_iter,
    omega_maxit = cfg$scr_pg_omega_maxit,
    omega_tol = cfg$scr_pg_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pg$stop_mode,
    solver_tol = cfg$scr_pg_solver_tol
  )
  solver_cfg$final_omega_refine <- list(
    enabled = isTRUE(cfg$final_omega_refine_enabled),
    mode = if (cfg$final_omega_refine_mode %in% c("pg_stop", "pn_stop")) cfg$final_omega_refine_mode else "pg_stop",
    max_iter = as.integer(max(1L, cfg$final_omega_refine_maxit)),
    tol_Omega_ADMM = cfg$final_omega_refine_tol,
    stop_mode = "duality_gap",
    skip_fastpath_certificate = TRUE
  )
  solver_cfg
}

build_merlin_pg_new_solver_config <- function(cfg) {
  solver_cfg <- build_solver_config(list(
    n_train = cfg$n_train,
    p = cfg$p,
    q = cfg$q,
    K = cfg$K,
    ratio_lambda = cfg$ratio_lambda
  ))
  solver_cfg <- override_pg_benchmark_settings(
    solver_cfg,
    outer_maxit = cfg$scr_pg_new_outer_maxit,
    min_iter = cfg$scr_pg_new_min_iter,
    omega_maxit = cfg$scr_pg_new_omega_maxit,
    omega_tol = cfg$scr_pg_new_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pg$stop_mode,
    solver_tol = cfg$scr_pg_new_solver_tol
  )
  solver_cfg$final_omega_refine <- list(
    enabled = isTRUE(cfg$final_omega_refine_enabled),
    mode = "pg_stop",
    max_iter = as.integer(max(1L, cfg$final_omega_refine_maxit)),
    tol_Omega_ADMM = cfg$final_omega_refine_tol,
    stop_mode = "duality_gap",
    skip_fastpath_certificate = TRUE
  )
  solver_cfg
}

build_merlin_pn_aggressive_solver_config <- function(cfg) {
  solver_cfg <- build_solver_config(list(
    n_train = cfg$n_train,
    p = cfg$p,
    q = cfg$q,
    K = cfg$K,
    ratio_lambda = cfg$ratio_lambda
  ))
  solver_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    outer_maxit = cfg$scr_pn_outer_maxit,
    min_iter = cfg$scr_pn_min_iter,
    solver_tol = cfg$scr_pn_solver_tol,
    pn_sub_maxit = cfg$scr_pn_sub_maxit,
    omega_maxit = cfg$scr_pn_omega_maxit,
    omega_tol = cfg$scr_pn_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  )
  solver_cfg$final_pn_cleanup <- list(
    enabled = isTRUE(cfg$scr_pn_final_full_enabled)
  )
  solver_cfg
}

build_merlin_pn_full_cleanup_config <- function(cfg) {
  solver_cfg <- build_solver_config(list(
    n_train = cfg$n_train,
    p = cfg$p,
    q = cfg$q,
    K = cfg$K,
    ratio_lambda = cfg$ratio_lambda
  ))
  solver_cfg <- override_pn_benchmark_settings(
    solver_cfg,
    pn_sub_maxit = cfg$scr_pn_sub_maxit,
    omega_maxit = 1000L,
    omega_tol = cfg$scr_pn_omega_tol,
    omega_stop_mode = solver_cfg$omega_prox_admm_pn$stop_mode
  )
  solver_cfg$final_omega_refine <- list(
    enabled = TRUE,
    mode = "pn_stop",
    max_iter = as.integer(max(1L, cfg$final_omega_refine_maxit)),
    tol_Omega_ADMM = cfg$final_omega_refine_tol,
    stop_mode = "duality_gap",
    skip_fastpath_certificate = TRUE
  )
  solver_cfg
}

build_merlin_method_specs <- function(cfg) {
  mrce_solver_cfg <- build_solver_config(list(
    n_train = cfg$n_train,
    p = cfg$p,
    q = cfg$q,
    K = cfg$K,
    ratio_lambda = cfg$ratio_lambda
  ))
  pn_aggr_cfg <- build_merlin_pn_aggressive_solver_config(cfg)
  pn_full_cfg <- build_merlin_pn_full_cleanup_config(cfg)
  list(
    list(
      label = MERLIN_METHOD_LABEL_MRCE,
      family = "mrce",
      solver_cfg = mrce_solver_cfg
    ),
    list(
      label = MERLIN_METHOD_LABEL_PN_AGGR,
      family = "scr",
      algorithm = "pn",
      solver_cfg = pn_aggr_cfg,
      final_cleanup_cfg = pn_full_cfg
    )
  )
}

compute_centered_scr_lambda_max <- function(Xc, Yc) {
  n <- nrow(Xc)
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n
  tmp_off <- Syy - diag(diag(Syy))
  lambda_gamma_0 <- 2 * max(abs(Sxy))
  lambda_Omega_0 <- max(abs(tmp_off))
  list(
    lambda_primary_0 = ifelse(is.finite(lambda_gamma_0) && lambda_gamma_0 > 0, lambda_gamma_0, 1),
    lambda_omega_0 = ifelse(is.finite(lambda_Omega_0) && lambda_Omega_0 > 0, lambda_Omega_0, 1)
  )
}

compute_mrce_lambda_max <- function(X_raw, Y_raw) {
  n <- nrow(X_raw)
  Xc <- scale(X_raw, center = TRUE, scale = FALSE)
  Yc <- scale(Y_raw, center = TRUE, scale = FALSE)
  Sxy <- crossprod(Xc, Yc) / n
  Syy <- crossprod(Yc) / n
  tmp_off <- Syy - diag(diag(Syy))
  lambda_beta_0 <- 2 * max(abs(Sxy))
  lambda_Omega_0 <- 2 * max(abs(tmp_off))
  list(
    lambda_primary_0 = ifelse(is.finite(lambda_beta_0) && lambda_beta_0 > 0, lambda_beta_0, 1),
    lambda_omega_0 = ifelse(is.finite(lambda_Omega_0) && lambda_Omega_0 > 0, lambda_Omega_0, 1)
  )
}

build_relative_ratio_seq <- function(grid_size, ratio_lambda) {
  grid_size <- as.integer(max(1L, grid_size))
  ratio_floor <- max(min(ratio_lambda, 1), 1e-8)
  exp(seq(log(1), log(ratio_floor), length.out = grid_size))
}

normalize_1d_path_for_scores <- function(lambda_primary, lambda_omega) {
  data.frame(
    step = seq_along(lambda_primary),
    primary_index = seq_along(lambda_primary),
    omega_index = NA_integer_,
    lambda_primary = lambda_primary,
    lambda_omega = lambda_omega,
    stringsAsFactors = FALSE
  )
}

build_mrce_lambda_path_generic <- function(X_raw, Y_raw, K, ratio_lambda) {
  path <- build_mrce_lambda_path(X_raw, Y_raw, K, ratio_lambda)
  normalize_1d_path_for_scores(path$lambda_beta, path$lambda_Omega)
}

build_scr_pg_lambda_path_generic <- function(Xc, Yc, K, ratio_lambda) {
  path <- build_centered_scr_lambda_path(Xc, Yc, K, ratio_lambda)
  normalize_1d_path_for_scores(path$lambda_gamma, path$lambda_Omega)
}

build_2d_lambda_grid_generic <- function(lambda_primary_0, lambda_omega_0, grid_size, ratio_lambda) {
  ratios <- build_relative_ratio_seq(grid_size, ratio_lambda)
  grid <- expand.grid(
    primary_index = seq_len(grid_size),
    omega_index = seq_len(grid_size),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$primary_ratio <- ratios[grid$primary_index]
  grid$omega_ratio <- ratios[grid$omega_index]
  grid$lambda_primary <- lambda_primary_0 * grid$primary_ratio
  grid$lambda_omega <- lambda_omega_0 * grid$omega_ratio
  grid$step <- seq_len(nrow(grid))
  grid[, c("step", "primary_index", "omega_index", "lambda_primary", "lambda_omega")]
}

build_mrce_lambda_grid_2d <- function(X_raw, Y_raw, grid_size, ratio_lambda) {
  maxima <- compute_mrce_lambda_max(X_raw, Y_raw)
  build_2d_lambda_grid_generic(maxima$lambda_primary_0, maxima$lambda_omega_0, grid_size, ratio_lambda)
}

build_scr_pg_lambda_grid_2d <- function(Xc, Yc, grid_size, ratio_lambda) {
  maxima <- compute_centered_scr_lambda_max(Xc, Yc)
  build_2d_lambda_grid_generic(maxima$lambda_primary_0, maxima$lambda_omega_0, grid_size, ratio_lambda)
}

fit_merlin_mrce_path <- function(train, lambda_grid, mrce_fun, solver_cfg, method_label = MERLIN_METHOD_LABEL_MRCE) {
  lambda_df <- data.frame(
    step = lambda_grid$step,
    lambda_beta = lambda_grid$lambda_primary,
    lambda_Omega = lambda_grid$lambda_omega,
    stringsAsFactors = FALSE
  )
  relabel_estimator_path(fit_mrce_path_1d(train, lambda_df, mrce_fun, solver_cfg), method_label)
}

fit_merlin_mrce_single <- function(train, solver_cfg, mrce_fun, lambda_primary, lambda_omega) {
  fit_merlin_mrce_path(
    train = train,
    lambda_grid = data.frame(step = 1L, lambda_primary = lambda_primary, lambda_omega = lambda_omega),
    mrce_fun = mrce_fun,
    solver_cfg = solver_cfg,
    method_label = MERLIN_METHOD_LABEL_MRCE
  )[[1]]
}

fit_merlin_scr_pg_path <- function(train, merlin_cfg, solver_cfg, lambda_grid,
                                   method_label = MERLIN_METHOD_LABEL_PG_AGGR,
                                   sparse_omega_retry_cfg = NULL,
                                   support_thresh = 1e-8,
                                   omega_output_mode = c("psd", "sparse")) {
  omega_output_mode <- match.arg(omega_output_mode)
  lambda_df <- data.frame(
    step = lambda_grid$step,
    lambda_gamma = lambda_grid$lambda_primary,
    lambda_Omega = lambda_grid$lambda_omega,
    stringsAsFactors = FALSE
  )
  fit <- fit_centered_scr_algorithm_path(
    train = train,
    solver_cfg = solver_cfg,
    study_cfg = build_merlin_study_shim(merlin_cfg),
    algorithm = "pg",
    lambda_path_override = lambda_df
  )
  raw_path <- fit$raw_path
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pg$eig_floor)) solver_cfg$omega_prox_admm_pg$eig_floor else 0
  for (k in seq_along(raw_path)) {
    if (identical(omega_output_mode, "sparse")) {
      raw_path[[k]] <- apply_centered_sparse_mode_omega_update(
        fit = raw_path[[k]],
        lambda_Omega = lambda_grid$lambda_omega[k],
        solver_cfg = solver_cfg,
        sparse_mode_max_iter = 1000L,
        precise_label = "sparse_mode_pg_path"
      )
    } else {
      raw_path[[k]] <- mark_centered_psd_mode_output(raw_path[[k]], delta = delta)
    }
  }
  fit$raw_path <- raw_path
  fit$est_path <- lapply(
    raw_path,
    convert_centered_fit_to_estimator,
    x_bar = train$x_bar,
    y_bar = train$y_bar,
    D_x = if (!is.null(train$D_x)) train$D_x else NULL,
    predictor_preprocess_mode = if (!is.null(train$predictor_preprocess_mode)) train$predictor_preprocess_mode else "center_only"
  )
  fit$est_path <- relabel_estimator_path(fit$est_path, method_label)
  fit
}

build_precise_final_omega_cfg <- function(solver_cfg) {
  refine_cfg <- solver_cfg$final_omega_refine
  if (is.null(refine_cfg) || !isTRUE(refine_cfg$enabled)) {
    return(NULL)
  }
  out <- solver_cfg$omega_prox_admm_pg
  out$max_iter <- as.integer(max(1L, refine_cfg$max_iter))
  out$tol_Omega_ADMM <- refine_cfg$tol_Omega_ADMM
  out$stop_mode <- refine_cfg$stop_mode
  out$skip_fastpath_certificate <- isTRUE(refine_cfg$skip_fastpath_certificate)
  out
}

apply_centered_pn_final_full_iteration <- function(fit, lambda_gamma, lambda_Omega, cfg_full) {
  if (is.null(cfg_full)) {
    return(fit)
  }
  gamma <- fit$gamma
  Omega <- symmetrize(fit$Omega)
  Oinv <- safe_inv_psd(Omega)
  Sxx <- fit$Sxx
  Sxy <- fit$Sxy
  Syy <- fit$Syy
  n <- fit$n
  pn_cfg <- cfg_full$outer_pn
  pn_sub_cfg <- cfg_full$pn_subproblem_admm
  line_search_cfg <- pn_cfg$line_search
  loss_prev <- profiled_loss_fn(gamma, Omega, Sxx, Sxy, Syy, n, lambda_gamma, lambda_Omega, Oinv = Oinv)

  admm_tol_curr <- pn_sub_cfg$tol_PN_ADMM_base
  refinement_rounds <- 0L
  total_pn_inner <- 0L
  total_omega_inner <- 0L
  total_ls_halvings <- NA_integer_
  subproblem_attempts <- 0L
  pn_psd_state <- fit$psd_state
  success <- FALSE
  alpha <- 0
  gamma_new <- gamma
  Omega_new <- Omega
  Oinv_new <- Oinv
  loss_new <- loss_prev

  max_attempts <- pn_sub_cfg$max_refinement_rounds + 1L
  for (attempt in seq_len(max_attempts)) {
    subproblem_attempts <- attempt
    sub <- centered_pn_subproblem_admm(
      gamma, Omega, Sxx, Sxy, Syy,
      lambda_gamma, lambda_Omega,
      Oinv = Oinv,
      beta = gamma %*% Oinv,
      admm_tol = admm_tol_curr,
      state = pn_psd_state,
      n = n,
      track_trace = FALSE,
      cfg = cfg_full
    )
    pn_psd_state <- attr(sub$Omega, "state")
    if (!is.null(sub$inner_iters) && is.finite(sub$inner_iters)) {
      total_pn_inner <- total_pn_inner + sub$inner_iters
    }
    if (!is.null(sub$omega_prox_iters_total) && is.finite(sub$omega_prox_iters_total)) {
      total_omega_inner <- total_omega_inner + sub$omega_prox_iters_total
    }

    d_gamma <- sub$gamma - gamma
    d_Omega <- sub$Omega - Omega
    lam <- local_norm(d_gamma, d_Omega, gamma, Omega, Sxx, Oinv = Oinv)
    alpha_try <- (1 + lam)^(-1)
    ls_halvings <- 0L

    for (ls_try in 0:line_search_cfg$max_halving) {
      if (alpha_try < line_search_cfg$min_alpha) break
      gamma_try <- gamma + alpha_try * d_gamma
      Omega_try <- symmetrize(Omega + alpha_try * d_Omega)
      Oinv_try <- tryCatch(safe_inv_psd(Omega_try), error = function(e) NULL)
      if (is.null(Oinv_try)) {
        alpha_try <- alpha_try * 0.5
        ls_halvings <- ls_halvings + 1L
        next
      }
      loss_try <- profiled_loss_fn(gamma_try, Omega_try, Sxx, Sxy, Syy, n,
                                   lambda_gamma, lambda_Omega, Oinv = Oinv_try)
      if (is.finite(loss_try) && (loss_try <= loss_prev + line_search_cfg$descent_eps)) {
        alpha <- alpha_try
        gamma_new <- gamma_try
        Omega_new <- Omega_try
        Oinv_new <- Oinv_try
        loss_new <- loss_try
        success <- TRUE
        break
      }
      alpha_try <- alpha_try * 0.5
      ls_halvings <- ls_halvings + 1L
    }
    total_ls_halvings <- as.integer(ls_halvings)
    if (success) break

    next_tol <- max(admm_tol_curr / pn_sub_cfg$refine_factor, pn_sub_cfg$tol_PN_ADMM_floor)
    can_refine <- (ls_halvings >= pn_sub_cfg$refine_trigger_halvings) &&
      (attempt <= pn_sub_cfg$max_refinement_rounds) &&
      (next_tol < admm_tol_curr - .Machine$double.eps)
    if (can_refine) {
      refinement_rounds <- refinement_rounds + 1L
      admm_tol_curr <- next_tol
      next
    }
    break
  }

  if (isTRUE(success)) {
    fit$gamma <- gamma_new
    fit$Omega <- Omega_new
    fit$condition_stats <- matrix_condition_stats(Omega_new)
    fit$Omega_support <- Omega_new
  }
  fit$psd_state <- pn_psd_state
  fit$pn_inner_admm_iters_total <- (if (is.finite(fit$pn_inner_admm_iters_total)) fit$pn_inner_admm_iters_total else 0) + total_pn_inner
  fit$omega_prox_admm_iters_total <- (if (is.finite(fit$omega_prox_admm_iters_total)) fit$omega_prox_admm_iters_total else 0) + total_omega_inner
  fit$pn_full_cleanup_applied <- TRUE
  fit$pn_full_cleanup_accepted <- isTRUE(success)
  fit$pn_full_cleanup_alpha <- alpha
  fit$pn_full_cleanup_refinement_rounds <- refinement_rounds
  fit$pn_full_cleanup_subproblem_attempts <- subproblem_attempts
  fit$pn_full_cleanup_ls_halvings <- total_ls_halvings
  fit$pn_full_cleanup_inner_iters <- total_pn_inner
  fit$pn_full_cleanup_omega_iters <- total_omega_inner
  fit$pn_full_cleanup_loss_before <- loss_prev
  fit$pn_full_cleanup_loss_after <- loss_new
  fit$pn_full_cleanup_loss_delta <- loss_new - loss_prev
  fit <- apply_centered_post_stop_omega_update(
    fit = fit,
    lambda_Omega = lambda_Omega,
    mode = "pn_stop",
    cfg_omega_admm = cfg_full$omega_prox_admm_pn,
    precise_label = "pn_full_cleanup"
  )
  fit
}

fit_merlin_scr_pg_single <- function(train, merlin_cfg, solver_cfg, lambda_primary, lambda_omega,
                                     method_label = MERLIN_METHOD_LABEL_PG_AGGR,
                                     sparse_omega_retry_cfg = NULL,
                                     support_thresh = 1e-8,
                                     omega_output_mode = c("psd", "sparse")) {
  omega_output_mode <- match.arg(omega_output_mode)
  lambda_df <- data.frame(step = 1L, lambda_primary = lambda_primary, lambda_omega = lambda_omega)
  fit <- fit_centered_scr_algorithm_path(
    train = train,
    solver_cfg = solver_cfg,
    study_cfg = build_merlin_study_shim(merlin_cfg),
    algorithm = "pg",
    lambda_path_override = data.frame(
      step = lambda_df$step,
      lambda_gamma = lambda_df$lambda_primary,
      lambda_Omega = lambda_df$lambda_omega,
      stringsAsFactors = FALSE
    )
  )
  raw_fit <- fit$raw_path[[1]]
  precise_cfg <- build_precise_final_omega_cfg(solver_cfg)
  if (!is.null(precise_cfg)) {
    refine_mode <- if (!is.null(solver_cfg$final_omega_refine$mode)) solver_cfg$final_omega_refine$mode else "pg_stop"
    raw_fit <- apply_centered_post_stop_omega_update(
      fit = raw_fit,
      lambda_Omega = lambda_omega,
      mode = refine_mode,
      cfg_omega_admm = precise_cfg,
      precise_label = "selected_precise"
    )
  }
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pg$eig_floor)) solver_cfg$omega_prox_admm_pg$eig_floor else 0
  if (identical(omega_output_mode, "sparse")) {
    raw_fit <- apply_centered_sparse_mode_omega_update(
      fit = raw_fit,
      lambda_Omega = lambda_omega,
      solver_cfg = solver_cfg,
      sparse_mode_max_iter = 1000L,
      precise_label = "sparse_mode_pg_selected"
    )
  } else {
    raw_fit <- mark_centered_psd_mode_output(raw_fit, delta = delta)
  }
  est <- convert_centered_fit_to_estimator(
    raw_fit,
    x_bar = train$x_bar,
    y_bar = train$y_bar,
    D_x = if (!is.null(train$D_x)) train$D_x else NULL,
    predictor_preprocess_mode = if (!is.null(train$predictor_preprocess_mode)) train$predictor_preprocess_mode else "center_only"
  )
  est$method <- method_label
  est
}

fit_merlin_scr_pn_path <- function(train, merlin_cfg, solver_cfg, lambda_grid,
                                   method_label = MERLIN_METHOD_LABEL_PN_AGGR,
                                   cleanup_cfg = NULL,
                                   sparse_omega_retry_cfg = NULL,
                                   support_thresh = 1e-8,
                                   omega_output_mode = c("psd", "sparse")) {
  omega_output_mode <- match.arg(omega_output_mode)
  lambda_df <- data.frame(
    step = lambda_grid$step,
    lambda_gamma = lambda_grid$lambda_primary,
    lambda_Omega = lambda_grid$lambda_omega,
    stringsAsFactors = FALSE
  )
  fit <- fit_centered_scr_algorithm_path(
    train = train,
    solver_cfg = solver_cfg,
    study_cfg = build_merlin_study_shim(merlin_cfg),
    algorithm = "pn",
    lambda_path_override = lambda_df
  )
  raw_path <- fit$raw_path
  if (!is.null(cleanup_cfg) && isTRUE(solver_cfg$final_pn_cleanup$enabled)) {
    for (k in seq_along(raw_path)) {
      raw_path[[k]] <- apply_centered_pn_final_full_iteration(
        fit = raw_path[[k]],
        lambda_gamma = lambda_grid$lambda_primary[k],
        lambda_Omega = lambda_grid$lambda_omega[k],
        cfg_full = cleanup_cfg
      )
    }
  }
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pn$eig_floor)) solver_cfg$omega_prox_admm_pn$eig_floor else 0
  for (k in seq_along(raw_path)) {
    if (identical(omega_output_mode, "sparse")) {
      raw_path[[k]] <- apply_centered_sparse_mode_omega_update(
        fit = raw_path[[k]],
        lambda_Omega = lambda_grid$lambda_omega[k],
        solver_cfg = solver_cfg,
        sparse_mode_max_iter = 1000L,
        precise_label = "sparse_mode_pn_path"
      )
    } else {
      raw_path[[k]] <- mark_centered_psd_mode_output(raw_path[[k]], delta = delta)
    }
  }
  fit$raw_path <- raw_path
  fit$est_path <- relabel_estimator_path(
    lapply(
      raw_path,
      convert_centered_fit_to_estimator,
      x_bar = train$x_bar,
      y_bar = train$y_bar,
      D_x = if (!is.null(train$D_x)) train$D_x else NULL,
      predictor_preprocess_mode = if (!is.null(train$predictor_preprocess_mode)) train$predictor_preprocess_mode else "center_only"
    ),
    method_label
  )
  fit
}

fit_merlin_scr_pn_pg_path <- function(train, merlin_cfg, solver_cfg, lambda_grid, method_label = "PN_PG") {
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pn$eig_floor)) solver_cfg$omega_prox_admm_pn$eig_floor else 0
  lambda_df <- data.frame(
    step = lambda_grid$step,
    lambda_gamma = lambda_grid$lambda_primary,
    lambda_Omega = lambda_grid$lambda_omega,
    stringsAsFactors = FALSE
  )
  fit <- fit_centered_scr_algorithm_path(
    train = train,
    solver_cfg = solver_cfg,
    study_cfg = build_merlin_study_shim(merlin_cfg),
    algorithm = "pn_pg",
    lambda_path_override = lambda_df
  )
  fit$raw_path <- lapply(fit$raw_path, mark_centered_psd_mode_output, delta = delta)
  fit$est_path <- relabel_estimator_path(
    lapply(
      fit$raw_path,
      convert_centered_fit_to_estimator,
      x_bar = train$x_bar,
      y_bar = train$y_bar,
      D_x = if (!is.null(train$D_x)) train$D_x else NULL,
      predictor_preprocess_mode = if (!is.null(train$predictor_preprocess_mode)) train$predictor_preprocess_mode else "center_only"
    ),
    method_label
  )
  fit
}

fit_merlin_scr_pn_single <- function(train, merlin_cfg, solver_cfg, lambda_primary, lambda_omega,
                                     cleanup_cfg = NULL,
                                     method_label = MERLIN_METHOD_LABEL_PN_AGGR,
                                     sparse_omega_retry_cfg = NULL,
                                     support_thresh = 1e-8,
                                     omega_output_mode = c("psd", "sparse")) {
  omega_output_mode <- match.arg(omega_output_mode)
  fit <- fit_centered_scr_algorithm_path(
    train = train,
    solver_cfg = solver_cfg,
    study_cfg = build_merlin_study_shim(merlin_cfg),
    algorithm = "pn",
    lambda_path_override = data.frame(
      step = 1L,
      lambda_gamma = lambda_primary,
      lambda_Omega = lambda_omega,
      stringsAsFactors = FALSE
    )
  )
  raw_fit <- fit$raw_path[[1]]
  if (!is.null(cleanup_cfg) && isTRUE(solver_cfg$final_pn_cleanup$enabled)) {
    raw_fit <- apply_centered_pn_final_full_iteration(
      fit = raw_fit,
      lambda_gamma = lambda_primary,
      lambda_Omega = lambda_omega,
      cfg_full = cleanup_cfg
    )
  }
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pn$eig_floor)) solver_cfg$omega_prox_admm_pn$eig_floor else 0
  if (identical(omega_output_mode, "sparse")) {
    raw_fit <- apply_centered_sparse_mode_omega_update(
      fit = raw_fit,
      lambda_Omega = lambda_omega,
      solver_cfg = solver_cfg,
      sparse_mode_max_iter = 1000L,
      precise_label = "sparse_mode_pn_selected"
    )
  } else {
    raw_fit <- mark_centered_psd_mode_output(raw_fit, delta = delta)
  }
  est <- convert_centered_fit_to_estimator(
    raw_fit,
    x_bar = train$x_bar,
    y_bar = train$y_bar,
    D_x = if (!is.null(train$D_x)) train$D_x else NULL,
    predictor_preprocess_mode = if (!is.null(train$predictor_preprocess_mode)) train$predictor_preprocess_mode else "center_only"
  )
  est$method <- method_label
  est
}

fit_merlin_scr_pn_pg_single <- function(train, merlin_cfg, solver_cfg, lambda_primary, lambda_omega, method_label = "PN_PG") {
  delta <- if (!is.null(solver_cfg$omega_prox_admm_pn$eig_floor)) solver_cfg$omega_prox_admm_pn$eig_floor else 0
  fit <- fit_centered_scr_algorithm_path(
    train = train,
    solver_cfg = solver_cfg,
    study_cfg = build_merlin_study_shim(merlin_cfg),
    algorithm = "pn_pg",
    lambda_path_override = data.frame(
      step = 1L,
      lambda_gamma = lambda_primary,
      lambda_Omega = lambda_omega,
      stringsAsFactors = FALSE
    )
  )
  raw_fit <- mark_centered_psd_mode_output(fit$raw_path[[1]], delta = delta)
  est <- convert_centered_fit_to_estimator(
    raw_fit,
    x_bar = train$x_bar,
    y_bar = train$y_bar,
    D_x = if (!is.null(train$D_x)) train$D_x else NULL,
    predictor_preprocess_mode = if (!is.null(train$predictor_preprocess_mode)) train$predictor_preprocess_mode else "center_only"
  )
  est$method <- method_label
  est
}

build_merlin_method_lambda_grid <- function(train, cfg, method_spec, section = c("1d", "2d")) {
  section <- match.arg(section)
  if (identical(method_spec$family, "mrce")) {
    if (identical(section, "1d")) {
      return(build_mrce_lambda_path_generic(train$X_raw, train$Y_raw, cfg$K, cfg$ratio_lambda))
    }
    return(build_mrce_lambda_grid_2d(train$X_raw, train$Y_raw, cfg$grid_size, cfg$ratio_lambda))
  }
  if (identical(section, "1d")) {
    return(build_scr_pg_lambda_path_generic(train$Xc, train$Yc, cfg$K, cfg$ratio_lambda))
  }
  build_scr_pg_lambda_grid_2d(train$Xc, train$Yc, cfg$grid_size, cfg$ratio_lambda)
}

fit_merlin_method_path <- function(train, cfg, method_spec, lambda_grid, mrce_fun) {
  if (identical(method_spec$family, "mrce")) {
    return(list(
      est_path = fit_merlin_mrce_path(train, lambda_grid, mrce_fun, method_spec$solver_cfg, method_label = method_spec$label),
      raw_path = NULL
    ))
  }
  if (identical(method_spec$algorithm, "pn_pg")) {
    return(fit_merlin_scr_pn_pg_path(train, cfg, method_spec$solver_cfg, lambda_grid, method_label = method_spec$label))
  }
  if (identical(method_spec$algorithm, "pg")) {
    return(fit_merlin_scr_pg_path(train, cfg, method_spec$solver_cfg, lambda_grid, method_label = method_spec$label))
  }
  fit_merlin_scr_pn_path(
    train = train,
    merlin_cfg = cfg,
    solver_cfg = method_spec$solver_cfg,
    lambda_grid = lambda_grid,
    method_label = method_spec$label,
    cleanup_cfg = method_spec$final_cleanup_cfg
  )
}

fit_merlin_method_single <- function(train, cfg, method_spec, mrce_fun, lambda_primary, lambda_omega) {
  if (identical(method_spec$family, "mrce")) {
    est <- fit_merlin_mrce_single(train, method_spec$solver_cfg, mrce_fun, lambda_primary, lambda_omega)
    est$method <- method_spec$label
    return(est)
  }
  if (identical(method_spec$algorithm, "pn_pg")) {
    est <- fit_merlin_scr_pn_pg_single(train, cfg, method_spec$solver_cfg, lambda_primary, lambda_omega, method_label = method_spec$label)
    est$method <- method_spec$label
    return(est)
  }
  if (identical(method_spec$algorithm, "pg")) {
    est <- fit_merlin_scr_pg_single(train, cfg, method_spec$solver_cfg, lambda_primary, lambda_omega)
    est$method <- method_spec$label
    return(est)
  }
  est <- fit_merlin_scr_pn_single(
    train = train,
    merlin_cfg = cfg,
    solver_cfg = method_spec$solver_cfg,
    lambda_primary = lambda_primary,
    lambda_omega = lambda_omega,
    cleanup_cfg = method_spec$final_cleanup_cfg
  )
  est$method <- method_spec$label
  est
}

build_tune_score_rows <- function(replication_id, section, method, lambda_grid, mse_eval) {
  data.frame(
    replication_id = replication_id,
    section = section,
    method = method,
    path_index = lambda_grid$step,
    primary_index = lambda_grid$primary_index,
    omega_index = lambda_grid$omega_index,
    lambda_primary = lambda_grid$lambda_primary,
    lambda_omega = lambda_grid$lambda_omega,
    cmse_tune = mse_eval$mses,
    is_selected = as.integer(lambda_grid$step == mse_eval$k_star),
    stringsAsFactors = FALSE
  )
}

build_tune_score_rows_lraw <- function(replication_id, section, method, lambda_grid, lraw_eval) {
  data.frame(
    replication_id = replication_id,
    section = section,
    method = method,
    path_index = lambda_grid$step,
    primary_index = lambda_grid$primary_index,
    omega_index = lambda_grid$omega_index,
    lambda_primary = lambda_grid$lambda_primary,
    lambda_omega = lambda_grid$lambda_omega,
    validation_L_raw = lraw_eval$losses,
    is_selected = as.integer(lambda_grid$step == lraw_eval$k_star),
    stringsAsFactors = FALSE
  )
}

collect_final_metrics_row <- function(replication_id, section, method, grid_row, cmse_tune_star, cmse_test_final,
                                      simple_mse_test_final,
                                      estimator, support_thresh) {
  nz <- support_ratio_metrics_centered(estimator$gamma_hat, extract_support_omega(estimator), support_thresh = support_thresh)
  data.frame(
    replication_id = replication_id,
    section = section,
    method = method,
    tuned_path_index = grid_row$step,
    primary_index = grid_row$primary_index,
    omega_index = grid_row$omega_index,
    cmse_tune = cmse_tune_star,
    cmse_test_final = cmse_test_final,
    simple_mse_test_final = simple_mse_test_final,
    lambda_primary_star = grid_row$lambda_primary,
    lambda_omega_star = grid_row$lambda_omega,
    gamma_nonzero_ratio = nz$gamma_nonzero_ratio,
    omega_nonzero_ratio = nz$omega_nonzero_ratio,
    converged = if (!is.null(estimator$converged)) estimator$converged else TRUE,
    stop_reason = if (!is.null(estimator$stop_reason)) estimator$stop_reason else "fit_completed",
    elapsed_time_sec = if (!is.null(estimator$elapsed_time_sec)) estimator$elapsed_time_sec else NA_real_,
    outer_iters = if (!is.null(estimator$outer_iters)) estimator$outer_iters else NA_real_,
    pn_inner_admm_iters_total = if (!is.null(estimator$pn_inner_admm_iters_total)) estimator$pn_inner_admm_iters_total else NA_real_,
    omega_prox_admm_iters_total = if (!is.null(estimator$omega_prox_admm_iters_total)) estimator$omega_prox_admm_iters_total else NA_real_,
    final_omega_update_mode = if (!is.null(estimator$final_omega_update_mode)) estimator$final_omega_update_mode else NA_character_,
    final_omega_update_label = if (!is.null(estimator$final_omega_update_label)) estimator$final_omega_update_label else NA_character_,
    final_omega_update_applied = if (!is.null(estimator$final_omega_update_applied)) estimator$final_omega_update_applied else NA,
    final_omega_update_iters = if (!is.null(estimator$final_omega_update_iters)) estimator$final_omega_update_iters else NA_real_,
    final_omega_update_converged = if (!is.null(estimator$final_omega_update_converged)) estimator$final_omega_update_converged else NA,
    final_omega_support_min_eig = if (!is.null(estimator$final_omega_support_min_eig)) estimator$final_omega_support_min_eig else NA_real_,
    final_omega_support_is_pd = if (!is.null(estimator$final_omega_support_is_pd)) estimator$final_omega_support_is_pd else NA,
    final_pn_cleanup_applied = if (!is.null(estimator$final_pn_cleanup_applied)) estimator$final_pn_cleanup_applied else NA,
    final_pn_cleanup_accepted = if (!is.null(estimator$final_pn_cleanup_accepted)) estimator$final_pn_cleanup_accepted else NA,
    final_pn_cleanup_inner_iters = if (!is.null(estimator$final_pn_cleanup_inner_iters)) estimator$final_pn_cleanup_inner_iters else NA_real_,
    final_pn_cleanup_omega_iters = if (!is.null(estimator$final_pn_cleanup_omega_iters)) estimator$final_pn_cleanup_omega_iters else NA_real_,
    final_pn_cleanup_loss_delta = if (!is.null(estimator$final_pn_cleanup_loss_delta)) estimator$final_pn_cleanup_loss_delta else NA_real_,
    pn_pg_pn_accept_count = if (!is.null(estimator$pn_pg_pn_accept_count)) estimator$pn_pg_pn_accept_count else NA_real_,
    pn_pg_pg_accept_count = if (!is.null(estimator$pn_pg_pg_accept_count)) estimator$pn_pg_pg_accept_count else NA_real_,
    pn_pg_pn_fail_count = if (!is.null(estimator$pn_pg_pn_fail_count)) estimator$pn_pg_pn_fail_count else NA_real_,
    pn_pg_pg_fail_count = if (!is.null(estimator$pn_pg_pg_fail_count)) estimator$pn_pg_pg_fail_count else NA_real_,
    pn_pg_backtrack_stalls = if (!is.null(estimator$pn_pg_backtrack_stalls)) estimator$pn_pg_backtrack_stalls else NA_real_,
    pn_pg_last_step_mode = if (!is.null(estimator$pn_pg_last_step_mode)) estimator$pn_pg_last_step_mode else NA_character_,
    stringsAsFactors = FALSE
  )
}

collect_final_metrics_row_lraw <- function(replication_id, section, method, grid_row, validation_lraw_star,
                                           test_lraw_final, estimator, support_thresh) {
  nz <- support_ratio_metrics_centered(estimator$gamma_hat, extract_support_omega(estimator), support_thresh = support_thresh)
  data.frame(
    replication_id = replication_id,
    section = section,
    method = method,
    tuned_path_index = grid_row$step,
    primary_index = grid_row$primary_index,
    omega_index = grid_row$omega_index,
    validation_L_raw = validation_lraw_star,
    test_L_raw = test_lraw_final,
    lambda_primary_star = grid_row$lambda_primary,
    lambda_omega_star = grid_row$lambda_omega,
    gamma_nonzero_ratio = nz$gamma_nonzero_ratio,
    omega_nonzero_ratio = nz$omega_nonzero_ratio,
    converged = if (!is.null(estimator$converged)) estimator$converged else TRUE,
    stop_reason = if (!is.null(estimator$stop_reason)) estimator$stop_reason else "fit_completed",
    elapsed_time_sec = if (!is.null(estimator$elapsed_time_sec)) estimator$elapsed_time_sec else NA_real_,
    outer_iters = if (!is.null(estimator$outer_iters)) estimator$outer_iters else NA_real_,
    pn_inner_admm_iters_total = if (!is.null(estimator$pn_inner_admm_iters_total)) estimator$pn_inner_admm_iters_total else NA_real_,
    omega_prox_admm_iters_total = if (!is.null(estimator$omega_prox_admm_iters_total)) estimator$omega_prox_admm_iters_total else NA_real_,
    final_omega_update_mode = if (!is.null(estimator$final_omega_update_mode)) estimator$final_omega_update_mode else NA_character_,
    final_omega_update_label = if (!is.null(estimator$final_omega_update_label)) estimator$final_omega_update_label else NA_character_,
    final_omega_update_applied = if (!is.null(estimator$final_omega_update_applied)) estimator$final_omega_update_applied else NA,
    final_omega_update_iters = if (!is.null(estimator$final_omega_update_iters)) estimator$final_omega_update_iters else NA_real_,
    final_omega_update_converged = if (!is.null(estimator$final_omega_update_converged)) estimator$final_omega_update_converged else NA,
    final_omega_support_min_eig = if (!is.null(estimator$final_omega_support_min_eig)) estimator$final_omega_support_min_eig else NA_real_,
    final_omega_support_is_pd = if (!is.null(estimator$final_omega_support_is_pd)) estimator$final_omega_support_is_pd else NA,
    final_pn_cleanup_applied = if (!is.null(estimator$final_pn_cleanup_applied)) estimator$final_pn_cleanup_applied else NA,
    final_pn_cleanup_accepted = if (!is.null(estimator$final_pn_cleanup_accepted)) estimator$final_pn_cleanup_accepted else NA,
    final_pn_cleanup_inner_iters = if (!is.null(estimator$final_pn_cleanup_inner_iters)) estimator$final_pn_cleanup_inner_iters else NA_real_,
    final_pn_cleanup_omega_iters = if (!is.null(estimator$final_pn_cleanup_omega_iters)) estimator$final_pn_cleanup_omega_iters else NA_real_,
    final_pn_cleanup_loss_delta = if (!is.null(estimator$final_pn_cleanup_loss_delta)) estimator$final_pn_cleanup_loss_delta else NA_real_,
    pn_pg_pn_accept_count = if (!is.null(estimator$pn_pg_pn_accept_count)) estimator$pn_pg_pn_accept_count else NA_real_,
    pn_pg_pg_accept_count = if (!is.null(estimator$pn_pg_pg_accept_count)) estimator$pn_pg_pg_accept_count else NA_real_,
    pn_pg_pn_fail_count = if (!is.null(estimator$pn_pg_pn_fail_count)) estimator$pn_pg_pn_fail_count else NA_real_,
    pn_pg_pg_fail_count = if (!is.null(estimator$pn_pg_pg_fail_count)) estimator$pn_pg_pg_fail_count else NA_real_,
    pn_pg_backtrack_stalls = if (!is.null(estimator$pn_pg_backtrack_stalls)) estimator$pn_pg_backtrack_stalls else NA_real_,
    pn_pg_last_step_mode = if (!is.null(estimator$pn_pg_last_step_mode)) estimator$pn_pg_last_step_mode else NA_character_,
    stringsAsFactors = FALSE
  )
}

build_lraw_verification_rows <- function(replication_id, section, method, split_name, estimator, X_raw, Y_raw) {
  direct_loss <- tryCatch(
    raw_gaussian_loss_from_estimator(estimator, X_raw, Y_raw, method = "direct"),
    error = function(e) NA_real_
  )
  centered_loss <- tryCatch(
    raw_gaussian_loss_from_estimator(estimator, X_raw, Y_raw, method = "centered_moments"),
    error = function(e) NA_real_
  )
  data.frame(
    replication_id = replication_id,
    section = section,
    method = method,
    split = split_name,
    validation_L_raw_direct = direct_loss,
    validation_L_raw_centered = centered_loss,
    abs_diff = abs(direct_loss - centered_loss),
    stringsAsFactors = FALSE
  )
}

summarize_lraw_verification_checks <- function(verification_df) {
  groups <- split(verification_df, list(verification_df$section, verification_df$method, verification_df$split), drop = TRUE)
  rows <- lapply(groups, function(df) {
    data.frame(
      section = df$section[1],
      method = df$method[1],
      split = df$split[1],
      checked_points = nrow(df),
      max_abs_diff = if (any(is.finite(df$abs_diff))) max(df$abs_diff, na.rm = TRUE) else NA_real_,
      mean_abs_diff = safe_mean(df$abs_diff),
      all_below_1e10 = all(df$abs_diff <= 1e-10, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  bind_rows_safe(rows)
}

summarize_merlin_lraw <- function(metrics_df) {
  rows <- lapply(split(metrics_df$test_L_raw, metrics_df$method), function(x) {
    data.frame(test_L_raw_mean = safe_mean(x), test_L_raw_se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  })
  out <- bind_rows_safe(rows)
  out$method <- names(split(metrics_df$test_L_raw, metrics_df$method))
  out <- out[, c("method", "test_L_raw_mean", "test_L_raw_se", "R")]
  out$method <- factor(out$method, levels = merlin_method_levels())
  out
}

summarize_merlin_validation_lraw <- function(metrics_df) {
  rows <- lapply(split(metrics_df$validation_L_raw, metrics_df$method), function(x) {
    data.frame(validation_L_raw_mean = safe_mean(x), validation_L_raw_se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  })
  out <- bind_rows_safe(rows)
  out$method <- names(split(metrics_df$validation_L_raw, metrics_df$method))
  out <- out[, c("method", "validation_L_raw_mean", "validation_L_raw_se", "R")]
  out$method <- factor(out$method, levels = merlin_method_levels())
  out
}

summarize_merlin_cmse <- function(metrics_df) {
  rows <- lapply(split(metrics_df$cmse_test_final, metrics_df$method), function(x) {
    data.frame(cmse_mean = safe_mean(x), cmse_se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  })
  out <- bind_rows_safe(rows)
  out$method <- names(split(metrics_df$cmse_test_final, metrics_df$method))
  out <- out[, c("method", "cmse_mean", "cmse_se", "R")]
  out$method <- factor(out$method, levels = merlin_method_levels())
  out
}

summarize_merlin_simple_mse <- function(metrics_df) {
  rows <- lapply(split(metrics_df$simple_mse_test_final, metrics_df$method), function(x) {
    data.frame(simple_mse_mean = safe_mean(x), simple_mse_se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  })
  out <- bind_rows_safe(rows)
  out$method <- names(split(metrics_df$simple_mse_test_final, metrics_df$method))
  out <- out[, c("method", "simple_mse_mean", "simple_mse_se", "R")]
  out$method <- factor(out$method, levels = merlin_method_levels())
  out
}

summarize_merlin_kl <- function(kl_rep_df) {
  kl_summary_rows <- lapply(split(kl_rep_df, list(kl_rep_df$method, kl_rep_df$j), drop = TRUE), function(df) {
    data.frame(
      method = df$method[1],
      j = df$j[1],
      kl_mean = safe_mean(df$kl_mean_over_test_rows),
      kl_se = safe_se(df$kl_mean_over_test_rows),
      R = sum(is.finite(df$kl_mean_over_test_rows)),
      stringsAsFactors = FALSE
    )
  })
  kl_summary <- bind_rows_safe(kl_summary_rows)
  kl_summary <- kl_summary[order(kl_summary$method, kl_summary$j), , drop = FALSE]
  kl_summary$method <- factor(kl_summary$method, levels = merlin_method_levels())

  kl_overall_rep_rows <- lapply(split(kl_rep_df, list(kl_rep_df$replication_id, kl_rep_df$method), drop = TRUE), function(df) {
    data.frame(
      replication_id = df$replication_id[1],
      method = df$method[1],
      kl_overall = safe_mean(df$kl_mean_over_test_rows),
      stringsAsFactors = FALSE
    )
  })
  kl_overall_rep <- bind_rows_safe(kl_overall_rep_rows)
  overall_rows <- lapply(split(kl_overall_rep$kl_overall, kl_overall_rep$method), function(x) {
    data.frame(kl_overall_mean = safe_mean(x), kl_overall_se = safe_se(x), R = sum(is.finite(x)), stringsAsFactors = FALSE)
  })
  kl_overall_summary <- bind_rows_safe(overall_rows)
  kl_overall_summary$method <- names(split(kl_overall_rep$kl_overall, kl_overall_rep$method))
  kl_overall_summary <- kl_overall_summary[, c("method", "kl_overall_mean", "kl_overall_se", "R")]
  kl_overall_summary$method <- factor(kl_overall_summary$method, levels = merlin_method_levels())

  list(by_j = kl_summary, overall = kl_overall_summary)
}

roc_auc_trapezoid <- function(fpr, tpr) {
  keep <- is.finite(fpr) & is.finite(tpr)
  fpr <- fpr[keep]
  tpr <- tpr[keep]
  if (length(fpr) < 2L) return(NA_real_)
  ord <- order(fpr, tpr)
  fpr <- fpr[ord]
  tpr <- tpr[ord]
  dedup <- !duplicated(fpr)
  fpr <- fpr[dedup]
  tpr <- tpr[dedup]
  if (length(fpr) < 2L) return(NA_real_)
  sum(diff(fpr) * (head(tpr, -1L) + tail(tpr, -1L)) / 2)
}

summarize_roc_auc_path <- function(roc_df) {
  groups <- split(roc_df, list(roc_df$support_type, roc_df$method, roc_df$replication_id), drop = TRUE)
  auc_rows <- lapply(groups, function(df) {
    data.frame(
      support_type = df$support_type[1],
      method = df$method[1],
      replication_id = df$replication_id[1],
      auc = roc_auc_trapezoid(df$fpr, df$tpr),
      stringsAsFactors = FALSE
    )
  })
  auc_df <- bind_rows_safe(auc_rows)
  summary_rows <- lapply(split(auc_df, list(auc_df$support_type, auc_df$method), drop = TRUE), function(df) {
    data.frame(
      support_type = df$support_type[1],
      method = df$method[1],
      auc_mean = safe_mean(df$auc),
      auc_se = safe_se(df$auc),
      R = sum(is.finite(df$auc)),
      stringsAsFactors = FALSE
    )
  })
  list(raw = auc_df, summary = bind_rows_safe(summary_rows))
}

build_roc_frontier <- function(df) {
  keep <- is.finite(df$fpr) & is.finite(df$tpr)
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0) return(df)
  agg <- stats::aggregate(tpr ~ fpr, data = df, FUN = max)
  agg <- agg[order(agg$fpr), , drop = FALSE]
  agg$tpr <- cummax(agg$tpr)
  agg
}

summarize_roc_auc_grid <- function(roc_df) {
  groups <- split(roc_df, list(roc_df$support_type, roc_df$method, roc_df$replication_id), drop = TRUE)
  frontier_rows <- list()
  auc_rows <- list()
  idx <- 0L
  for (df in groups) {
    frontier <- build_roc_frontier(df)
    idx <- idx + 1L
    if (nrow(frontier) > 0) {
      frontier$support_type <- df$support_type[1]
      frontier$method <- df$method[1]
      frontier$replication_id <- df$replication_id[1]
      frontier_rows[[idx]] <- frontier[, c("support_type", "method", "replication_id", "fpr", "tpr")]
    }
    auc_rows[[idx]] <- data.frame(
      support_type = df$support_type[1],
      method = df$method[1],
      replication_id = df$replication_id[1],
      auc = roc_auc_trapezoid(frontier$fpr, frontier$tpr),
      stringsAsFactors = FALSE
    )
  }
  auc_df <- bind_rows_safe(auc_rows)
  frontier_df <- bind_rows_safe(frontier_rows)
  summary_rows <- lapply(split(auc_df, list(auc_df$support_type, auc_df$method), drop = TRUE), function(df) {
    data.frame(
      support_type = df$support_type[1],
      method = df$method[1],
      auc_mean = safe_mean(df$auc),
      auc_se = safe_se(df$auc),
      R = sum(is.finite(df$auc)),
      stringsAsFactors = FALSE
    )
  })
  list(raw = auc_df, frontier = frontier_df, summary = bind_rows_safe(summary_rows))
}

write_merlin_lraw_plot <- function(metrics_df, out_file, title_txt) {
  p <- ggplot(metrics_df, aes(x = factor(method, levels = merlin_method_levels()), y = test_L_raw, fill = method)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.12, alpha = 0.45, size = 1.3) +
    labs(title = title_txt, x = NULL, y = "L_raw on held-out test sample", fill = "Method") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none")
  ggsave(out_file, p, width = 8, height = 5, dpi = 300)
}

write_merlin_simple_mse_plot <- function(metrics_df, out_file, title_txt) {
  p <- ggplot(metrics_df, aes(x = factor(method, levels = merlin_method_levels()), y = simple_mse_test_final, fill = method)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.12, alpha = 0.45, size = 1.3) +
    labs(title = title_txt, x = NULL, y = "Simple MSE on held-out test sample", fill = "Method") +
    theme_minimal(base_size = 12) +
    theme(legend.position = "none")
  ggsave(out_file, p, width = 8, height = 5, dpi = 300)
}

write_merlin_kl_plot <- function(kl_summary, out_file, title_txt) {
  p <- ggplot(kl_summary, aes(x = j, y = kl_mean, color = method, group = method)) +
    geom_line(linewidth = 0.9) +
    geom_point(size = 1.5) +
    geom_errorbar(aes(ymin = pmax(kl_mean - kl_se, 0), ymax = kl_mean + kl_se), width = 0.18, alpha = 0.7) +
    labs(title = title_txt, x = "Response coordinate j", y = "Mean KL(Q_hat || P_true)", color = "Method") +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 9, height = 5, dpi = 300)
}

write_merlin_runtime_iteration_plot <- function(metrics_df, out_file, title_txt) {
  diag_rows <- list(
    data.frame(replication_id = metrics_df$replication_id, method = metrics_df$method, metric = "Elapsed time (sec)", value = metrics_df$elapsed_time_sec, stringsAsFactors = FALSE),
    data.frame(replication_id = metrics_df$replication_id, method = metrics_df$method, metric = "Outer iterations", value = metrics_df$outer_iters, stringsAsFactors = FALSE),
    data.frame(replication_id = metrics_df$replication_id, method = metrics_df$method, metric = "Omega-prox iterations", value = metrics_df$omega_prox_admm_iters_total, stringsAsFactors = FALSE)
  )
  if ("pn_inner_admm_iters_total" %in% names(metrics_df)) {
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      replication_id = metrics_df$replication_id,
      method = metrics_df$method,
      metric = "PN subproblem ADMM iterations",
      value = metrics_df$pn_inner_admm_iters_total,
      stringsAsFactors = FALSE
    )
  }
  if ("final_omega_update_iters" %in% names(metrics_df)) {
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      replication_id = metrics_df$replication_id,
      method = metrics_df$method,
      metric = "Final omega update iterations",
      value = metrics_df$final_omega_update_iters,
      stringsAsFactors = FALSE
    )
  }
  if ("final_pn_cleanup_inner_iters" %in% names(metrics_df)) {
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      replication_id = metrics_df$replication_id,
      method = metrics_df$method,
      metric = "Final PN cleanup inner iters",
      value = metrics_df$final_pn_cleanup_inner_iters,
      stringsAsFactors = FALSE
    )
  }
  if ("final_pn_cleanup_omega_iters" %in% names(metrics_df)) {
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      replication_id = metrics_df$replication_id,
      method = metrics_df$method,
      metric = "Final PN cleanup omega iters",
      value = metrics_df$final_pn_cleanup_omega_iters,
      stringsAsFactors = FALSE
    )
  }
  diag_df <- bind_rows_safe(diag_rows)
  diag_df <- diag_df[is.finite(diag_df$value), , drop = FALSE]
  p <- ggplot(diag_df, aes(x = factor(method, levels = merlin_method_levels()), y = value, fill = method)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(width = 0.12, alpha = 0.45, size = 1.1) +
    facet_wrap(~metric, scales = "free_y") +
    labs(title = title_txt, x = NULL, y = NULL, fill = "Method") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none")
  ggsave(out_file, p, width = 10, height = 6, dpi = 300)
}

write_merlin_heatmap_plot_lraw <- function(tune_scores_df, method_label, out_file, title_txt) {
  df <- tune_scores_df[tune_scores_df$method == method_label, , drop = FALSE]
  if (nrow(df) == 0L) {
    p <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No tune scores", size = 5) +
      xlim(0, 1) +
      ylim(0, 1) +
      labs(title = title_txt, x = NULL, y = NULL) +
      theme_minimal(base_size = 12)
    ggsave(out_file, p, width = 6, height = 5, dpi = 300)
    return(invisible(out_file))
  }
  df <- stats::aggregate(validation_L_raw ~ primary_index + omega_index, data = df, FUN = safe_mean)
  p <- ggplot(df, aes(x = omega_index, y = primary_index, fill = validation_L_raw)) +
    geom_tile(color = "white") +
    scale_y_reverse() +
    labs(title = title_txt, x = "Omega grid index", y = "Regression grid index", fill = "Mean validation L_raw") +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 6, height = 5, dpi = 300)
}

write_merlin_roc_grid_plot <- function(raw_df, frontier_df, out_file, title_txt) {
  raw_df <- raw_df[is.finite(raw_df$fpr) & is.finite(raw_df$tpr), , drop = FALSE]
  frontier_df <- frontier_df[is.finite(frontier_df$fpr) & is.finite(frontier_df$tpr), , drop = FALSE]
  if (nrow(raw_df) == 0L) {
    p <- ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = "No finite ROC points", size = 5) +
      xlim(0, 1) +
      ylim(0, 1) +
      labs(title = title_txt, x = "False Positive Rate", y = "True Positive Rate") +
      theme_minimal(base_size = 12)
    ggsave(out_file, p, width = 7, height = 6, dpi = 300)
    return(invisible(out_file))
  }
  tuned_df <- raw_df[raw_df$is_tuned_point == 1, , drop = FALSE]
  frontier_df$curve_id <- interaction(frontier_df$method, frontier_df$replication_id, drop = TRUE)
  p <- ggplot() +
    geom_point(data = raw_df, aes(x = fpr, y = tpr, color = method), alpha = 0.25, size = 1.4) +
    geom_line(data = frontier_df, aes(x = fpr, y = tpr, color = method, group = curve_id), linewidth = 0.8, alpha = 0.75) +
    geom_point(data = tuned_df, aes(x = fpr, y = tpr, fill = method), shape = 21, color = "black", size = 2.2, stroke = 0.35) +
    labs(title = title_txt, x = "False Positive Rate", y = "True Positive Rate", color = "Method", fill = "Method") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_minimal(base_size = 12)
  ggsave(out_file, p, width = 7, height = 6, dpi = 300)
  invisible(out_file)
}

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

html_table <- function(df, digits = 6) {
  if (is.null(df) || nrow(df) == 0) return("<p><em>No rows.</em></p>")
  fmt_df <- df
  for (nm in names(fmt_df)) {
    if (is.numeric(fmt_df[[nm]])) {
      fmt_df[[nm]] <- ifelse(is.finite(fmt_df[[nm]]), format(round(fmt_df[[nm]], digits), nsmall = 0, trim = TRUE), NA)
    }
  }
  header <- paste(sprintf("<th>%s</th>", html_escape(names(fmt_df))), collapse = "")
  body <- apply(fmt_df, 1, function(row) {
    paste0("<tr>", paste(sprintf("<td>%s</td>", html_escape(row)), collapse = ""), "</tr>")
  })
  paste0("<table><thead><tr>", header, "</tr></thead><tbody>", paste(body, collapse = ""), "</tbody></table>")
}

metric_best_method <- function(df, value_col) {
  if (is.null(df) || nrow(df) == 0L || !(value_col %in% names(df))) return(NA_character_)
  vals <- df[[value_col]]
  keep <- is.finite(vals)
  if (!any(keep)) return(NA_character_)
  as.character(df$method[keep][which.min(vals[keep])])
}

get_section_call <- function(lraw_summary, kl_overall_summary) {
  best_lraw <- metric_best_method(lraw_summary, "test_L_raw_mean")
  best_kl <- metric_best_method(kl_overall_summary, "kl_overall_mean")
  if (is.na(best_lraw) || is.na(best_kl)) {
    "Mixed result"
  } else if (identical(best_lraw, best_kl)) {
    sprintf("%s best overall", best_lraw)
  } else {
    "Mixed result"
  }
}

build_merlin_section_interpretation <- function(section_label, validation_lraw_summary, test_lraw_summary, kl_overall_summary, auc_summary, metrics_df, cfg) {
  overall_call <- get_section_call(test_lraw_summary, kl_overall_summary)
  best_validation_lraw <- metric_best_method(validation_lraw_summary, "validation_L_raw_mean")
  best_test_lraw <- metric_best_method(test_lraw_summary, "test_L_raw_mean")
  best_kl <- metric_best_method(kl_overall_summary, "kl_overall_mean")
  gamma_auc_best <- metric_best_method(auc_summary[auc_summary$support_type == "gamma", , drop = FALSE], "auc_mean")
  omega_auc_best <- metric_best_method(auc_summary[auc_summary$support_type == "omega", , drop = FALSE], "auc_mean")

  bullets <- c(
    sprintf("[%s] <strong>%s</strong>.", html_escape(section_label), html_escape(overall_call)),
    sprintf("Best mean selected validation L_raw: <code>%s</code>.", html_escape(best_validation_lraw)),
    sprintf("Best mean final test L_raw: <code>%s</code>.", html_escape(best_test_lraw)),
    sprintf("Best mean final overall KL: <code>%s</code>.", html_escape(best_kl)),
    sprintf("Best gamma-support ROC AUC: <code>%s</code>; best Omega-support ROC AUC: <code>%s</code>.", html_escape(gamma_auc_best), html_escape(omega_auc_best))
  )

  for (method_label in merlin_scr_method_levels()) {
    method_rows <- metrics_df[as.character(metrics_df$method) == method_label, , drop = FALSE]
    if (nrow(method_rows) == 0L) next
    top_stop_reason <- names(sort(table(method_rows$stop_reason), decreasing = TRUE))[1]
    conv_rate <- safe_mean(as.numeric(method_rows$converged))
    refine_rate <- safe_mean(as.numeric(method_rows$final_omega_update_applied))
    refine_iter_mean <- safe_mean(method_rows$final_omega_update_iters)
    bullets <- c(
      bullets,
      sprintf("%s convergence rate = <code>%s</code>; most common stop reason = <code>%s</code>.",
              html_escape(method_label), format(conv_rate, digits = 4), html_escape(top_stop_reason)),
      sprintf("%s post-stop Omega refine rate = <code>%s</code>; mean final-update iterations = <code>%s</code>.",
              html_escape(method_label), format(refine_rate, digits = 4), format(refine_iter_mean, digits = 6))
    )
    if (identical(method_label, MERLIN_METHOD_LABEL_PN_AGGR)) {
      cleanup_accept_rate <- safe_mean(as.numeric(method_rows$final_pn_cleanup_accepted))
      cleanup_inner_mean <- safe_mean(method_rows$final_pn_cleanup_inner_iters)
      cleanup_omega_mean <- safe_mean(method_rows$final_pn_cleanup_omega_iters)
      bullets <- c(
        bullets,
        sprintf("%s uses aggressive inner caps but finishes with one extra PN cleanup step; cleanup accept rate = <code>%s</code>, mean cleanup inner iters = <code>%s</code>, mean cleanup omega-prox iters = <code>%s</code>.",
                html_escape(method_label), format(cleanup_accept_rate, digits = 4), format(cleanup_inner_mean, digits = 6), format(cleanup_omega_mean, digits = 6))
      )
    }
  }

  if (!identical(best_kl, MERLIN_METHOD_LABEL_MRCE)) {
    bullets <- c(bullets, "A non-MRCE method winning KL would suggest the precision estimate is finally accurate enough to offset any optimization bias.")
  } else {
    bullets <- c(bullets, "If MRCE still wins KL, the remaining bottleneck is likely Omega accuracy rather than gamma sparsity alone.")
  }
  if (section_label == "1D path comparison") {
    bullets <- c(bullets, "In 1D, the coupled path can still be restrictive because the regression and Omega penalties move together.")
  } else {
    bullets <- c(bullets, sprintf("The %dx%d grid relaxes the coupled-path restriction, so any shift here is informative about whether the 1D path was the real bottleneck.", cfg$grid_size, cfg$grid_size))
  }
  list(overall_call = overall_call, bullets = bullets)
}

build_merlin_summary_card <- function(section_results) {
  rows <- lapply(names(section_results), function(section_key) {
    sec <- section_results[[section_key]]
    data.frame(
      section = section_key,
      overall_call = get_section_call(sec$test_lraw_summary, sec$kl_overall_summary),
      best_validation_L_raw_method = metric_best_method(sec$validation_lraw_summary, "validation_L_raw_mean"),
      best_test_L_raw_method = metric_best_method(sec$test_lraw_summary, "test_L_raw_mean"),
      best_kl_method = metric_best_method(sec$kl_overall_summary, "kl_overall_mean"),
      best_gamma_auc_method = metric_best_method(sec$auc_summary[sec$auc_summary$support_type == "gamma", , drop = FALSE], "auc_mean"),
      best_omega_auc_method = metric_best_method(sec$auc_summary[sec$auc_summary$support_type == "omega", , drop = FALSE], "auc_mean"),
      stringsAsFactors = FALSE
    )
  })
  bind_rows_safe(rows)
}

write_merlin_section_html <- function(title_txt, sec, include_heatmaps = FALSE) {
  interpretation <- build_merlin_section_interpretation(title_txt, sec$validation_lraw_summary, sec$test_lraw_summary, sec$kl_overall_summary, sec$auc_summary, sec$metrics_df, sec$cfg)
  scr_rows <- sec$metrics_df[as.character(sec$metrics_df$method) %in% merlin_scr_method_levels(), , drop = FALSE]
  if (nrow(scr_rows) > 0L) {
    stop_reason_counts <- as.data.frame(table(
      method = trimws(as.character(scr_rows$method)),
      stop_reason = trimws(as.character(scr_rows$stop_reason))
    ), stringsAsFactors = FALSE)
    names(stop_reason_counts)[3] <- "count"
    stop_reason_counts <- stop_reason_counts[stop_reason_counts$count > 0L, , drop = FALSE]
    stop_reason_counts <- stop_reason_counts[order(stop_reason_counts$method, -stop_reason_counts$count), , drop = FALSE]
  } else {
    stop_reason_counts <- data.frame(
      method = "none",
      stop_reason = "none_recorded",
      count = 0L,
      stringsAsFactors = FALSE
    )
  }
  blocks <- c(
    sprintf("  <section class='card'><h2>%s</h2><ul>%s</ul></section>",
            html_escape(title_txt),
            paste(sprintf("<li>%s</li>", interpretation$bullets), collapse = "")),
    "  <div class='grid2'>",
    sprintf("    <div class='card'><h3>Selected Validation L_raw</h3>%s</div>",
            html_table(sec$validation_lraw_summary)),
    sprintf("    <div class='card'><h3>Final Test L_raw</h3><img src='%s' alt='%s L_raw' />%s</div>",
            html_escape(sec$plot_paths$lraw), html_escape(title_txt), html_table(sec$test_lraw_summary)),
    "  </div>",
    "  <div class='grid2'>",
    sprintf("    <div class='card'><h3>L_raw verification summary</h3>%s</div>",
            html_table(sec$verification_summary)),
    sprintf("    <div class='card'><h3>Final overall KL</h3>%s</div>", html_table(sec$kl_overall_summary)),
    sprintf("    <div class='card'><h3>Coordinate-wise KL_j</h3><img src='%s' alt='%s KL by coordinate' /></div>",
            html_escape(sec$plot_paths$kl), html_escape(title_txt)),
    sprintf("    <div class='card'><h3>Runtime and iteration diagnostics</h3><img src='%s' alt='%s diagnostics' /></div>",
            html_escape(sec$plot_paths$diagnostics), html_escape(title_txt)),
    "  </div>"
  )
  if (isTRUE(include_heatmaps)) {
    heatmap_blocks <- c("  <div class='grid2'>")
    for (method_label in merlin_method_levels()) {
      key <- merlin_method_slug(method_label)
      heatmap_path <- sec$plot_paths$heatmaps[[key]]
      heatmap_blocks <- c(
        heatmap_blocks,
        sprintf("    <div class='card'><h3>%s validation L_raw heatmap</h3><img src='%s' alt='%s %s validation L_raw heatmap' /></div>",
                html_escape(method_label), html_escape(heatmap_path), html_escape(title_txt), html_escape(method_label))
      )
    }
    heatmap_blocks <- c(heatmap_blocks, "  </div>")
    blocks <- c(
      blocks,
      heatmap_blocks
    )
  }
  c(
    blocks,
    "  <div class='grid2'>",
    sprintf("    <div class='card'><h3>Gamma support ROC</h3><img src='%s' alt='%s gamma ROC' />%s</div>",
            html_escape(sec$plot_paths$roc_gamma), html_escape(title_txt),
            html_table(sec$auc_summary[sec$auc_summary$support_type == "gamma", , drop = FALSE])),
    sprintf("    <div class='card'><h3>Omega support ROC</h3><img src='%s' alt='%s omega ROC' />%s</div>",
            html_escape(sec$plot_paths$roc_omega), html_escape(title_txt),
            html_table(sec$auc_summary[sec$auc_summary$support_type == "omega", , drop = FALSE])),
    "  </div>",
    "  <div class='grid2'>",
    sprintf("    <div class='card'><h3>Non-MRCE stop reasons</h3>%s</div>", html_table(stop_reason_counts)),
    sprintf("    <div class='card'><h3>Coordinate-wise KL_j summary</h3>%s</div>", html_table(sec$kl_summary)),
    "  </div>",
    "  <div class='grid2'>",
    sprintf("    <div class='card'><h3>L_raw verification rows</h3>%s</div>", html_table(sec$verification_df)),
    sprintf("    <div class='card'><h3>Coordinate-system guardrail</h3><p>Held-out selection and reporting use <code>L_raw</code> with the centered-moment formula, and each run verifies agreement against the direct raw-data formula.</p></div>"),
    "  </div>"
  )
}

write_merlin_html_report <- function(cfg, config_df, section_results, out_file) {
  title_2d <- sprintf("%dx%d 2D tuning comparison", cfg$grid_size, cfg$grid_size)
  summary_df <- build_merlin_summary_card(section_results)
  lines <- c(
    "<!DOCTYPE html>",
    "<html lang='en'>",
    "<head>",
    "  <meta charset='utf-8' />",
    "  <title>Merlin: fair MRCE vs SCR-MRCE with L_raw tuning</title>",
    "  <style>",
    "    body { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif; margin: 28px auto; max-width: 1280px; color: #1f2937; line-height: 1.5; }",
    "    h1, h2, h3 { color: #111827; }",
    "    .grid2 { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 20px; margin-bottom: 20px; }",
    "    .card { border: 1px solid #e5e7eb; border-radius: 10px; padding: 16px; background: #ffffff; margin-bottom: 20px; }",
    "    img { width: 100%; height: auto; border: 1px solid #e5e7eb; border-radius: 8px; }",
    "    table { border-collapse: collapse; width: 100%; margin-top: 10px; }",
    "    th, td { border: 1px solid #d1d5db; padding: 8px 10px; text-align: left; }",
    "    th { background: #f3f4f6; }",
    "    ul { margin-top: 8px; }",
    "    code { background: #f3f4f6; padding: 1px 4px; border-radius: 4px; }",
    "  </style>",
    "</head>",
    "<body>",
    "  <h1>Merlin: fair MRCE vs SCR-MRCE with L_raw tuning</h1>",
    "  <p>This report compares MRCE with centered/new SCR-MRCE variants under a fair <code>train / tune / test</code> protocol. Each method is tuned independently on <code>tune</code> using held-out <code>L_raw</code>, refit on <code>train+tune</code>, and evaluated on held-out <code>test</code> using the same <code>L_raw</code> policy.</p>",
    "  <p>For SCR support metrics, the benchmark keeps a sparse Omega from the last post-stop update and separately keeps a PD Omega for prediction and KL. The aggressive PN variant also gets one extra PN cleanup step before export.</p>",
    "  <div class='card'>",
    "    <h2>Top summary</h2>",
    html_table(summary_df),
    "  </div>",
    "  <div class='card'>",
    "    <h2>Run configuration</h2>",
    html_table(config_df),
    "  </div>"
  )
  lines <- c(
    lines,
    write_merlin_section_html("1D path comparison", section_results[["1D path comparison"]], include_heatmaps = FALSE),
    write_merlin_section_html(title_2d, section_results[[title_2d]], include_heatmaps = TRUE),
    "</body>",
    "</html>"
  )
  writeLines(lines, out_file, useBytes = TRUE)
}

run_merlin_parallel <- function(X, FUN, n_cores) {
  cores <- as.integer(max(1L, min(length(X), n_cores)))
  if (length(X) == 0L) return(list())
  if (.Platform$OS.type == "windows" || cores <= 1L) {
    lapply(X, FUN)
  } else {
    parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = TRUE)
  }
}

run_single_merlin_main_replication_1d <- function(rep_id, cfg, method_specs, mrce_fun) {
  seed_base <- as.integer(cfg$seed + rep_id * 10000L)
  truth <- generate_truth(seed_truth = seed_base + 1L, cfg = cfg)
  train <- generate_dataset_from_truth(seed_data = seed_base + 2L, truth = truth, n = cfg$n_train, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  tune <- generate_dataset_from_truth(seed_data = seed_base + 3L, truth = truth, n = cfg$n_tune, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  test <- generate_dataset_from_truth(seed_data = seed_base + 4L, truth = truth, n = cfg$n_test, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  train_tune <- combine_merlin_datasets(train, tune)
  metrics_rows <- list()
  kl_rows <- list()
  tune_rows <- list()
  verification_rows <- list()
  idx <- 0L
  for (method_spec in method_specs) {
    lambda_grid <- build_merlin_method_lambda_grid(train, cfg, method_spec, section = "1d")
    fit_obj <- fit_merlin_method_path(train, cfg, method_spec, lambda_grid, mrce_fun)
    est_path <- fit_obj$est_path
    lraw_eval <- evaluate_path_lraw(est_path, tune$X_raw, tune$Y_raw, method = "centered_moments")
    star_row <- lambda_grid[lambda_grid$step == lraw_eval$k_star, , drop = FALSE]
    final_est <- fit_merlin_method_single(train_tune, cfg, method_spec, mrce_fun, star_row$lambda_primary, star_row$lambda_omega)
    test_lraw <- evaluate_path_lraw(list(final_est), test$X_raw, test$Y_raw, method = "centered_moments")$loss_star
    kl_vals <- compute_coordinate_kl(final_est, truth$truth_record, test$X_raw, test$Y_raw)
    idx <- idx + 1L
    metrics_rows[[idx]] <- collect_final_metrics_row_lraw(
      rep_id, "1d", method_spec$label, star_row, lraw_eval$loss_star, test_lraw, final_est, cfg$support_thresh
    )
    kl_rows[[idx]] <- data.frame(
      replication_id = rep_id,
      section = "1d",
      method = method_spec$label,
      j = seq_len(cfg$q),
      kl_mean_over_test_rows = kl_vals,
      stringsAsFactors = FALSE
    )
    tune_rows[[idx]] <- build_tune_score_rows_lraw(rep_id, "1d", method_spec$label, lambda_grid, lraw_eval)
    verification_rows[[idx]] <- bind_rows_safe(list(
      build_lraw_verification_rows(rep_id, "1d", method_spec$label, "validation", final_est, tune$X_raw, tune$Y_raw),
      build_lraw_verification_rows(rep_id, "1d", method_spec$label, "test", final_est, test$X_raw, test$Y_raw)
    ))
  }

  list(
    metrics_rows = bind_rows_safe(metrics_rows),
    kl_rows = bind_rows_safe(kl_rows),
    tune_rows = bind_rows_safe(tune_rows),
    verification_rows = bind_rows_safe(verification_rows)
  )
}

run_single_merlin_main_replication_2d <- function(rep_id, cfg, method_specs, mrce_fun) {
  seed_base <- as.integer(cfg$seed + 1000000L + rep_id * 10000L)
  truth <- generate_truth(seed_truth = seed_base + 1L, cfg = cfg)
  train <- generate_dataset_from_truth(seed_data = seed_base + 2L, truth = truth, n = cfg$n_train, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  tune <- generate_dataset_from_truth(seed_data = seed_base + 3L, truth = truth, n = cfg$n_tune, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  test <- generate_dataset_from_truth(seed_data = seed_base + 4L, truth = truth, n = cfg$n_test, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  train_tune <- combine_merlin_datasets(train, tune)
  metrics_rows <- list()
  kl_rows <- list()
  tune_rows <- list()
  verification_rows <- list()
  idx <- 0L
  for (method_spec in method_specs) {
    lambda_grid <- build_merlin_method_lambda_grid(train, cfg, method_spec, section = "2d")
    fit_obj <- fit_merlin_method_path(train, cfg, method_spec, lambda_grid, mrce_fun)
    est_path <- fit_obj$est_path
    lraw_eval <- evaluate_path_lraw(est_path, tune$X_raw, tune$Y_raw, method = "centered_moments")
    star_row <- lambda_grid[lambda_grid$step == lraw_eval$k_star, , drop = FALSE]
    final_est <- fit_merlin_method_single(train_tune, cfg, method_spec, mrce_fun, star_row$lambda_primary, star_row$lambda_omega)
    test_lraw <- evaluate_path_lraw(list(final_est), test$X_raw, test$Y_raw, method = "centered_moments")$loss_star
    kl_vals <- compute_coordinate_kl(final_est, truth$truth_record, test$X_raw, test$Y_raw)
    idx <- idx + 1L
    metrics_rows[[idx]] <- collect_final_metrics_row_lraw(
      rep_id, "2d", method_spec$label, star_row, lraw_eval$loss_star, test_lraw, final_est, cfg$support_thresh
    )
    kl_rows[[idx]] <- data.frame(
      replication_id = rep_id,
      section = "2d",
      method = method_spec$label,
      j = seq_len(cfg$q),
      kl_mean_over_test_rows = kl_vals,
      stringsAsFactors = FALSE
    )
    tune_rows[[idx]] <- build_tune_score_rows_lraw(rep_id, "2d", method_spec$label, lambda_grid, lraw_eval)
    verification_rows[[idx]] <- bind_rows_safe(list(
      build_lraw_verification_rows(rep_id, "2d", method_spec$label, "validation", final_est, tune$X_raw, tune$Y_raw),
      build_lraw_verification_rows(rep_id, "2d", method_spec$label, "test", final_est, test$X_raw, test$Y_raw)
    ))
  }

  list(
    metrics_rows = bind_rows_safe(metrics_rows),
    kl_rows = bind_rows_safe(kl_rows),
    tune_rows = bind_rows_safe(tune_rows),
    verification_rows = bind_rows_safe(verification_rows)
  )
}

run_single_merlin_roc_replication_1d <- function(rep_id, cfg, method_specs, mrce_fun) {
  seed_base <- as.integer(cfg$seed + 5000000L + rep_id * 10000L)
  truth <- generate_truth(seed_truth = seed_base + 1L, cfg = cfg)
  train <- generate_dataset_from_truth(seed_data = seed_base + 2L, truth = truth, n = cfg$n_train, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  tune <- generate_dataset_from_truth(seed_data = seed_base + 3L, truth = truth, n = cfg$n_tune, p = cfg$p, q = cfg$q, center_X = cfg$center_X)

  roc_gamma <- list()
  roc_omega <- list()
  idx <- 0L
  for (method_spec in method_specs) {
    lambda_grid <- build_merlin_method_lambda_grid(train, cfg, method_spec, section = "1d")
    est_path <- fit_merlin_method_path(train, cfg, method_spec, lambda_grid, mrce_fun)$est_path
    lraw_eval <- evaluate_path_lraw(est_path, tune$X_raw, tune$Y_raw, method = "centered_moments")
    idx <- idx + 1L
    roc_gamma[[idx]] <- roc_points_for_path(est_path, truth, cfg$support_thresh, support_type = "gamma", tuned_k = lraw_eval$k_star)
    roc_omega[[idx]] <- roc_points_for_path(est_path, truth, cfg$support_thresh, support_type = "omega", tuned_k = lraw_eval$k_star)
  }
  roc_gamma <- bind_rows_safe(roc_gamma)
  roc_omega <- bind_rows_safe(roc_omega)
  if (nrow(roc_gamma) > 0) {
    roc_gamma$replication_id <- rep_id
    roc_gamma$support_type <- "gamma"
    roc_gamma$section <- "1d"
  }
  if (nrow(roc_omega) > 0) {
    roc_omega$replication_id <- rep_id
    roc_omega$support_type <- "omega"
    roc_omega$section <- "1d"
  }
  list(roc_gamma = roc_gamma, roc_omega = roc_omega)
}

run_single_merlin_roc_replication_2d <- function(rep_id, cfg, method_specs, mrce_fun) {
  seed_base <- as.integer(cfg$seed + 6000000L + rep_id * 10000L)
  truth <- generate_truth(seed_truth = seed_base + 1L, cfg = cfg)
  train <- generate_dataset_from_truth(seed_data = seed_base + 2L, truth = truth, n = cfg$n_train, p = cfg$p, q = cfg$q, center_X = cfg$center_X)
  tune <- generate_dataset_from_truth(seed_data = seed_base + 3L, truth = truth, n = cfg$n_tune, p = cfg$p, q = cfg$q, center_X = cfg$center_X)

  roc_gamma <- list()
  roc_omega <- list()
  idx <- 0L
  for (method_spec in method_specs) {
    lambda_grid <- build_merlin_method_lambda_grid(train, cfg, method_spec, section = "2d")
    est_path <- fit_merlin_method_path(train, cfg, method_spec, lambda_grid, mrce_fun)$est_path
    lraw_eval <- evaluate_path_lraw(est_path, tune$X_raw, tune$Y_raw, method = "centered_moments")
    idx <- idx + 1L
    roc_gamma[[idx]] <- roc_points_for_path(est_path, truth, cfg$support_thresh, support_type = "gamma", tuned_k = lraw_eval$k_star)
    roc_omega[[idx]] <- roc_points_for_path(est_path, truth, cfg$support_thresh, support_type = "omega", tuned_k = lraw_eval$k_star)
  }
  roc_gamma <- bind_rows_safe(roc_gamma)
  roc_omega <- bind_rows_safe(roc_omega)
  if (nrow(roc_gamma) > 0) {
    roc_gamma$replication_id <- rep_id
    roc_gamma$support_type <- "gamma"
    roc_gamma$section <- "2d"
  }
  if (nrow(roc_omega) > 0) {
    roc_omega$replication_id <- rep_id
    roc_omega$support_type <- "omega"
    roc_omega$section <- "2d"
  }
  list(roc_gamma = roc_gamma, roc_omega = roc_omega)
}

collect_merlin_section <- function(cfg, method_specs, mrce_fun, section = c("1d", "2d")) {
  section <- match.arg(section)
  main_fun <- if (identical(section, "1d")) run_single_merlin_main_replication_1d else run_single_merlin_main_replication_2d
  roc_fun <- if (identical(section, "1d")) run_single_merlin_roc_replication_1d else run_single_merlin_roc_replication_2d

  main_out <- run_merlin_parallel(seq_len(cfg$R_main), function(r) main_fun(r, cfg, method_specs, mrce_fun), cfg$n_cores)
  metrics_df <- bind_rows_safe(lapply(main_out, `[[`, "metrics_rows"))
  kl_rep_df <- bind_rows_safe(lapply(main_out, `[[`, "kl_rows"))
  tune_scores_df <- bind_rows_safe(lapply(main_out, `[[`, "tune_rows"))
  verification_df <- bind_rows_safe(lapply(main_out, `[[`, "verification_rows"))
  metrics_df$method <- factor(metrics_df$method, levels = merlin_method_levels())
  kl_rep_df$method <- factor(kl_rep_df$method, levels = merlin_method_levels())
  tune_scores_df$method <- factor(tune_scores_df$method, levels = merlin_method_levels())
  verification_df$method <- factor(verification_df$method, levels = merlin_method_levels())

  kl_summaries <- summarize_merlin_kl(kl_rep_df)
  validation_lraw_summary <- summarize_merlin_validation_lraw(metrics_df)
  test_lraw_summary <- summarize_merlin_lraw(metrics_df)
  verification_summary <- summarize_lraw_verification_checks(verification_df)

  roc_out <- run_merlin_parallel(seq_len(cfg$R_roc), function(r) roc_fun(r, cfg, method_specs, mrce_fun), cfg$n_cores)
  roc_gamma_df <- bind_rows_safe(lapply(roc_out, `[[`, "roc_gamma"))
  roc_omega_df <- bind_rows_safe(lapply(roc_out, `[[`, "roc_omega"))
  roc_df <- bind_rows_safe(list(roc_gamma_df, roc_omega_df))
  if (identical(section, "1d")) {
    auc <- summarize_roc_auc_path(roc_df)
    roc_frontier_df <- NULL
  } else {
    auc <- summarize_roc_auc_grid(roc_df)
    roc_frontier_df <- auc$frontier
  }
  auc$summary$method <- factor(auc$summary$method, levels = merlin_method_levels())

  list(
    metrics_df = metrics_df,
    kl_rep_df = kl_rep_df,
    tune_scores_df = tune_scores_df,
    verification_df = verification_df,
    verification_summary = verification_summary,
    validation_lraw_summary = validation_lraw_summary,
    test_lraw_summary = test_lraw_summary,
    kl_summary = kl_summaries$by_j,
    kl_overall_summary = kl_summaries$overall,
    roc_gamma_df = roc_gamma_df,
    roc_omega_df = roc_omega_df,
    roc_df = roc_df,
    roc_frontier_df = roc_frontier_df,
    auc_raw = auc$raw,
    auc_summary = auc$summary
  )
}

write_merlin_section_outputs <- function(section_results, prefix, out_dir) {
  tune_file <- if (identical(prefix, "merlin_2d")) {
    sprintf("%s_tune_grid_scores.csv", prefix)
  } else {
    sprintf("%s_tune_scores.csv", prefix)
  }
  roc_gamma_file <- if (identical(prefix, "merlin_1d")) {
    sprintf("%s_roc_path_points_gamma.csv", prefix)
  } else {
    sprintf("%s_roc_points_gamma.csv", prefix)
  }
  roc_omega_file <- if (identical(prefix, "merlin_1d")) {
    sprintf("%s_roc_path_points_omega.csv", prefix)
  } else {
    sprintf("%s_roc_points_omega.csv", prefix)
  }
  write.csv(section_results$metrics_df, file.path(out_dir, sprintf("%s_final_tuned_metrics_by_replication.csv", prefix)), row.names = FALSE)
  write.csv(section_results$tune_scores_df, file.path(out_dir, tune_file), row.names = FALSE)
  write.csv(section_results$validation_lraw_summary, file.path(out_dir, sprintf("%s_validation_lraw_summary.csv", prefix)), row.names = FALSE)
  write.csv(section_results$test_lraw_summary, file.path(out_dir, sprintf("%s_test_lraw_summary.csv", prefix)), row.names = FALSE)
  write.csv(section_results$verification_df, file.path(out_dir, sprintf("%s_lraw_verification_rows.csv", prefix)), row.names = FALSE)
  write.csv(section_results$verification_summary, file.path(out_dir, sprintf("%s_lraw_verification_summary.csv", prefix)), row.names = FALSE)
  write.csv(section_results$kl_rep_df, file.path(out_dir, sprintf("%s_kl_by_replication_and_j.csv", prefix)), row.names = FALSE)
  write.csv(section_results$kl_summary, file.path(out_dir, sprintf("%s_kl_by_j.csv", prefix)), row.names = FALSE)
  write.csv(section_results$kl_overall_summary, file.path(out_dir, sprintf("%s_kl_overall_summary.csv", prefix)), row.names = FALSE)
  write.csv(section_results$roc_gamma_df, file.path(out_dir, roc_gamma_file), row.names = FALSE)
  write.csv(section_results$roc_omega_df, file.path(out_dir, roc_omega_file), row.names = FALSE)
  write.csv(section_results$auc_summary, file.path(out_dir, sprintf("%s_roc_auc_summary.csv", prefix)), row.names = FALSE)
}

build_merlin_plot_paths <- function(prefix, out_dir, include_heatmaps = FALSE) {
  paths <- list(
    lraw = file.path(out_dir, sprintf("%s_test_lraw_comparison.png", prefix)),
    kl = file.path(out_dir, sprintf("%s_kl_by_coordinate.png", prefix)),
    roc_gamma = file.path(out_dir, sprintf("%s_roc_gamma_overlay.png", prefix)),
    roc_omega = file.path(out_dir, sprintf("%s_roc_omega_overlay.png", prefix)),
    diagnostics = file.path(out_dir, sprintf("%s_runtime_iteration_diagnostics.png", prefix))
  )
  if (isTRUE(include_heatmaps)) {
    paths$heatmaps <- setNames(
      lapply(merlin_method_levels(), function(method_label) {
        file.path(out_dir, sprintf("%s_tune_heatmap_%s.png", prefix, merlin_method_slug(method_label)))
      }),
      sapply(merlin_method_levels(), merlin_method_slug)
    )
  }
  paths
}

write_merlin_section_plots <- function(section_results, prefix, out_dir, include_heatmaps = FALSE) {
  paths <- build_merlin_plot_paths(prefix, out_dir, include_heatmaps)
  section_title <- if (prefix == "merlin_1d") "1D path comparison" else sprintf("%dx%d 2D tuning comparison", section_results$cfg$grid_size, section_results$cfg$grid_size)
  write_merlin_lraw_plot(section_results$metrics_df, paths$lraw, sprintf("%s: final test L_raw", section_title))
  write_merlin_kl_plot(section_results$kl_summary, paths$kl, sprintf("%s: coordinate-wise KL_j", section_title))
  write_merlin_runtime_iteration_plot(section_results$metrics_df, paths$diagnostics, sprintf("%s: runtime and iteration diagnostics", section_title))
  if (prefix == "merlin_1d") {
    write_roc_overlay_plot(section_results$roc_gamma_df, paths$roc_gamma, sprintf("%s: gamma support ROC", section_title))
    write_roc_overlay_plot(section_results$roc_omega_df, paths$roc_omega, sprintf("%s: omega support ROC", section_title))
  } else {
    gamma_frontier <- section_results$roc_frontier_df[section_results$roc_frontier_df$support_type == "gamma", , drop = FALSE]
    omega_frontier <- section_results$roc_frontier_df[section_results$roc_frontier_df$support_type == "omega", , drop = FALSE]
    write_merlin_roc_grid_plot(section_results$roc_gamma_df, gamma_frontier, paths$roc_gamma, sprintf("%s: gamma support ROC", section_title))
    write_merlin_roc_grid_plot(section_results$roc_omega_df, omega_frontier, paths$roc_omega, sprintf("%s: omega support ROC", section_title))
    for (method_label in merlin_method_levels()) {
      key <- merlin_method_slug(method_label)
      write_merlin_heatmap_plot_lraw(
        section_results$tune_scores_df,
        method_label,
        paths$heatmaps[[key]],
        sprintf("%s: %s validation L_raw heatmap", section_title, method_label)
      )
    }
  }
  if (isTRUE(include_heatmaps)) {
    paths$heatmaps <- lapply(paths$heatmaps, basename)
  }
  out <- paths
  for (nm in names(out)) {
    if (identical(nm, "heatmaps")) next
    out[[nm]] <- basename(out[[nm]])
  }
  out
}

cleanup_obsolete_merlin_outputs <- function(out_dir) {
  obsolete <- c(
    "merlin_final_tuned_metrics_by_replication.csv",
    "merlin_cmse_summary.csv",
    "merlin_kl_by_replication_and_j.csv",
    "merlin_kl_by_j.csv",
    "merlin_kl_overall_summary.csv",
    "merlin_roc_path_points_gamma.csv",
    "merlin_roc_path_points_omega.csv",
    "merlin_roc_auc_by_replication.csv",
    "merlin_roc_auc_summary.csv",
    "merlin_1d_tune_scores.csv",
    "merlin_2d_tune_scores.csv",
    "merlin_1d_tune_grid_scores.csv",
    "merlin_2d_tune_grid_scores.csv",
    "merlin_1d_roc_points_gamma.csv",
    "merlin_1d_roc_points_omega.csv",
    "merlin_1d_roc_path_points_gamma.csv",
    "merlin_1d_roc_path_points_omega.csv",
    "merlin_2d_roc_points_gamma.csv",
    "merlin_2d_roc_points_omega.csv",
    "merlin_1d_final_tuned_metrics_by_replication.csv",
    "merlin_2d_final_tuned_metrics_by_replication.csv",
    "merlin_1d_cmse_summary.csv",
    "merlin_2d_cmse_summary.csv",
    "merlin_1d_simple_mse_summary.csv",
    "merlin_2d_simple_mse_summary.csv",
    "merlin_1d_kl_by_replication_and_j.csv",
    "merlin_2d_kl_by_replication_and_j.csv",
    "merlin_1d_kl_by_j.csv",
    "merlin_2d_kl_by_j.csv",
    "merlin_1d_kl_overall_summary.csv",
    "merlin_2d_kl_overall_summary.csv",
    "merlin_1d_roc_auc_summary.csv",
    "merlin_2d_roc_auc_summary.csv",
    "merlin_1d_cmse_comparison.png",
    "merlin_2d_cmse_comparison.png",
    "merlin_1d_simple_mse_comparison.png",
    "merlin_2d_simple_mse_comparison.png",
    "merlin_1d_kl_by_coordinate.png",
    "merlin_2d_kl_by_coordinate.png",
    "merlin_1d_roc_gamma_overlay.png",
    "merlin_1d_roc_omega_overlay.png",
    "merlin_2d_roc_gamma_overlay.png",
    "merlin_2d_roc_omega_overlay.png",
    "merlin_1d_runtime_iteration_diagnostics.png",
    "merlin_2d_runtime_iteration_diagnostics.png",
    "merlin_2d_tune_heatmap_mrce.png",
    "merlin_2d_tune_heatmap_scr_pg.png",
    "merlin_cmse_comparison.png",
    "merlin_kl_by_coordinate.png",
    "merlin_roc_gamma_overlay.png",
    "merlin_roc_omega_overlay.png",
    "merlin_runtime_iteration_diagnostics.png"
  )
  paths <- file.path(out_dir, obsolete)
  unlink(paths[file.exists(paths)])
  unlink(Sys.glob(file.path(out_dir, "merlin_2d_tune_heatmap_*.png")))
  invisible(NULL)
}

run_merlin_benchmark <- function() {
  cfg <- build_merlin_config()
  method_specs <- build_merlin_method_specs(cfg)
  mrce_fun <- load_mrce_fun()
  cleanup_obsolete_merlin_outputs(OUTPUT_DIR)

  public_cfg <- cfg
  public_cfg[c(
    "scr_pg_solver_tol",
    "scr_pg_min_iter",
    "scr_pg_outer_maxit",
    "scr_pg_omega_maxit",
    "scr_pg_omega_tol",
    "scr_pg_new_solver_tol",
    "scr_pg_new_min_iter",
    "scr_pg_new_outer_maxit",
    "scr_pg_new_omega_maxit",
    "scr_pg_new_omega_tol"
  )] <- NULL

  config_df <- build_parameter_catalog(list(
    merlin = public_cfg,
    solver = list(
      scr_pn_solver_tol = cfg$scr_pn_solver_tol,
      scr_pn_min_iter = cfg$scr_pn_min_iter,
      scr_pn_outer_maxit = cfg$scr_pn_outer_maxit,
      scr_pn_sub_maxit = cfg$scr_pn_sub_maxit,
      scr_pn_omega_maxit = cfg$scr_pn_omega_maxit,
      scr_pn_omega_tol = cfg$scr_pn_omega_tol,
      scr_pn_final_full_enabled = cfg$scr_pn_final_full_enabled,
      final_omega_refine_enabled = cfg$final_omega_refine_enabled,
      final_omega_refine_mode = cfg$final_omega_refine_mode,
      final_omega_refine_maxit = cfg$final_omega_refine_maxit,
      final_omega_refine_tol = cfg$final_omega_refine_tol
    )
  ))

  cat("=== Merlin Configuration ===\n")
  print(cfg)
  cat("=== Merlin Method Configurations ===\n")
  print(lapply(method_specs, function(spec) {
    list(
      label = spec$label,
      family = spec$family,
      algorithm = if (!is.null(spec$algorithm)) spec$algorithm else "mrce",
      outer_pg_tol = if (!is.null(spec$solver_cfg$outer_pg$tol_PG_sub)) spec$solver_cfg$outer_pg$tol_PG_sub else NA_real_,
      outer_pg_min_iter = if (!is.null(spec$solver_cfg$outer_pg$min_iter)) spec$solver_cfg$outer_pg$min_iter else NA_real_,
      outer_pg_max_iter = if (!is.null(spec$solver_cfg$outer_pg$max_iter)) spec$solver_cfg$outer_pg$max_iter else NA_real_,
      omega_pg_max_iter = if (!is.null(spec$solver_cfg$omega_prox_admm_pg$max_iter)) spec$solver_cfg$omega_prox_admm_pg$max_iter else NA_real_,
      omega_pg_tol = if (!is.null(spec$solver_cfg$omega_prox_admm_pg$tol_Omega_ADMM)) spec$solver_cfg$omega_prox_admm_pg$tol_Omega_ADMM else NA_real_,
      outer_pn_tol = if (!is.null(spec$solver_cfg$outer_pn$tol_PN_sub)) spec$solver_cfg$outer_pn$tol_PN_sub else NA_real_,
      outer_pn_min_iter = if (!is.null(spec$solver_cfg$outer_pn$min_iter)) spec$solver_cfg$outer_pn$min_iter else NA_real_,
      outer_pn_max_iter = if (!is.null(spec$solver_cfg$outer_pn$max_iter)) spec$solver_cfg$outer_pn$max_iter else NA_real_,
      pn_sub_max_iter = if (!is.null(spec$solver_cfg$pn_subproblem_admm$max_iter)) spec$solver_cfg$pn_subproblem_admm$max_iter else NA_real_,
      omega_pn_max_iter = if (!is.null(spec$solver_cfg$omega_prox_admm_pn$max_iter)) spec$solver_cfg$omega_prox_admm_pn$max_iter else NA_real_,
      omega_pn_tol = if (!is.null(spec$solver_cfg$omega_prox_admm_pn$tol_Omega_ADMM)) spec$solver_cfg$omega_prox_admm_pn$tol_Omega_ADMM else NA_real_
    )
  }))
  flush.console()

  section_1d <- collect_merlin_section(cfg, method_specs, mrce_fun, section = "1d")
  write_merlin_section_outputs(section_1d, "merlin_1d", OUTPUT_DIR)
  section_1d$plot_paths <- write_merlin_section_plots(section_1d, "merlin_1d", OUTPUT_DIR, include_heatmaps = FALSE)

  section_2d <- collect_merlin_section(cfg, method_specs, mrce_fun, section = "2d")
  write_merlin_section_outputs(section_2d, "merlin_2d", OUTPUT_DIR)
  section_2d$plot_paths <- write_merlin_section_plots(section_2d, "merlin_2d", OUTPUT_DIR, include_heatmaps = TRUE)

  write.csv(config_df, file.path(OUTPUT_DIR, "merlin_config_snapshot.csv"), row.names = FALSE)

  section_results <- list(
    c(section_1d, list(cfg = cfg)),
    c(section_2d, list(cfg = cfg))
  )
  names(section_results) <- c(
    "1D path comparison",
    sprintf("%dx%d 2D tuning comparison", cfg$grid_size, cfg$grid_size)
  )
  write_merlin_html_report(cfg, config_df, section_results, file.path(OUTPUT_DIR, "merlin_report.html"))

  cat("\nMerlin outputs written to:\n")
  cat(sprintf("  %s\n", OUTPUT_DIR))
  flush.console()

  invisible(list(
    config = cfg,
    section_1d = section_1d,
    section_2d = section_2d
  ))
}

if (as.logical(get_env_numeric("MERLIN_AUTO_RUN", 1L, integer = TRUE) > 0)) {
  run_merlin_benchmark()
}
