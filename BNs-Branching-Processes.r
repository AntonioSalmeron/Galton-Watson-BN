# ==============================================================================
# Section 5: Complete experimentation
# Requirements: rjags, coda, outbreaks (and JAGS installed in the system)
# ==============================================================================

pkgs <- c("rjags", "coda", "outbreaks")
for (p in pkgs) {
  if (!require(p, character.only = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}

set.seed(2026)

# FALSE for the experiments in the paper (100 MC replications)
# TRUE for a fast test
QUICK_RUN <- FALSE
N_REP_STAT <- if (QUICK_RUN) 20 else 200
N_REP_EVOL <- if (QUICK_RUN) 10 else 100
N_ADAPT    <- if (QUICK_RUN) 1000 else 2000
N_BURN     <- if (QUICK_RUN) 1500 else 3000
N_ITER     <- if (QUICK_RUN) 2500 else 5000
N_CHAINS   <- 3

# ==============================================================================
# Utilities: Simulation, predictive metrics and JAGS models
# ==============================================================================

# Exact CRPS exacto for predicted empirical sample x and observation y
crps_sample <- function(x, y) {
  x <- sort(as.numeric(x))
  S <- length(x)
  mean(abs(x - y)) - sum((2 * seq_len(S) - S - 1) * x) / (S^2)
}

# Simulation of a GW Poisson process with con trajectory lambda_vec ans possible immigration
sim_gw_poisson <- function(z0, lambda_vec, immig_vec = NULL) {
  n <- length(lambda_vec)
  if (is.null(immig_vec)) immig_vec <- rep(0, n)
  Z <- integer(n + 1)
  Z[1] <- z0
  for (j in 1:n) {
    Z[j + 1] <- rpois(1, Z[j] * lambda_vec[j]) + immig_vec[j]
  }
  Z
}

# Sequential plug-in estimator 
fit_plugin_evolving <- function(Z, kappa = 2, alpha0 = 1, beta0 = 1) {
  n <- length(Z) - 1
  a_post <- numeric(n)
  b_post <- numeric(n)
  lam_hat <- numeric(n)
  lo <- numeric(n)
  hi <- numeric(n)

  # j = 1: exact conjugate posterior
  a_post[1] <- alpha0 + Z[2]
  b_post[1] <- beta0 + Z[1]
  lam_hat[1] <- a_post[1] / b_post[1]
  lo[1] <- qgamma(0.025, a_post[1], b_post[1])
  hi[1] <- qgamma(0.975, a_post[1], b_post[1])

  if (n >= 2) {
    for (j in 2:n) {
      a_post[j] <- Z[j + 1] + kappa * lam_hat[j - 1]
      b_post[j] <- Z[j] + kappa
      lam_hat[j] <- a_post[j] / b_post[j]
      lo[j] <- qgamma(0.025, a_post[j], b_post[j])
      hi[j] <- qgamma(0.975, a_post[j], b_post[j])
    }
  }
  list(mean = lam_hat, lo = lo, hi = hi, alpha = a_post, beta = b_post)
}

# --- JAGS models ---

# JAGS model A: DBN with perfect observation (kappa fuxed or hierarchical)
jags_dbn_perfect_fixed <- "
model {
  lambda[1] ~ dgamma(alpha1, beta1)
  for (j in 2:n) {
    lambda[j] ~ dgamma(kappa * lambda[j-1] + 1e-6, kappa)
  }
  for (j in 1:n) {
    Z[j+1] ~ dpois(Z[j] * lambda[j] + 1e-9)
  }
}
"

jags_dbn_perfect_hier <- "
model {
  kappa ~ dgamma(a_k, b_k)
  lambda[1] ~ dgamma(alpha1, beta1)
  for (j in 2:n) {
    lambda[j] ~ dgamma(kappa * lambda[j-1] + 1e-6, kappa)
  }
  for (j in 1:n) {
    Z[j+1] ~ dpois(Z[j] * lambda[j] + 1e-9)
  }
}
"

# JAGS model B: DBN with infrareporting (Sectionn 4.3, Poisson thinning exact)
jags_dbn_underreporting <- "
model {
  mu0   ~ dgamma(a0, b0)
  rho   ~ dbeta(a_rho, b_rho)
  kappa ~ dgamma(a_k, b_k)

  Y[1] ~ dpois(rho * mu0)
  U[1] ~ dpois((1 - rho) * mu0)
  Z[1] <- Y[1] + U[1]

  lambda[1] ~ dgamma(alpha1, beta1)
  for (j in 2:n) {
    lambda[j] ~ dgamma(kappa * lambda[j-1] + 1e-6, kappa)
  }

  for (j in 1:n) {
    eta[j] <- Z[j] * lambda[j] + 1e-9
    Y[j+1] ~ dpois(rho * eta[j])
    U[j+1] ~ dpois((1 - rho) * eta[j])
    Z[j+1] <- Y[j+1] + U[j+1]
    active[j+1] <- step(Z[j+1] - 0.5)
  }

  total_Z <- sum(Z[1:(n+1)])
  total_U <- sum(U[1:(n+1)])
}
"

# Fitting DBN in JAGS
run_jags_perfect <- function(Z, kappa = NULL, alpha1 = 1, beta1 = 1,
                             a_k = 2, b_k = 0.5, quiet = TRUE) {
  n <- length(Z) - 1
  if (is.null(kappa)) {
    mod_str <- jags_dbn_perfect_hier
    data_list <- list(Z = Z, n = n, alpha1 = alpha1, beta1 = beta1,
                      a_k = a_k, b_k = b_k)
    params <- c("lambda", "kappa")
  } else {
    mod_str <- jags_dbn_perfect_fixed
    data_list <- list(Z = Z, n = n, kappa = kappa,
                      alpha1 = alpha1, beta1 = beta1)
    params <- c("lambda")
  }
  t0 <- proc.time()[3]
  jm <- jags.model(textConnection(mod_str), data = data_list,
                   n.chains = N_CHAINS, n.adapt = N_ADAPT, quiet = quiet)
  update(jm, N_BURN, progress.bar = "none")
  samps <- coda.samples(jm, variable.names = params, n.iter = N_ITER,
                        progress.bar = "none")
  elapsed_ms <- (proc.time()[3] - t0) * 1000
  mat <- as.matrix(samps)
  lam_cols <- paste0("lambda[", 1:n, "]")
  lam_mat <- mat[, lam_cols, drop = FALSE]
  list(
    mean = colMeans(lam_mat),
    lo = apply(lam_mat, 2, quantile, probs = 0.025),
    hi = apply(lam_mat, 2, quantile, probs = 0.975),
    samples = samps,
    mat = mat,
    time_ms = elapsed_ms
  )
}

# Fitting DBN with infrareporting in JAGS (Section 4.3)
run_jags_underreporting <- function(Y, a_rho, b_rho, a0 = 1, b0 = 0.1,
                                    alpha1 = 1, beta1 = 1, a_k = 2, b_k = 0.5,
                                    quiet = TRUE) {
  n <- length(Y) - 1
  rho_init <- a_rho / (a_rho + b_rho)
  Y_fill <- ifelse(is.na(Y), max(1, round(mean(Y, na.rm = TRUE))), Y)
  U_init <- pmax(1, round(Y_fill * (1 - rho_init) / rho_init))

  data_list <- list(
    Y = Y, n = n, a0 = a0, b0 = b0,
    a_rho = a_rho, b_rho = b_rho,
    alpha1 = alpha1, beta1 = beta1,
    a_k = a_k, b_k = b_k
  )
  inits_fn <- function() {
    list(
      mu0 = max(1, Y_fill[1] / rho_init),
      rho = min(0.95, max(0.05, rho_init + rnorm(1, 0, 0.03))),
      kappa = rgamma(1, a_k, b_k),
      lambda = rep(1.0, n),
      U = U_init
    )
  }

  t0 <- proc.time()[3]
  jm <- jags.model(textConnection(jags_dbn_underreporting), data = data_list,
                   inits = inits_fn, n.chains = N_CHAINS,
                   n.adapt = N_ADAPT, quiet = quiet)
  update(jm, N_BURN, progress.bar = "none")
  params <- c("lambda", "Z", "rho", "kappa", "active", "total_Z", "total_U")
  samps <- coda.samples(jm, variable.names = params, n.iter = N_ITER,
                        progress.bar = "none")
  elapsed_ms <- (proc.time()[3] - t0) * 1000
  mat <- as.matrix(samps)

  lam_mat <- mat[, paste0("lambda[", 1:n, "]"), drop = FALSE]
  z_mat   <- mat[, paste0("Z[", 1:(n + 1), "]"), drop = FALSE]
  act_mat <- mat[, paste0("active[", 2:(n + 1), "]"), drop = FALSE]

  # Basic MCMC diagnosis (Rhat and ESS for lambda amd rho)
  rhat_lam <- gelman.diag(samps[, paste0("lambda[", 1:n, "]")],
                          multivariate = FALSE)$psrf[, 1]
  ess_lam  <- effectiveSize(samps[, paste0("lambda[", 1:n, "]")])

  list(
    lam_mean = colMeans(lam_mat),
    lam_lo   = apply(lam_mat, 2, quantile, 0.025),
    lam_hi   = apply(lam_mat, 2, quantile, 0.975),
    Z_mean   = colMeans(z_mat),
    Z_lo     = apply(z_mat, 2, quantile, 0.025),
    Z_hi     = apply(z_mat, 2, quantile, 0.975),
    rho_mean = mean(mat[, "rho"]),
    rho_ci   = quantile(mat[, "rho"], c(0.025, 0.975)),
    kappa_mean = mean(mat[, "kappa"]),
    total_Z_mean = mean(mat[, "total_Z"]),
    total_Z_ci   = quantile(mat[, "total_Z"], c(0.025, 0.975)),
    p_active = colMeans(act_mat),
    max_rhat = max(rhat_lam, na.rm = TRUE),
    min_ess  = min(ess_lam, na.rm = TRUE),
    time_ms  = elapsed_ms,
    mat      = mat,
    samples  = samps
  )
}

# ==============================================================================
# BLOQUE 5.1A: STATIONARY BENCHMARK  (MLE vs MENDOZA & GUTIÉRREZ-PEÑA vs BN-GW)
# ==============================================================================
cat("\n=== EJECUTANDO BLOQUE 5.1A: BENCHMARK ESTACIONARIO ===\n")

stat_lambdas <- c(Subcritical = 0.8, Critical = 1.0, Supercritical = 1.3)
n_stat <- 15
z0_stat <- 5
res_51a <- list()

for (sc_name in names(stat_lambdas)) {
  lam_true <- stat_lambdas[sc_name]
  methods <- c("MLE (Lotka-Nagaev)", "Mendoza-GP (Jeffreys)", "BN-GW Gamma(1,1)")
  acc <- lapply(methods, function(m) data.frame(err2 = numeric(), ae = numeric(),
                                                cov = numeric(), wid = numeric()))
  names(acc) <- methods

  for (r in 1:N_REP_STAT) {
    Z <- sim_gw_poisson(z0_stat, rep(lam_true, n_stat))
    S_num <- sum(Z[-1])
    S_den <- sum(Z[-(n_stat + 1)])

    # 1. MLE (Lotka-Nagaev) + IC asintótico normal
    mle <- S_num / S_den
    se  <- sqrt(mle / S_den)
    ci_mle <- c(max(0, mle - 1.96 * se), mle + 1.96 * se)

    # 2. Mendoza & Gutiérrez-Peña (2000): Prior Jeffreys Gamma(0.5, 0)
    a_mgp <- S_num + 0.5; b_mgp <- S_den
    est_mgp <- a_mgp / b_mgp
    ci_mgp <- qgamma(c(0.025, 0.975), a_mgp, b_mgp)

    # 3. BN-GW Sección 3: Prior débilmente informativa Gamma(1, 1)
    a_bn <- S_num + 1; b_bn <- S_den + 1
    est_bn <- a_bn / b_bn
    ci_bn <- qgamma(c(0.025, 0.975), a_bn, b_bn)

    ests <- list(c(mle, ci_mle), c(est_mgp, ci_mgp), c(est_bn, ci_bn))
    for (k in seq_along(methods)) {
      v <- ests[[k]]
      acc[[k]] <- rbind(acc[[k]], data.frame(
        err2 = (v[1] - lam_true)^2,
        ae   = abs(v[1] - lam_true),
        cov  = as.numeric(lam_true >= v[2] & lam_true <= v[3]),
        wid  = v[3] - v[2]
      ))
    }
  }

  for (m in methods) {
    df <- acc[[m]]
    res_51a[[length(res_51a) + 1]] <- data.frame(
      Scenario = sc_name, Lambda = lam_true, Method = m,
      RMSE = round(sqrt(mean(df$err2)), 4),
      MAE  = round(mean(df$ae), 4),
      Cov95 = round(100 * mean(df$cov), 1),
      Width95 = round(mean(df$wid), 4)
    )
  }
}
table_51a <- do.call(rbind, res_51a)
print(table_51a, row.names = FALSE)

# ==============================================================================
# BLOQUE 5.1B: EVOLVING BENCHMARK  (MLE vs PLUG-IN vs MCMC COMPLETO)
# ==============================================================================
cat("\n=== EJECUTANDO BLOQUE 5.1B: BENCHMARK EVOLUTIVO ===\n")

n_evol <- 25
z0_evol <- 10
scenarios_evol <- list(
  RegimeShift = list(
    lam = c(rep(1.45, 10), rep(0.75, 15)),
    imm = rep(0, n_evol)
  ),
  SmoothDrift = list(
    lam = 1.05 + 0.40 * cos(pi * (1:n_evol) / n_evol),
    imm = rep(0, n_evol)
  ),
  ImmigShock = list(
    lam = rep(0.88, n_evol),
    imm = replace(rep(0, n_evol), 12, 25) # Choque exógeno en generación 12
  )
)

res_51b <- list()
for (sc_name in names(scenarios_evol)) {
  lam_true <- scenarios_evol[[sc_name]]$lam
  imm_true <- scenarios_evol[[sc_name]]$imm
  m_names <- c("MLE instant", "MLE window(w=3)",
               "Plug-in (k=2)", "Plug-in (k=5)",
               "MCMC full (k=2)", "MCMC full (k hier)")
  store <- lapply(m_names, function(x) data.frame())
  names(store) <- m_names

  for (r in 1:N_REP_EVOL) {
    # Regenerar si se extingue antes de la gen 5 para evaluar seguimiento dinámico
    repeat {
      Z <- sim_gw_poisson(z0_evol, lam_true, imm_true)
      if (Z[6] > 0) break
    }
    eval_idx <- which(Z[1:n_evol] > 0) # Evaluar donde hay población activa

    # 1. MLE instantáneo Z_j / Z_{j-1}
    t0 <- proc.time()[3]
    mle_i <- ifelse(Z[1:n_evol] > 0, Z[2:(n_evol + 1)] / Z[1:n_evol], NA)
    se_i  <- ifelse(Z[1:n_evol] > 0, sqrt(pmax(mle_i, 0) / Z[1:n_evol]), NA)
    lo_i  <- pmax(0, mle_i - 1.96 * se_i); hi_i <- mle_i + 1.96 * se_i
    t_mlei <- (proc.time()[3] - t0) * 1000

    # 2. MLE ventana deslizante w = 3
    t0 <- proc.time()[3]
    mle_w <- lo_w <- hi_w <- numeric(n_evol)
    for (j in 1:n_evol) {
      idx <- max(1, j - 2):j
      num <- sum(Z[idx + 1]); den <- sum(Z[idx])
      mle_w[j] <- if (den > 0) num / den else 0
      se <- if (den > 0) sqrt(mle_w[j] / den) else 0
      lo_w[j] <- max(0, mle_w[j] - 1.96 * se); hi_w[j] <- mle_w[j] + 1.96 * se
    }
    t_mlew <- (proc.time()[3] - t0) * 1000

    # 3 & 4. Plug-in secuencial (kappa = 2 y kappa = 5)
    t0 <- proc.time()[3]; p2 <- fit_plugin_evolving(Z, kappa = 2)
    t_p2 <- (proc.time()[3] - t0) * 1000
    t0 <- proc.time()[3]; p5 <- fit_plugin_evolving(Z, kappa = 5)
    t_p5 <- (proc.time()[3] - t0) * 1000

    # 5 & 6. MCMC completo (kappa = 2 fijo y kappa jerárquico)
    m2 <- run_jags_perfect(Z, kappa = 2)
    mh <- run_jags_perfect(Z, kappa = NULL)

    fits <- list(
      list(mean = mle_i, lo = lo_i, hi = hi_i, t = t_mlei),
      list(mean = mle_w, lo = lo_w, hi = hi_w, t = t_mlew),
      list(mean = p2$mean, lo = p2$lo, hi = p2$hi, t = t_p2),
      list(mean = p5$mean, lo = p5$lo, hi = p5$hi, t = t_p5),
      list(mean = m2$mean, lo = m2$lo, hi = m2$hi, t = m2$time_ms),
      list(mean = mh$mean, lo = mh$lo, hi = mh$hi, t = mh$time_ms)
    )

    for (k in seq_along(m_names)) {
      f <- fits[[k]]
      e <- f$mean[eval_idx] - lam_true[eval_idx]
      cov <- mean(lam_true[eval_idx] >= f$lo[eval_idx] &
                  lam_true[eval_idx] <= f$hi[eval_idx], na.rm = TRUE)
      wid <- mean(f$hi[eval_idx] - f$lo[eval_idx], na.rm = TRUE)
      store[[k]] <- rbind(store[[k]], data.frame(
        rmse = sqrt(mean(e^2, na.rm = TRUE)),
        mae  = mean(abs(e), na.rm = TRUE),
        cov  = cov, wid = wid, time_ms = f$t
      ))
    }
  }

  for (m in m_names) {
    df <- store[[m]]
    res_51b[[length(res_51b) + 1]] <- data.frame(
      Scenario = sc_name, Method = m,
      RMSE = round(mean(df$rmse), 4),
      MAE  = round(mean(df$mae), 4),
      Cov95 = round(100 * mean(df$cov), 1),
      Width95 = round(mean(df$wid), 4),
      Time_ms = round(mean(df$time_ms), 1)
    )
  }
}
table_51b <- do.call(rbind, res_51b)
print(table_51b, row.names = FALSE)

# ==============================================================================
# BLOQUE 5.2: EXPERIMENTO EN JAGS DE LA SECCIÓN 4.3 (INFRARREGISTRO Y THINNING)
# ==============================================================================
cat("\n=== EJECUTANDO BLOQUE 5.2: INFRARREGISTRO Y PERSISTENCIA SILENCIOSA ===\n")

set.seed(1234)
n_ur <- 20
lam_ur_true <- c(rep(1.42, 8), seq(1.30, 0.70, length.out = 5), rep(0.68, 7))
Z_ur_true <- sim_gw_poisson(z0 = 8, lam_ur_true)

ur_configs <- list(
  Moderate_rho07 = list(rho = 0.70, a_inf = 14, b_inf = 6),
  Severe_rho04   = list(rho = 0.40, a_inf = 8,  b_inf = 12)
)

res_52 <- list()
for (cfg_name in names(ur_configs)) {
  cfg <- ur_configs[[cfg_name]]
  Y_obs <- rbinom(length(Z_ur_true), size = Z_ur_true, prob = cfg$rho)

  # A) Modelo Naïve (ignora subregistro; usa Y_obs como si fuera Z)
  fit_naive <- run_jags_perfect(Y_obs, kappa = NULL)

  # B) DBN Infrarregistro con prior no informativa Beta(1,1)
  fit_uninf <- run_jags_underreporting(Y_obs, a_rho = 1, b_rho = 1)

  # C) DBN Infrarregistro con prior calibrada por auditoría
  fit_inf   <- run_jags_underreporting(Y_obs, a_rho = cfg$a_inf, b_rho = cfg$b_inf)

  # Métricas
  mk_row <- function(label, lam_m, lam_l, lam_h, z_m, z_l, z_h, rho_est, rhat, ess) {
    data.frame(
      Setting = cfg_name, Model = label,
      RMSE_lam = round(sqrt(mean((lam_m - lam_ur_true)^2)), 4),
      Cov_lam  = round(100 * mean(lam_ur_true >= lam_l & lam_ur_true <= lam_h), 1),
      RMSE_Z   = round(sqrt(mean((z_m - Z_ur_true)^2)), 2),
      Cov_Z    = round(100 * mean(Z_ur_true >= z_l & Z_ur_true <= z_h), 1),
      TotZ_ErrPct = round(100 * (sum(z_m) - sum(Z_ur_true)) / sum(Z_ur_true), 1),
      Rho_hat  = round(rho_est, 3),
      Max_Rhat = round(rhat, 3),
      Min_ESS  = round(ess, 0)
    )
  }

  res_52[[length(res_52) + 1]] <- mk_row(
    "Naive (rho=1)", fit_naive$mean, fit_naive$lo, fit_naive$hi,
    Y_obs, Y_obs, Y_obs, 1.0, NA, NA
  )
  res_52[[length(res_52) + 1]] <- mk_row(
    "DBN-UR Beta(1,1)", fit_uninf$lam_mean, fit_uninf$lam_lo, fit_uninf$lam_hi,
    fit_uninf$Z_mean, fit_uninf$Z_lo, fit_uninf$Z_hi,
    fit_uninf$rho_mean, fit_uninf$max_rhat, fit_uninf$min_ess
  )
  res_52[[length(res_52) + 1]] <- mk_row(
    "DBN-UR Audit Prior", fit_inf$lam_mean, fit_inf$lam_lo, fit_inf$lam_hi,
    fit_inf$Z_mean, fit_inf$Z_lo, fit_inf$Z_hi,
    fit_inf$rho_mean, fit_inf$max_rhat, fit_inf$min_ess
  )
}
table_52 <- do.call(rbind, res_52)
print(table_52, row.names = FALSE)

# Prueba específica de persistencia silenciosa (Y_m = 0 con Z_m > 0) y datos perdidos (NA)
cat("\n--- Prueba de datos perdidos (NA) y persistencia silenciosa ---\n")
Y_miss <- rbinom(length(Z_ur_true), size = Z_ur_true, prob = 0.40)
Y_miss[c(7, 13)] <- NA # Dos generaciones sin reporte
# Forzar un reporte cero en una generación tardía con casos latentes > 0 si existe
idx_zero <- tail(which(Z_ur_true > 0), 2)[1]
Y_miss[idx_zero] <- 0

fit_miss <- run_jags_underreporting(Y_miss, a_rho = 8, b_rho = 12)
cat(sprintf("Gen 6 (NA): Z_true=%d, Z_hat=%.1f [IC 95%%: %.0f, %.0f]\n",
            Z_ur_true[7], fit_miss$Z_mean[7], fit_miss$Z_lo[7], fit_miss$Z_hi[7]))
cat(sprintf("Gen 12 (NA): Z_true=%d, Z_hat=%.1f [IC 95%%: %.0f, %.0f]\n",
            Z_ur_true[13], fit_miss$Z_mean[13], fit_miss$Z_lo[13], fit_miss$Z_hi[13]))
cat(sprintf("Gen %d (Y=0, Z_true=%d): P(Z > 0 | Y) = %.3f, Z_hat=%.1f [%.0f, %.0f]\n",
            idx_zero - 1, Z_ur_true[idx_zero],
            fit_miss$p_active[idx_zero - 1],
            fit_miss$Z_mean[idx_zero], fit_miss$Z_lo[idx_zero], fit_miss$Z_hi[idx_zero]))

# ==============================================================================
# BLOQUE 5.3: REANÁLISIS DEL BROTE DE ÉBOLA (M1, M2, M3 Y M4 + SENSIBILIDAD)
# ==============================================================================
cat("\n=== EJECUTANDO BLOQUE 5.3: REANÁLISIS DE ÉBOLA (M1–M4) ===\n")

# FALSE = use 'ebola_sim'
# TRUE  = use real historical data from Sierra Leona 2014 ('ebola_sierraleone_2014')
USE_REAL_SIERRALEONE <- TRUE

if (USE_REAL_SIERRALEONE) {
  data("ebola_sierraleone_2014")
  fechas <- ebola_sierraleone_2014$date_of_onset
  dataset_label <- "Sierra Leone 2014-2015 (Real WHO/MoH)"
} else {
  data("ebola_sim")
  fechas <- ebola_sim$linelist$date_of_onset
  dataset_label <- "ebola_sim (RECON Benchmark)"
}
fechas <- fechas[!is.na(fechas)]
dias_inicio <- as.numeric(fechas - min(fechas))
generacion_id <- floor(dias_inicio / 14) + 1
Y_ebola_raw <- as.numeric(table(factor(generacion_id, levels = 1:max(generacion_id))))

# Recortar última generación si tiene < 14 días completos 
dias_ultima_gen <- (max(dias_inicio) + 1) %% 14
if (dias_ultima_gen != 0 && dias_ultima_gen < 14) {
  Y_ebola <- Y_ebola_raw[-length(Y_ebola_raw)]
  cat(sprintf("Dataset: %s | Recortada última gen incompleta (%d/14 días). N_gen = %d\n",
              dataset_label, dias_ultima_gen, length(Y_ebola)))
} else {
  Y_ebola <- Y_ebola_raw
  cat(sprintf("Dataset: %s | N_gen = %d\n", dataset_label, length(Y_ebola)))
}

n_eb <- length(Y_ebola) - 1

# --- M1: Modelo Estático Conjugado (Sección 3) ---
a_m1 <- 1 + cumsum(Y_ebola[-1])
b_m1 <- 1 + cumsum(Y_ebola[-(n_eb + 1)])
lam_m1 <- a_m1 / b_m1
lo_m1  <- qgamma(0.025, a_m1, b_m1)
hi_m1  <- qgamma(0.975, a_m1, b_m1)

# --- M2: Modelo Evolutivo Plug-in (Sección 4.2, kappa = 2) ---
fit_m2 <- fit_plugin_evolving(Y_ebola, kappa = 2, alpha0 = 1, beta0 = 1)

# --- M3: Modelo Evolutivo MCMC Completo (Sección 4.1, kappa jerárquico) ---
fit_m3 <- run_jags_perfect(Y_ebola, kappa = NULL, a_k = 2, b_k = 0.5)

# --- M4: Modelo Acoplado con Infrarregistro (Sección 4.3) + Análisis de Sensibilidad ---
rho_priors <- list(
  Severe_rho04   = c(a = 8,  b = 12), # Media 0.40
  Central_rho06  = c(a = 12, b = 8),  # Media 0.60 (escenario principal)
  HighSurv_rho08 = c(a = 16, b = 4)   # Media 0.80
)

fits_m4 <- list()
sens_rows <- list()
for (nm in names(rho_priors)) {
  pr <- rho_priors[[nm]]
  f4 <- run_jags_underreporting(Y_ebola, a_rho = pr["a"], b_rho = pr["b"],
                                a0 = 1, b0 = 0.05, a_k = 2, b_k = 0.5)
  fits_m4[[nm]] <- f4

  # Generación de control: primera j tras el pico con P(lambda_j < 1 | datos) > 0.95
  lam_samps <- f4$mat[, paste0("lambda[", 1:n_eb, "]")]
  p_below1  <- colMeans(lam_samps < 1)
  peak_gen  <- which.max(f4$lam_mean)
  ctrl_cand <- which(p_below1 > 0.95 & seq_len(n_eb) > peak_gen)
  ctrl_gen  <- if (length(ctrl_cand) > 0) ctrl_cand[1] else NA

  sens_rows[[nm]] <- data.frame(
    Prior_Rho = nm,
    Rho_Post = sprintf("%.2f [%.2f, %.2f]", f4$rho_mean, f4$rho_ci[1], f4$rho_ci[2]),
    Peak_Lambda = sprintf("%.2f (gen %d)", max(f4$lam_mean), peak_gen),
    Control_Gen = ctrl_gen,
    Obs_Cases = sum(Y_ebola),
    Est_True_Cases = sprintf("%.0f [%.0f, %.0f]",
                             f4$total_Z_mean, f4$total_Z_ci[1], f4$total_Z_ci[2]),
    Max_Rhat = round(f4$max_rhat, 3)
  )
}
cat("\n--- ANÁLISIS DE SENSIBILIDAD DE M4 (ÉBOLA) ---\n")
print(do.call(rbind, sens_rows), row.names = FALSE)

# --- Evaluación Predictiva Fuera de Muestra (One-Step-Ahead: k = 3 .. n_eb-1) ---
cat("\n--- EVALUACIÓN PREDICTIVA ONE-STEP-AHEAD (M1 vs M2 vs M3 vs M4) ---\n")
eval_steps <- 3:(n_eb - 1)
pred_metrics <- list(M1 = data.frame(), M2 = data.frame(),
                     M3 = data.frame(), M4 = data.frame())
S_mc <- 2000

for (k in eval_steps) {
  y_sub <- Y_ebola[1:(k + 1)] # Z_0 .. Z_k
  y_next <- Y_ebola[k + 2]    # Observación objetivo Z_{k+1}

  # M1: predictiva exacta Binomial Negativa
  ak <- 1 + sum(y_sub[-1]); bk <- 1 + sum(y_sub[-(k + 1)])
  p_nb <- bk / (bk + y_sub[k + 1])
  y_sim_m1 <- rnbinom(S_mc, size = ak, prob = p_nb)
  ls_m1 <- dnbinom(y_next, size = ak, prob = p_nb, log = TRUE)

  # M2: predictiva plug-in (kappa = 2)
  p2_k <- fit_plugin_evolving(y_sub, kappa = 2)
  lam_k <- rgamma(S_mc, p2_k$alpha[k], p2_k$beta[k])
  lam_next <- rgamma(S_mc, 2 * lam_k + 1e-6, 2)
  y_sim_m2 <- rpois(S_mc, y_sub[k + 1] * lam_next)
  ls_m2 <- log(mean(dpois(y_next, y_sub[k + 1] * lam_next)) + 1e-300)

  # M3: predictiva MCMC completo (ajustado solo hasta k)
  m3_k <- run_jags_perfect(y_sub, kappa = NULL)
  idx_s <- sample(nrow(m3_k$mat), S_mc, replace = TRUE)
  lam_k3 <- m3_k$mat[idx_s, paste0("lambda[", k, "]")]
  kap_3  <- m3_k$mat[idx_s, "kappa"]
  lam_n3 <- rgamma(S_mc, kap_3 * lam_k3 + 1e-6, kap_3)
  y_sim_m3 <- rpois(S_mc, y_sub[k + 1] * lam_n3)
  ls_m3 <- log(mean(dpois(y_next, y_sub[k + 1] * lam_n3)) + 1e-300)

  # M4: predictiva MCMC + Infrarregistro (escenario central Beta(12,8))
  m4_k <- run_jags_underreporting(y_sub, a_rho = 12, b_rho = 8,
                                  a0 = 1, b0 = 0.05, a_k = 2, b_k = 0.5)
  idx_s4 <- sample(nrow(m4_k$mat), S_mc, replace = TRUE)
  lam_k4 <- m4_k$mat[idx_s4, paste0("lambda[", k, "]")]
  kap_4  <- m4_k$mat[idx_s4, "kappa"]
  z_k4   <- m4_k$mat[idx_s4, paste0("Z[", k + 1, "]")]
  rho_4  <- m4_k$mat[idx_s4, "rho"]
  lam_n4 <- rgamma(S_mc, kap_4 * lam_k4 + 1e-6, kap_4)
  rate_y <- rho_4 * z_k4 * lam_n4 + 1e-9
  y_sim_m4 <- rpois(S_mc, rate_y)
  ls_m4 <- log(mean(dpois(y_next, rate_y)) + 1e-300)

  sims <- list(M1 = list(y = y_sim_m1, ls = ls_m1),
               M2 = list(y = y_sim_m2, ls = ls_m2),
               M3 = list(y = y_sim_m3, ls = ls_m3),
               M4 = list(y = y_sim_m4, ls = ls_m4))

  for (mn in names(sims)) {
    ys <- sims[[mn]]$y
    q <- quantile(ys, c(0.025, 0.975))
    pred_metrics[[mn]] <- rbind(pred_metrics[[mn]], data.frame(
      sq_err = (mean(ys) - y_next)^2,
      crps   = crps_sample(ys, y_next),
      log_sc = sims[[mn]]$ls,
      cov95  = as.numeric(y_next >= q[1] & y_next <= q[2])
    ))
  }
}

table_53_pred <- do.call(rbind, lapply(names(pred_metrics), function(mn) {
  df <- pred_metrics[[mn]]
  data.frame(
    Model = mn,
    Pred_RMSE = round(sqrt(mean(df$sq_err)), 2),
    Mean_CRPS = round(mean(df$crps), 2),
    Mean_LogScore = round(mean(df$log_sc), 3),
    PI95_Cov = round(100 * mean(df$cov95), 1)
  )
}))
print(table_53_pred, row.names = FALSE)

# ==============================================================================
# GRÁFICO RESUMEN PARA LA SECCIÓN 5.3 (ÉBOLA: M1–M4 + CARGA LATENTE)
# ==============================================================================
pdf("ebola_reanalysis_M1_M4.pdf", width = 9.5, height = 7.2)
par(mfrow = c(2, 1), mar = c(4.2, 4.5, 2.5, 1.5))

# Panel A: Casos reportados Y_j vs Casos reales reconstruidos Z_j (M4 Central)
f4_c <- fits_m4$Central_rho06
gens <- 0:n_eb
plot(gens, f4_c$Z_mean, type = "n", ylim = c(0, max(f4_c$Z_hi) * 1.05),
     xlab = "Generation (14-day intervals)", ylab = "Cases per generation",
     main = "A) Reported incidence (Y_j) vs. reconstructed latent burden (Z_j, M4)")
polygon(c(gens, rev(gens)), c(f4_c$Z_hi, rev(f4_c$Z_lo)),
        col = adjustcolor("steelblue", alpha.f = 0.25), border = NA)
lines(gens, f4_c$Z_mean, col = "steelblue4", lwd = 2, type = "b", pch = 17, cex = 0.8)
lines(gens, Y_ebola, col = "darkred", lwd = 2, type = "b", pch = 19, cex = 0.8)
grid()
legend("topright", bty = "n",
       legend = c("Observed reported cases Y_j",
                  "M4 Latent true cases Z_j (posterior mean & 95% CrI)"),
       col = c("darkred", "steelblue4"), lwd = 2, pch = c(19, 17))

# Panel B: Trayectoria de lambda_j (M1 vs M2 vs M3 vs M4)
g_lam <- 1:n_eb
ymax <- min(4.5, max(fit_m3$hi, f4_c$lam_hi, na.rm = TRUE) * 1.05)
plot(g_lam, fit_m3$mean, type = "n", ylim = c(0, ymax),
     xlab = "Generation j", ylab = expression(paste("Reproduction number ", lambda[j])),
     main = "B) Time-varying reproduction number across models M1-M4")
polygon(c(g_lam, rev(g_lam)), c(f4_c$lam_hi, rev(f4_c$lam_lo)),
        col = adjustcolor("darkorange", alpha.f = 0.20), border = NA)
lines(g_lam, lam_m1, col = "gray40", lwd = 1.8, lty = 2)
lines(g_lam, fit_m2$mean, col = "forestgreen", lwd = 1.8, lty = 3)
lines(g_lam, fit_m3$mean, col = "navy", lwd = 2)
lines(g_lam, f4_c$lam_mean, col = "darkorange3", lwd = 2)
abline(h = 1, col = "red", lty = 2, lwd = 1.2)
grid()
legend("topright", bty = "n",
       legend = c("M1 Static GW", "M2 Plug-in (k=2)",
                  "M3 Evolving MCMC", "M4 Evolving + Under-reporting (95% CrI)",
                  "Critical threshold (lambda = 1)"),
       col = c("gray40", "forestgreen", "navy", "darkorange3", "red"),
       lwd = c(1.8, 1.8, 2, 2, 1.2), lty = c(2, 3, 1, 1, 2))

dev.off()
cat("\nGráfico guardado en: ebola_reanalysis_M1_M4.pdf\n")
