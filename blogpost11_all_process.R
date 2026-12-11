# ============================================================
# Blog Post 11: Bayesian SVAR with MCMC
#
# Question:
# How does an unexpected 25-basis-point monetary tightening
# affect US output growth, inflation, and interest rates?
#
# Identification:
# Recursive ordering:
# Output growth -> Inflation -> Federal funds rate
#
# Estimation:
# Matrix-normal / inverse-Wishart prior
# Gibbs sampling: 4 chains
# ============================================================


# 1. Project setup -------------------------------------------

folders <- c(
  "data/raw",
  "data/processed",
  "results",
  "figures"
)

for (folder in folders) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
}

required_packages <- c("ggplot2", "posterior")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace,
          quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

library(ggplot2)

set.seed(1231)

theme_set(theme_minimal(base_size = 12))

write_csv <- function(x, path) {
  write.csv(x, path, row.names = FALSE)
}

save_plot <- function(plot, filename, width = 9, height = 6) {
  ggsave(
    file.path("figures", filename),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

start_date <- as.Date("1984-01-01")
end_date <- as.Date("2007-12-01")

p <- 6
H <- 24
n_chains <- 4
n_iter <- 6000
burn_in <- 2000
n_keep <- n_iter - burn_in

variable_names <- c(
  "Output growth",
  "Inflation",
  "Federal funds rate"
)

message("Project directory: ", getwd())


# 2. Download FRED data --------------------------------------
# Existing local raw files are reused for reproducibility.
# Delete a raw file only if you deliberately want a fresh copy.

download_fred <- function(series) {
  
  path <- file.path("data/raw", paste0(series, ".csv"))
  
  if (!file.exists(path)) {
    
    url <- paste0(
      "https://fred.stlouisfed.org/graph/?g=0",
      "&id=", series,
      "&cosd=1983-12-01",
      "&coed=2007-12-01",
      "&fq=Monthly",
      "&file_type=csv"
    )
    
    # Standard FRED CSV endpoint
    url <- paste0(
      "https://fred.stlouisfed.org/graph/fredgraph.csv?id=",
      series,
      "&cosd=1983-12-01&coed=2007-12-01"
    )
    
    temp_path <- paste0(path, ".download")
    
    download.file(
      url,
      destfile = temp_path,
      mode = "wb",
      quiet = TRUE
    )
    
    check <- tryCatch(
      read.csv(temp_path, na.strings = c(".", "")),
      error = function(e) NULL
    )
    
    if (is.null(check) || !series %in% names(check)) {
      unlink(temp_path)
      stop("Download failed for ", series,
           ". Check your internet connection and rerun.")
    }
    
    if (!file.rename(temp_path, path)) {
      stop("Could not save downloaded data: ", path)
    }
    
    message("Downloaded: ", series)
    
  } else {
    message("Using saved data: ", series)
  }
  
  x <- read.csv(path, na.strings = c(".", ""))
  
  names(x)[1] <- "date"
  x$date <- as.Date(x$date)
  x[[series]] <- as.numeric(x[[series]])
  
  x[, c("date", series)]
}

ip <- download_fred("INDPRO")
cpi <- download_fred("CPIAUCSL")
rate <- download_fred("FEDFUNDS")

raw_data <- Reduce(
  function(a, b) merge(a, b, by = "date", all = TRUE),
  list(ip, cpi, rate)
)

raw_data <- raw_data[order(raw_data$date), ]

raw_data <- raw_data[
  raw_data$date >= as.Date("1983-12-01") &
    raw_data$date <= end_date,
]

if (anyNA(raw_data)) {
  stop("Missing observations detected. Inspect the raw data.")
}

expected_dates <- seq(
  as.Date("1983-12-01"),
  end_date,
  by = "month"
)

if (!identical(
  as.character(raw_data$date),
  as.character(expected_dates)
)) {
  stop("The downloaded sample does not contain every month.")
}

stopifnot(
  all(raw_data$INDPRO > 0),
  all(raw_data$CPIAUCSL > 0)
)

write_csv(raw_data, "data/raw/fred_combined.csv")


# 3. Transform variables ------------------------------------
# Growth and inflation are monthly log changes, not annualized.
# Interest rate remains in percentage points.

model_data <- data.frame(
  date = raw_data$date[-1],
  output_growth = 100 * diff(log(raw_data$INDPRO)),
  inflation = 100 * diff(log(raw_data$CPIAUCSL)),
  interest_rate = raw_data$FEDFUNDS[-1]
)

model_data <- model_data[
  model_data$date >= start_date &
    model_data$date <= end_date,
]

stopifnot(
  nrow(model_data) == 288,
  !anyNA(model_data)
)

write_csv(
  model_data,
  "data/processed/model_data.csv"
)

data_summary <- data.frame(
  variable = variable_names,
  mean = vapply(model_data[-1], mean, numeric(1)),
  sd = vapply(model_data[-1], sd, numeric(1)),
  minimum = vapply(model_data[-1], min, numeric(1)),
  maximum = vapply(model_data[-1], max, numeric(1))
)

write_csv(data_summary, "results/data_summary.csv")

data_long <- do.call(
  rbind,
  lapply(seq_len(3), function(j) {
    data.frame(
      date = model_data$date,
      value = model_data[[j + 1]],
      variable = variable_names[j]
    )
  })
)

data_long$variable <- factor(
  data_long$variable,
  levels = variable_names
)

series_plot <- ggplot(
  data_long,
  aes(date, value)
) +
  geom_line(color = "#245A81", linewidth = 0.45) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") +
  labs(
    title = "US Macroeconomic Variables, 1984–2007",
    subtitle = paste(
      "Growth and inflation: monthly log changes (%)",
      "| Interest rate: percent"
    ),
    x = NULL,
    y = NULL,
    caption = "Source: FRED. Transformations by the author."
  )

save_plot(
  series_plot,
  "01_macroeconomic_series.png",
  height = 8
)


# 4. Construct VAR regression matrices -----------------------
# Y = X B + U
# X columns: intercept, lag 1 variables, ..., lag p variables.

Y_original <- as.matrix(model_data[-1])

# Standardize for prior specification and numerical stability.
# All IRFs will be converted back to original units.

y_center <- colMeans(Y_original)
y_scale <- apply(Y_original, 2, sd)

Z <- scale(
  Y_original,
  center = y_center,
  scale = y_scale
)

K <- ncol(Z)
T_total <- nrow(Z)

Y <- Z[(p + 1):T_total, , drop = FALSE]

X <- matrix(
  1,
  nrow = T_total - p,
  ncol = 1
)

x_names <- "intercept"

for (lag in seq_len(p)) {
  
  X <- cbind(
    X,
    Z[(p + 1 - lag):(T_total - lag), , drop = FALSE]
  )
  
  x_names <- c(
    x_names,
    paste0(colnames(Y_original), "_lag", lag)
  )
}

colnames(X) <- x_names

N <- nrow(Y)
q <- ncol(X)

message("Effective observations: ", N)
message("Regressors per equation: ", q)


# 5. Specify Bayesian prior ---------------------------------
# B | Sigma ~ MatrixNormal(B0, V0, Sigma)
# Sigma ~ InverseWishart(nu0, S0)
#
# Prior mean:
# zero for all coefficients of standardized variables.
#
# Prior row variances:
# intercept: 10^2
# lag coefficients: (0.5 / lag)^2
#
# Sigma prior mean = I because S0 = (nu0-K-1) I.
# This is a conditional matrix-normal shrinkage prior;
# it is not a full Minnesota prior.

B0 <- matrix(0, nrow = q, ncol = K)

prior_variance <- c(
  100,
  rep((0.5 / seq_len(p))^2, each = K)
)

V0_inv <- diag(1 / prior_variance)

nu0 <- K + 2
S0 <- diag(K) * (nu0 - K - 1)

XtX <- crossprod(X)
XtY <- crossprod(X, Y)

Vn <- solve(XtX + V0_inv)

Bn <- Vn %*% (
  XtY + V0_inv %*% B0
)

# Lower triangular factors for matrix-normal draws.
LVn <- t(chol(Vn))

prior_settings <- data.frame(
  parameter = c(
    "sample_start", "sample_end", "lags",
    "chains", "iterations_per_chain",
    "burn_in_per_chain", "retained_per_chain",
    "irf_horizon", "shock_percentage_points",
    "lag_prior_scale", "inverse_wishart_df"
  ),
  value = c(
    as.character(start_date),
    as.character(end_date),
    p, n_chains, n_iter, burn_in, n_keep,
    H, 0.25, 0.5, nu0
  )
)

write_csv(
  prior_settings,
  "results/model_settings.csv"
)


# 6. Helper functions ---------------------------------------

symmetrize <- function(A) {
  (A + t(A)) / 2
}

draw_inverse_wishart <- function(df, S) {
  
  W <- rWishart(
    n = 1,
    df = df,
    Sigma = solve(symmetrize(S))
  )[, , 1]
  
  symmetrize(solve(W))
}

coefficient_names <- unlist(
  lapply(colnames(Y_original), function(eq) {
    paste0("B_", eq, "__", x_names)
  })
)

sigma_index <- which(
  lower.tri(matrix(0, K, K), diag = TRUE),
  arr.ind = TRUE
)

sigma_names <- apply(
  sigma_index,
  1,
  function(x) paste0("Sigma_", x[1], "_", x[2])
)

parameter_names <- c(coefficient_names, sigma_names)

make_companion <- function(B) {
  
  A_top <- t(B[-1, , drop = FALSE])
  
  if (p == 1) return(A_top)
  
  rbind(
    A_top,
    cbind(
      diag(K * (p - 1)),
      matrix(0, K * (p - 1), K)
    )
  )
}

calculate_irf <- function(B, Sigma) {
  
  Fmat <- make_companion(B)
  
  # u_t = P epsilon_t with P lower triangular.
  P <- t(chol(Sigma))
  
  # Third structural shock = monetary policy shock.
  impact <- P[, K]
  
  # Transform to original units and normalize each draw
  # to an on-impact increase of 0.25 percentage points.
  normalization <- 0.25 / (impact[K] * y_scale[K])
  
  state <- c(
    impact * normalization,
    rep(0, K * (p - 1))
  )
  
  response <- matrix(
    NA_real_,
    nrow = H + 1,
    ncol = K
  )
  
  for (h in 0:H) {
    
    response[h + 1, ] <- state[seq_len(K)] * y_scale
    
    state <- as.vector(Fmat %*% state)
  }
  
  radius <- max(
    Mod(eigen(Fmat, only.values = TRUE)$values)
  )
  
  list(
    response = response,
    spectral_radius = radius
  )
}


# 7. Run genuine Gibbs sampling -----------------------------
# Conditional updates:
#
# B | Sigma,Y ~ MN(Bn,Vn,Sigma)
#
# Sigma | B,Y ~ IW(
#   nu0 + N + q,
#   S0 + (Y-XB)'(Y-XB) + (B-B0)'V0_inv(B-B0)
# )
#
# No unstable draws are silently discarded.

parameter_draws <- array(
  NA_real_,
  dim = c(
    n_keep,
    n_chains,
    length(parameter_names)
  ),
  dimnames = list(
    iteration = NULL,
    chain = paste0("chain", seq_len(n_chains)),
    variable = parameter_names
  )
)

irf_draws <- array(
  NA_real_,
  dim = c(n_keep, n_chains, H + 1, K)
)

spectral_radius <- matrix(
  NA_real_,
  nrow = n_keep,
  ncol = n_chains
)

for (chain in seq_len(n_chains)) {
  
  set.seed(1231 + 1000 * chain)
  
  # Dispersed positive-definite initial covariance matrices.
  Sigma <- diag(K) * c(0.25, 1, 4, 9)[chain]
  
  message("Starting chain ", chain, "/", n_chains)
  
  for (iteration in seq_len(n_iter)) {
    
    E <- matrix(
      rnorm(q * K),
      nrow = q,
      ncol = K
    )
    
    B <- Bn +
      LVn %*% E %*% chol(Sigma)
    
    residual <- Y - X %*% B
    prior_difference <- B - B0
    
    S_conditional <- S0 +
      crossprod(residual) +
      crossprod(
        prior_difference,
        V0_inv %*% prior_difference
      )
    
    Sigma <- draw_inverse_wishart(
      df = nu0 + N + q,
      S = S_conditional
    )
    
    if (iteration > burn_in) {
      
      s <- iteration - burn_in
      
      parameter_draws[s, chain, ] <- c(
        as.vector(B),
        Sigma[sigma_index]
      )
      
      irf_result <- calculate_irf(B, Sigma)
      
      irf_draws[s, chain, , ] <- irf_result$response
      
      spectral_radius[s, chain] <-
        irf_result$spectral_radius
    }
    
    if (iteration %% 2000 == 0) {
      message(
        "Chain ", chain,
        ": iteration ", iteration,
        "/", n_iter
      )
    }
  }
}

stopifnot(
  all(is.finite(parameter_draws)),
  all(is.finite(irf_draws)),
  # Recursive identification imposes zero impact on output/prices.
  max(abs(irf_draws[, , 1, 1:2])) < 1e-10,
  # Every draw must have a 25 bp impact on the interest rate.
  max(abs(irf_draws[, , 1, 3] - 0.25)) < 1e-10
)

saveRDS(
  list(
    parameters = parameter_draws,
    irfs = irf_draws,
    spectral_radius = spectral_radius,
    settings = prior_settings,
    center = y_center,
    scale = y_scale,
    identification = variable_names,
    prior = list(
      B0 = B0,
      V0 = diag(prior_variance),
      nu0 = nu0,
      S0 = S0
    )
  ),
  "results/posterior_draws.rds"
)


# 8. MCMC diagnostics ---------------------------------------

diagnose_matrix <- function(draw_matrix) {
  
  c(
    mean = mean(draw_matrix),
    sd = sd(as.vector(draw_matrix)),
    rhat = posterior::rhat(draw_matrix),
    ess_bulk = posterior::ess_bulk(draw_matrix),
    ess_tail = posterior::ess_tail(draw_matrix)
  )
}

parameter_diagnostics <- do.call(
  rbind,
  lapply(seq_along(parameter_names), function(j) {
    
    data.frame(
      parameter = parameter_names[j],
      as.list(diagnose_matrix(parameter_draws[, , j])),
      row.names = NULL
    )
  })
)

write_csv(
  parameter_diagnostics,
  "results/mcmc_parameter_diagnostics.csv"
)

# Also diagnose economically meaningful IRFs at selected horizons.
irf_diagnostics <- list()
counter <- 1

for (j in seq_len(K)) {
  
  for (h in c(1, 6, 12, 24)) {
    
    irf_diagnostics[[counter]] <- data.frame(
      variable = variable_names[j],
      horizon = h,
      as.list(diagnose_matrix(irf_draws[, , h + 1, j])),
      row.names = NULL
    )
    
    counter <- counter + 1
  }
}

irf_diagnostics <- do.call(rbind, irf_diagnostics)

write_csv(
  irf_diagnostics,
  "results/mcmc_irf_diagnostics.csv"
)

stability_summary <- data.frame(
  chain = seq_len(n_chains),
  fraction_stable = colMeans(spectral_radius < 1),
  maximum_spectral_radius = apply(spectral_radius, 2, max)
)

write_csv(
  stability_summary,
  "results/stability_summary.csv"
)

# Representative traces: own first lag in each equation,
# plus the interest-rate residual variance.

trace_names <- c(
  paste0(
    "B_output_growth__",
    "output_growth_lag1"
  ),
  paste0(
    "B_inflation__",
    "inflation_lag1"
  ),
  paste0(
    "B_interest_rate__",
    "interest_rate_lag1"
  ),
  "Sigma_3_3"
)

trace_indices <- match(trace_names, parameter_names)

stopifnot(!anyNA(trace_indices))

trace_data <- do.call(
  rbind,
  lapply(trace_indices, function(j) {
    
    do.call(
      rbind,
      lapply(seq_len(n_chains), function(chain) {
        
        data.frame(
          iteration = seq_len(n_keep),
          value = parameter_draws[, chain, j],
          chain = factor(chain),
          parameter = parameter_names[j]
        )
      })
    )
  })
)

trace_plot <- ggplot(
  trace_data,
  aes(iteration, value, color = chain)
) +
  geom_line(alpha = 0.55, linewidth = 0.25) +
  facet_wrap(~parameter, scales = "free_y", ncol = 2) +
  labs(
    title = "Gibbs Sampling Trace Plots",
    subtitle = "Four chains; post-burn-in draws",
    x = "Retained iteration",
    y = "Parameter value",
    color = "Chain"
  ) +
  theme(legend.position = "bottom")

save_plot(
  trace_plot,
  "02_mcmc_trace_plots.png",
  height = 7
)

rhat_plot <- ggplot(
  parameter_diagnostics,
  aes(x = rhat)
) +
  geom_histogram(
    bins = 20,
    fill = "#245A81",
    color = "white"
  ) +
  geom_vline(
    xintercept = 1.01,
    color = "#B33A3A",
    linetype = "dashed"
  ) +
  labs(
    title = "MCMC Convergence Across Model Parameters",
    subtitle = "Dashed line: R-hat = 1.01",
    x = "Rank-normalized R-hat",
    y = "Number of parameters"
  )

save_plot(rhat_plot, "03_rhat_distribution.png")


# 9. Summarize posterior impulse responses -------------------
# Intervals are pointwise 95% equal-tailed credible intervals.

summarize_response <- function(draw_array, labels) {
  
  rows <- list()
  counter <- 1
  
  for (j in seq_along(labels)) {
    
    for (h in 0:H) {
      
      draws <- as.vector(draw_array[, , h + 1, j])
      
      qs <- quantile(
        draws,
        probs = c(0.025, 0.5, 0.975),
        names = FALSE
      )
      
      rows[[counter]] <- data.frame(
        variable = labels[j],
        horizon = h,
        lower = qs[1],
        median = qs[2],
        upper = qs[3],
        posterior_probability_positive = mean(draws > 0)
      )
      
      counter <- counter + 1
    }
  }
  
  do.call(rbind, rows)
}

irf_summary <- summarize_response(
  irf_draws,
  variable_names
)

irf_summary$variable <- factor(
  irf_summary$variable,
  levels = variable_names
)

write_csv(
  irf_summary,
  "results/irf_summary.csv"
)

irf_plot <- ggplot(
  irf_summary,
  aes(horizon, median)
) +
  geom_hline(
    yintercept = 0,
    color = "gray50",
    linetype = "dashed"
  ) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "#8CBBD9",
    alpha = 0.45
  ) +
  geom_line(
    color = "#164C73",
    linewidth = 0.8
  ) +
  facet_wrap(
    ~variable,
    ncol = 1,
    scales = "free_y"
  ) +
  scale_x_continuous(breaks = seq(0, H, 6)) +
  labs(
    title = "Responses to a 25-Basis-Point Monetary Tightening",
    subtitle = "Posterior median and pointwise 95% credible intervals",
    x = "Months after shock",
    y = "Percentage points",
    caption = paste(
      "Recursive ordering: output growth, inflation, interest rate.",
      "Output and inflation have zero impact responses by assumption."
    )
  )

save_plot(
  irf_plot,
  "04_posterior_impulse_responses.png",
  height = 9
)


# 10. Cumulative output and price-level responses ------------
# Sum growth responses within EACH posterior draw.
# Do not sum already-computed interval endpoints.
#
# Since growth = 100 * log difference:
# cumulative responses are in 100 x log points,
# approximately percent deviations from the no-shock path.

cumulative_draws <- array(
  NA_real_,
  dim = c(n_keep, n_chains, H + 1, 2)
)

for (chain in seq_len(n_chains)) {
  
  for (s in seq_len(n_keep)) {
    
    cumulative_draws[s, chain, , 1] <-
      cumsum(irf_draws[s, chain, , 1])
    
    cumulative_draws[s, chain, , 2] <-
      cumsum(irf_draws[s, chain, , 2])
  }
}

cumulative_summary <- summarize_response(
  cumulative_draws,
  c("Industrial production level", "Consumer price level")
)

write_csv(
  cumulative_summary,
  "results/cumulative_irf_summary.csv"
)

cumulative_plot <- ggplot(
  cumulative_summary,
  aes(horizon, median)
) +
  geom_hline(
    yintercept = 0,
    color = "gray50",
    linetype = "dashed"
  ) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "#8CBBD9",
    alpha = 0.45
  ) +
  geom_line(
    color = "#164C73",
    linewidth = 0.8
  ) +
  facet_wrap(
    ~variable,
    ncol = 1,
    scales = "free_y"
  ) +
  scale_x_continuous(breaks = seq(0, H, 6)) +
  labs(
    title = "Cumulative Effects of Monetary Tightening",
    subtitle = "Posterior median and pointwise 95% credible intervals",
    x = "Months after shock",
    y = "100 × log deviation (approximately %)",
    caption = "Cumulative responses are computed separately for each draw."
  )

save_plot(
  cumulative_plot,
  "05_cumulative_impulse_responses.png",
  height = 7
)

selected_horizons <- irf_summary[
  irf_summary$horizon %in% c(0, 6, 12, 24),
]

write_csv(
  selected_horizons,
  "results/irf_selected_horizons.csv"
)


# 11. Save numerical checks and reproducibility information --

all_rhat <- c(
  parameter_diagnostics$rhat,
  irf_diagnostics$rhat
)

all_bulk_ess <- c(
  parameter_diagnostics$ess_bulk,
  irf_diagnostics$ess_bulk
)

all_tail_ess <- c(
  parameter_diagnostics$ess_tail,
  irf_diagnostics$ess_tail
)

diagnostics_ok <- (
  all(is.finite(all_rhat)) &&
    all(all_rhat < 1.01) &&
    all(is.finite(all_bulk_ess)) &&
    all(all_bulk_ess >= 400) &&
    all(is.finite(all_tail_ess)) &&
    all(all_tail_ess >= 400)
)

diagnostic_overview <- data.frame(
  maximum_rhat = max(all_rhat),
  minimum_bulk_ess = min(all_bulk_ess),
  minimum_tail_ess = min(all_tail_ess),
  fraction_stable = mean(spectral_radius < 1),
  diagnostic_screen_passed = diagnostics_ok
)

write_csv(
  diagnostic_overview,
  "results/diagnostic_overview.csv"
)

capture.output(
  sessionInfo(),
  file = "results/session_info.txt"
)

checksums <- tools::md5sum(
  file.path(
    "data/raw",
    paste0(c("INDPRO", "CPIAUCSL", "FEDFUNDS"), ".csv")
  )
)

write_csv(
  data.frame(
    file = names(checksums),
    md5 = unname(checksums)
  ),
  "results/raw_data_checksums.csv"
)


# 12. Create README -----------------------------------------
# Preserve an existing README by writing a generated companion.

readme_text <- c(
  "# Blog Post 11: Bayesian SVAR with MCMC",
  "",
  "## Research question",
  paste(
    "How does an unexpected 25-basis-point monetary tightening",
    "affect US output growth, inflation, and interest rates?"
  ),
  "",
  "## Data",
  "- Source: FRED.",
  "- INDPRO: Industrial Production.",
  "- CPIAUCSL: Consumer Price Index, seasonally adjusted.",
  "- FEDFUNDS: Federal Funds Effective Rate.",
  "- Transformed sample: January 1984–December 2007.",
  "- December 1983 is downloaded to construct the first log change.",
  "- Growth and inflation are monthly, not annualized.",
  "- Saved raw files are reused on subsequent runs.",
  "",
  "## Model",
  "- Three-variable VAR with an intercept and six monthly lags.",
  "- Variables are standardized before estimation.",
  "- Conditional matrix-normal / inverse-Wishart prior.",
  "- Prior coefficient means are zero.",
  "- Lag prior row variances are (0.5 / lag)^2.",
  "- Intercept prior row variance is 100.",
  "- Covariance prior: IW(K+2, I).",
  "- Prior settings are explicit and not optimized from the data.",
  "",
  "## Structural identification",
  "- Recursive ordering: output growth, inflation, interest rate.",
  paste(
    "- Output growth and inflation do not respond",
    "within the same month to the policy shock."
  ),
  "- The policy rate may respond contemporaneously to both.",
  "- Identification is an assumption, not a consequence of MCMC.",
  "",
  "## MCMC",
  paste0("- Chains: ", n_chains, "."),
  paste0("- Iterations per chain: ", n_iter, "."),
  paste0("- Burn-in per chain: ", burn_in, "."),
  paste0("- Retained draws per chain: ", n_keep, "."),
  "- Gibbs updates of coefficients and covariance matrices.",
  "- Rank-normalized R-hat, bulk ESS, tail ESS, and trace plots.",
  "- Diagnostics cover all parameters and selected IRF horizons.",
  "",
  "## Impulse responses",
  "- Horizon: 0–24 months.",
  "- Each draw is normalized to a 0.25 percentage-point rate increase.",
  "- Posterior medians and pointwise 95% credible intervals.",
  "- Growth and inflation IRFs are in percentage points.",
  "- Cumulative level IRFs are in 100 times log points.",
  "- Unstable draws are retained and their fraction is reported.",
  "",
  "## Run",
  "Open the RStudio project and source blogpost11_all_process.R.",
  "The first run needs internet access for packages and FRED data.",
  "",
  "## Files",
  "- data/raw/: saved FRED downloads.",
  "- data/processed/: transformed modeling data.",
  "- results/: posterior draws, diagnostics, settings, and tables.",
  "- figures/: five exported PNG figures.",
  "",
  "## Limitations",
  "- Small recursive model; ordering assumptions are restrictive.",
  "- Industrial production is not total GDP.",
  "- Historical pre-crisis sample; effects may differ in later regimes.",
  "- Results depend on prior choices and lag length.",
  "- Lag-length and prior-sensitivity checks are not included here.",
  "- Credible intervals are pointwise, not simultaneous bands.",
  "- MCMC convergence does not establish identification validity.",
  "",
  "## Links",
  "- https://fred.stlouisfed.org/series/INDPRO",
  "- https://fred.stlouisfed.org/series/CPIAUCSL",
  "- https://fred.stlouisfed.org/series/FEDFUNDS",
  "- Blog Post: https://liyujing-byte.github.io/website/blog/posts/post11/",
  "- GitHub Repository: https://github.com/liyujing-byte/blogpost11_Bayesian_SVAR"
)

readme_path <- if (
  file.exists("README.md") &&
  file.info("README.md")$size > 100
) {
  "README_analysis.md"
} else {
  "README.md"
}

writeLines(readme_text, readme_path)


# 13. Display results ---------------------------------------

message("\n========== ANALYSIS FINISHED ==========")

print(diagnostic_overview, row.names = FALSE)

message("\nIRFs at selected horizons:")
print(selected_horizons, row.names = FALSE)

if (!diagnostics_ok) {
  warning(
    paste(
      "Some MCMC diagnostics need attention.",
      "Inspect results/mcmc_parameter_diagnostics.csv",
      "and results/mcmc_irf_diagnostics.csv",
      "before interpreting the results."
    )
  )
}

if (mean(spectral_radius >= 1) > 0.01) {
  warning(
    paste(
      "More than 1% of posterior draws are unstable.",
      "Inspect stability_summary.csv and discuss this",
      "before interpreting longer-horizon responses."
    )
  )
}

message("\nFigures saved in: figures/")
message("Tables and posterior draws saved in: results/")
message("README saved as: ", readme_path)

print(irf_plot)
