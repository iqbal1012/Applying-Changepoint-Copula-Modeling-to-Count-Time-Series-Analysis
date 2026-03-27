###############################################################################
# MULTI-SERIES POISSON–COPULA CHANGEPOINT SIMULATION AND GA DETECTION
# Original workflow preserved and extended:
#   1) Simulate multivariate Poisson time series via copula-based generator
#   2) Detect changepoints using GA optimizing BIC of multivariate Poisson model
#   3) Evaluate CP detection accuracy and copula regime identification
#   4) Visualize true vs estimated lambdas and copula family accuracy
#
# This version adds:
#   - OPTION for 2 or 3 series
#   - OPTION for same or separate changepoints across series
#   - OPTION for same or different Kendall's tau (by regime and/or by series)
#   - All n_sims datasets are generated once and used for both CP detection
#     and subsequent copula analysis (without re‑generation).
#   - Per‑simulation copula evaluation: for each dataset we use the detected CPs
#     to fit copulas, record family, tau, and log‑likelihood, and aggregate
#     results over all simulations.
#   - Correlation tables (Kendall's tau) between series for each true regime,
#     averaged over simulations.
#   - EXTENSIVE COMMENTS explaining each line/step from our perspective.
###############################################################################

# =====================================================================
# 0. REQUIRED LIBRARIES
# =====================================================================
# These libraries provide multivariate normal integration (mvtnorm/mnormt),
# genetic algorithms (GA), data manipulation and plotting (tidyverse, gridExtra),
# and copula tools (VineCopula, copula).
# They are essential for the original method and are not modified.
library(mvtnorm)    # for sadmvn: multivariate normal probabilities
library(mnormt)     # alternative mvn tools, kept for compatibility
library(GA)         # genetic algorithm for CP search
library(tidyverse)  # data manipulation (dplyr, tidyr) and plotting (ggplot2)
library(gridExtra)  # arranging multiple ggplots
library(VineCopula) # BiCopSim, BiCopTau2Par for bivariate copulas
library(copula)     # general copula fitting (fitCopula, etc.)

set.seed(123) # Ensure reproducibility of the simulation and GA search

# =====================================================================
# 1. USER DEFINITIONS: SET OUR PARAMETERS HERE
# =====================================================================
# This section defines high-level controls of the simulation,
# including how many series we simulate and how changepoints / tau are treated.

# 1.0. BASIC GLOBAL SETTINGS
N      <- 500   # length of each time series
n_sims <- 50    # number of datasets to simulate and analyse
# We use n_sims <- 1/10/100 to compare results.

# 1.1. NUMBER OF SERIES AND CP/Tau OPTIONS
# ---------------------------------------------------------------------
# num_series: choose 2 or 3 series for the analysis.
#   The original code used 2 series; 3 is now allowed with the same workflow.
# num_series <- 2        # OPTIONS: 2 or 3
num_series <- 3        # OPTIONS: 2 or 3

# cp_mode: whether changepoints are shared or separate across series.
#   "same"     = same CPs for all series (global CPs apply to every series)
#   "separate" = each series has its own CP vector (original code behavior)
cp_mode <- "separate"  # OPTIONS: "same" or "separate"

# tau_mode: whether Kendall's tau is the same or different across regimes/series.
#   "same"           = one tau for all regimes and all series (original style)
#   "by_regime"      = tau varies by regime but same across series
#   "by_regime_series" = tau varies by regime and by series (most general)
# NOTE: The generator and evaluation below support all three modes. If we use
#       more structure than needed (e.g. by_regime_series with identical taus),
#       the result reduces to the simpler cases.
tau_mode <- "by_regime_series"     # OPTIONS: "same", "by_regime", "by_regime_series"

# 1.2. DEFINE TRUE CHANGEPOINTS PER SERIES
# ---------------------------------------------------------------------
# For cp_mode == "separate", we specify CPs per series, as in the original code.
# For cp_mode == "same", we specify a single CP vector and reuse it for all series.

if (cp_mode == "same") {
  # Same CPs for all series
  # Here we keep the structure close to the original: one CP at 70 and 140
  true_cps_global <- c(130, 270)  # global CPs for all series
  # For convenience we define a list of CPs per series, all identical
  true_cps_list <- replicate(num_series, true_cps_global, simplify = FALSE)
} else {
  # Separate CPs for each series (original behavior when num_series = 2)
  # Series 1 and 2 use our original values; series 3 (if used) can be added.
  true_cps_s1 <- c(130)       # CPs for Series 1 (original)
  true_cps_s2 <- c(270)       # CPs for Series 2 (original)
  if (num_series == 3) {
    # Example for Series 3 (we can modify as desired)
    true_cps_s3 <- c(390)     # CPs for Series 3 (only used if num_series = 3)
    true_cps_list <- list(true_cps_s1, true_cps_s2, true_cps_s3)
  } else {
    true_cps_list <- list(true_cps_s1, true_cps_s2)
  }
}

# Compute global CPs that define changes in the joint copula structure.
# In the original code, this was union of CPs of series 1 and 2.
# Here, we generalize: "global_cps" is the sorted union of all series CPs.
if (cp_mode == "same") {
  global_cps <- sort(unique(true_cps_global))
} else {
  global_cps <- sort(unique(unlist(true_cps_list)))
}
n_global_regimes <- length(global_cps) + 1  # number of regimes for copula

# 1.3. DEFINE POISSON LAMBDAS PER SERIES AND REGIME
# ---------------------------------------------------------------------
# For each series, we specify its own vector of lambdas by its own CPs.
# Length must equal (# CPs for that series + 1), exactly as in original code.

# Series 1 lambdas: original version
lambdas_s1 <- c(4, 10)  # two regimes for S1 (CP at 70)

# Series 2 lambdas: original version
lambdas_s2 <- c(12, 5)  # two regimes for S2 (CP at 140)

# Series 3 lambdas (only used if num_series = 3)
# Example values; we may adjust as needed.
lambdas_s3 <- c(7, 15)   # two regimes for S3 (CP at 100, if defined above)

# Collect lambdas in a list aligned with true_cps_list:
lambda_list <- list(lambdas_s1, lambdas_s2)
if (num_series == 3) {
  lambda_list[[3]] <- lambdas_s3
}

# 1.4. DEFINE TRUE COPULA FAMILIES PER GLOBAL REGIME
# ---------------------------------------------------------------------
# We preserve the original approach: a single bivariate copula family per global
# regime, with IDs used by VineCopula:
#   1: Gaussian, 3: Clayton, 4: Gumbel, 5: Frank
# Length must equal number of global regimes.
true_fams <- c(1, 3, 4)  # original choice for 3 regimes
if (num_series==3){
  true_fams <- c(1, 3, 4, 5)
}

# 1.5. DEFINE TRUE KENDALL'S TAU STRUCTURE
# ---------------------------------------------------------------------
# The original code used a single tau for all regimes and both series:
#   true_tau <- 0.5
# We generalize, depending on tau_mode.

if (tau_mode == "same") {
  # Single tau for all regimes and all (pairwise) series relations
  true_tau_global <- 0.5
  # Store as a matrix [n_regimes x 1] to simplify later handling
  true_tau_mat <- matrix(true_tau_global,
                         nrow = n_global_regimes,
                         ncol = 1)
} else if (tau_mode == "by_regime") {
  # Different tau per regime, but same across all series
  # Example: we can specify one value per global regime
  true_tau_vec <- c(0.3, 0.5, 0.7)  # length = n_global_regimes
  if (num_series==3){true_tau_vec <- c(0.3, 0.5, 0.7, 0.9)}
  if (length(true_tau_vec) != n_global_regimes) {
    stop("Length of true_tau_vec must equal number of global regimes.")
  }
  true_tau_mat <- matrix(true_tau_vec, nrow = n_global_regimes, ncol = 1)
} else if (tau_mode == "by_regime_series") {
  # Different tau per regime and per (bivariate) series pair.
  # Here we keep bivariate structure: the original method works in 2D.
  # For num_series > 2, the current code still analyzes pair (S1, S2) for copula,
  # to preserve the original 2D copula workflow. We can extend it later.
  # Example: tau for each regime for the (S1,S2) pair.
  # (If we want more pairs, the base code would need more structural changes.)
  true_tau_vec_S12 <- c(0.3, 0.5, 0.7)  # length = n_global_regimes
  if (num_series==3){true_tau_vec_S12 <- c(0.3, 0.5, 0.7, 0.9)}
  if (length(true_tau_vec_S12) != n_global_regimes) {
    stop("Length of true_tau_vec_S12 must equal number of global regimes.")
  }
  # true_tau_mat remains n_regimes x 1 since we still use one pair S1-S2.
  # The interpretation changes: it is now "tau for S1-S2 in each regime".
  true_tau_mat <- matrix(true_tau_vec_S12, nrow = n_global_regimes, ncol = 1)
} else {
  stop("Invalid tau_mode. Use 'same', 'by_regime', or 'by_regime_series'.")
}

# For later reporting of "True_Tau", we define a function to get the true tau
# in a given regime (for the S1-S2 pair, matching the original workflow).
get_true_tau_regime <- function(regime_index) {
  # regime_index runs from 1 to n_global_regimes
  true_tau_mat[regime_index, 1]
}

# =====================================================================
# 2. CORE FUNCTIONS (GA & MLE)
# =====================================================================

# 2.1. Multivariate Normal Probability Helper
# -------------------------------------------
# distro_function(a, b, R) computes the probability that a multivariate normal
# random vector with mean 0 and covariance R lies in the hyper-rectangle
# [a, b]. This is the core approximation needed for multivariate Poisson
# likelihood using a Gaussian copula representation.
distro_function <- function(a, b, R) {
  tryCatch({
    sadmvn(lower = a, upper = b,
           mean = rep(0, length(a)),
           varcov = R)
  }, error = function(cond) {
    # If numerical integration fails, return 0 contribution to likelihood
    0
  })
}

# 2.2. Multivariate Poisson MLE with Changepoints
# -----------------------------------------------
# mle_mv_pois_chpt estimates:
#   - piecewise-constant Poisson means (lambdas) over regimes defined by CPs
#   - Gaussian copula correlation matrix (R) of the transformed counts
# It returns an approximate log-likelihood and BIC for the candidate CPs.
mle_mv_pois_chpt <- function(X_mat, chpts = NULL,
                             factr = 1e12, approx = TRUE) {
  # X_mat: matrix of counts (rows = time, columns = series)
  # chpts: vector of changepoint indices (time indices where regimes start)
  # factr, approx: not altered; approx=TRUE uses the Gaussian copula approx.
  
  d <- dim(X_mat)[2]          # number of series (dimension)
  m <- length(chpts)          # number of changepoints
  X_mat <- as.matrix(X_mat)   # ensure matrix
  
  # Determine regime index for each time point based on changepoints.
  # findInterval assigns integer regime index (0..m).
  regimes <- as.factor(findInterval(1:nrow(X_mat), chpts))
  
  # Initialize lambda (Poisson means) per series and regime using empirical
  # means in each regime. This mimics MLE for piecewise-constant Poisson.
  lambda_init <- c()
  for (i in 0:m) {
    lambda_init <- c(lambda_init,
                     colMeans(X_mat[regimes == i, , drop = FALSE]))
  }
  
  # Build a lambda matrix (same dimension as X_mat) where each time point
  # has the appropriate regime-specific lambda for each series.
  lambda_mat <- matrix(0, nrow = nrow(X_mat), ncol = d)
  for (i in 0:m) {
    idx <- which(regimes == i)  # time indices in regime i
    lambda_mat[idx, ] <- matrix(
      rep(lambda_init[(i * d + 1):(i * d + d)], each = length(idx)),
      ncol = d
    )
  }
  
  # Transform counts to latent Gaussian variables via Poisson CDF and inverse
  # normal CDF (qnorm). This approximates an underlying Gaussian copula.
  b_series <- qnorm(ppois(X_mat,     lambda = lambda_mat))
  a_series <- qnorm(ppois(X_mat - 1, lambda = lambda_mat))
  # Replace infinities with large finite values to avoid numerical issues.
  b_series[is.infinite(b_series)] <- 8
  a_series[is.infinite(a_series)] <- -8
  
  # Estimate correlation matrix R from the latent variables.
  R <- cor(b_series, use = "pairwise.complete.obs")
  diag(R) <- 1  # ensure diagonal is exactly 1
  
  if (approx) {
    # Compute approximate log-likelihood as sum of log probabilities of each
    # multivariate Poisson observation via the Gaussian copula approximation.
    loglik <- sum(log(sapply(1:nrow(X_mat), function(i) {
      distro_function(a = a_series[i, ], b = b_series[i, ], R = R)
    })))
    
    # Compute BIC: penalized likelihood for model selection over CPs.
    # Parameters: d*(m+1) Poisson means + m CP locations + d*(d-1)/2 correlations.
    BIC <- -2 * loglik +
      log(nrow(X_mat)) * (d * (m + 1) + m + d * (d - 1) / 2)
    
    return(list(loglik = loglik, BIC = BIC, chpts = chpts))
  }
}

# 2.3. GA Fitness Function Based on BIC
# -------------------------------------
# fitness_bic is the function the GA maximizes (negative BIC) by choosing
# a binary vector indicating CP positions.
fitness_bic <- function(x, series, min.regime = 10, max.chpts = 5) {
  # x: binary vector of length n-1 (n = number of time points)
  #    where x[i]=1 means a CP at time i+1.
  # series: matrix of counts used to compute MLE/BIC (here series 1 & 2)
  # min.regime: minimum allowed length of any regime for stability
  # max.chpts: maximum number of CPs allowed by GA
  
  change.pts <- which(x == 1) + 1  # actual time indices of CPs
  
  # Penalize solutions that have too many or zero CPs
  if (sum(x) > max.chpts | sum(x) == 0) return(-9999999)
  
  # Enforce minimum regime length
  if (min(diff(c(1, change.pts, (nrow(series) + 1)))) < min.regime)
    return(-9999999)
  
  # Compute BIC via MLE for the candidate CP configuration
  fit <- mle_mv_pois_chpt(X_mat = series, chpts = change.pts, approx = TRUE)
  
  # GA maximizes fitness, so we return negative BIC (lower BIC is better)
  return(-fit$BIC)
}

# =====================================================================
# 3. FLEXIBLE DATA GENERATOR
# =====================================================================
# This function generalizes the original generator to allow:
#   - 2 or 3 series (though copula analysis is still on S1 & S2 to preserve method)
#   - same or separate CPs per series
#   - same or varying tau across regimes (and conceptually across series)

generate_flexible_data <- function(N,
                                   cps_list,
                                   lambda_list,
                                   fams,
                                   true_tau_mat,
                                   num_series,
                                   tau_mode) {
  # N          : length of each series
  # cps_list   : list of CP vectors, one per series
  # lambda_list: list of lambda vectors, one per series
  # fams       : vector of copula family IDs per global regime
  # true_tau_mat: n_regimes x 1 matrix of tau values (for S1-S2)
  # num_series : number of series (2 or 3)
  # tau_mode   : "same", "by_regime", or "by_regime_series"
  
  # Determine global CPs from the union of all series-specific CPs.
  g_cps <- sort(unique(unlist(cps_list)))
  # Compute start and end indices of each global regime.
  regime_ends   <- c(g_cps, N)
  regime_starts <- c(1, g_cps + 1)
  sizes         <- regime_ends - regime_starts + 1
  n_regimes     <- length(sizes)
  
  # Initialize matrix of uniform(0,1) copula draws for S1 and S2
  # (we preserve bivariate copula as in the original method).
  U_all <- matrix(0, nrow = 0, ncol = 2)
  if (num_series==3){
    U_all <- matrix(0, nrow = 0, ncol = 3)
  }
  
  # For tracking true copula family at each time point (for evaluation later).
  fam_names    <- c("Gaussian", "Clayton", "Gumbel", "Frank")
  copula_track <- c()
  
  # For each regime, simulate from the corresponding copula with its tau.
  for (i in 1:n_regimes) {
    # Select the tau for this regime depending on tau_mode.
    if (tau_mode == "same") {
      tau_regime <- true_tau_mat[1, 1]     # same tau for all regimes
    } else {
      tau_regime <- true_tau_mat[i, 1]     # regime-specific tau
    }
    
    # Convert Kendall's tau to copula parameter for the chosen family.
    param <- BiCopTau2Par(family = fams[i], tau = tau_regime)
    
    # 1. Simulate pairs (U1,U2) in [0,1]^2 from the chosen copula family.
    U_sim <- BiCopSim(sizes[i], family = fams[i], par = param)
    
    # # 2. FIX: If 3 series are requested, add a 3rd column of independent Uniform(0,1)
    # if (num_series == 3) {
    #   U_third_col <- runif(sizes[i]) # Independent uniforms for the 3rd series
    #   # BiCopSim(sizes[i], family = fams[i], par = param) 
    #   U_sim <- cbind(U_sim, U_third_col)
    # }
    
    # if (num_series == 3) {
    #   # 1. Map VineCopula family IDs to 'copula' package objects
    #   # This creates a 3D copula where ALL pairs have the same tau
    #   cop_obj <- switch(as.character(fams[i]),
    #                     "1" = normalCopula(param = P2p(matrix(iTau(normalCopula(), tau_regime), 3, 3) + diag(3)), dim = 3, dispstr = "ex"),
    #                     "3" = claytonCopula(param = iTau(claytonCopula(), tau_regime), dim = 3),
    #                     "4" = gumbelCopula(param = iTau(gumbelCopula(), tau_regime), dim = 3),
    #                     "5" = frankCopula(param = iTau(frankCopula(), tau_regime), dim = 3),
    #                     stop("Family not supported for 3D in this script")
    #   )
    #   
    #   # 2. Simulate 3D correlated data
    #   U_sim <- rCopula(sizes[i], cop_obj)
    #   
    # } else {
    #   # Original 2D logic using BiCopSim
    #   param <- BiCopTau2Par(family = fams[i], tau = tau_regime)
    #   U_sim <- BiCopSim(sizes[i], family = fams[i], par = param)
    # }
    
    if (num_series == 3) {
      # Convert Kendall's tau to the copula parameter using iTau
      # (Works for all families: Gaussian, Clayton, Gumbel, Frank)
      tau_regime <- if (tau_mode == "same") true_tau_mat[1,1] else true_tau_mat[i,1]
      
      # Create the appropriate 3‑dimensional copula object (exchangeable structure)
      cop_obj <- switch(as.character(fams[i]),
                        "1" = normalCopula(param = iTau(normalCopula(), tau_regime), 
                                           dim = 3, dispstr = "ex"),   # exchangeable
                        "3" = claytonCopula(param = iTau(claytonCopula(), tau_regime), dim = 3),
                        "4" = gumbelCopula(param = iTau(gumbelCopula(), tau_regime), dim = 3),
                        "5" = frankCopula(param = iTau(frankCopula(), tau_regime), dim = 3),
                        stop("Family not supported for 3D"))
      
      # Simulate a 3‑column matrix of uniform(0,1) from that copula
      U_sim <- rCopula(sizes[i], cop_obj)
    }
    
    # Stack simulated uniforms over regimes.
    U_all <- rbind(U_all, U_sim)
    
    # Track the true copula family name for each time step in this regime.
    name_idx      <- match(fams[i], c(1, 3, 4, 5))
    fam_this_reg  <- fam_names[name_idx]
    copula_track  <- c(copula_track, rep(fam_this_reg, sizes[i]))
  }
  
  # Now we map each time to its regime index for each series individually,
  # based on that series' own changepoints, to choose its Poisson rate.
  lambda_mat <- matrix(NA, nrow = N, ncol = num_series)
  for (j in 1:num_series) {
    cps_j     <- cps_list[[j]]
    lambdas_j <- lambda_list[[j]]
    # Determine piecewise-constant regime index for series j at each time.
    regimes_j <- findInterval(1:N, cps_j) + 1
    # Use the regime index to pick appropriate lambda.
    lambda_vec_j <- lambdas_j[regimes_j]
    lambda_mat[, j] <- lambda_vec_j
  }
  
  # Transform copula uniforms into Poisson counts for series 1 and 2.
  # S1 uses the first column of U_all, S2 uses the second column.
  X1 <- qpois(U_all[, 1], lambda = lambda_mat[, 1])
  X2 <- qpois(U_all[, 2], lambda = lambda_mat[, 2])
  if (num_series==3){X3 <- qpois(U_all[, 3], lambda = lambda_mat[, 3])}
  
  # If num_series == 3, we generate S3 as an independent Poisson series
  # with its marginal lambda (no copula used for S3 in this code to preserve
  # the original bivariate copula structure S1-S2).
  if (num_series == 3) {
    df_out <- data.frame(time = 1:N,
                         S1 = X1,
                         S2 = X2,
                         S3 = X3,
                         Copula = copula_track)
  } else {
    df_out <- data.frame(time = 1:N,
                         S1 = X1,
                         S2 = X2,
                         Copula = copula_track)
  }
  
  return(df_out)
}

# =====================================================================
# 4. PREPARE PARAMETERS AND GENERATE ALL DATASETS ONCE
# =====================================================================

# 4.1. Build Final CP and Lambda Structures Consistent with Options
# -----------------------------------------------------------------
if (cp_mode == "same") {
  cps_list <- replicate(num_series, true_cps_global, simplify = FALSE)
  lambda_list <- list(lambdas_s1, lambdas_s2)
  if (num_series == 3) lambda_list[[3]] <- lambdas_s3
} else {
  cps_list <- true_cps_list   # already defined
}

# 4.2. Generate n_sims datasets and store them in a list
# -------------------------------------------------------
# We generate all datasets upfront so they can be reused if needed later.
all_datasets <- list()
for (s in 1:n_sims) {
  all_datasets[[s]] <- generate_flexible_data(N,
                                              cps_list     = cps_list,
                                              lambda_list  = lambda_list,
                                              fams         = true_fams,
                                              true_tau_mat = true_tau_mat,
                                              num_series   = num_series,
                                              tau_mode     = tau_mode)
}

# 4.3. Create one representative dataset for visualisation (final_df_sim)
# -----------------------------------------------------------------------
final_df_sim <- all_datasets[[1]]   # we can use the first dataset for plotting

# =====================================================================
# 5. POISSON PIT UTILITY (needed for copula evaluation)
# =====================================================================
calculate_poisson_pit <- function(counts, lambda) {
  # For each count k, we compute a random value in the interval
  # [P(X <= k-1), P(X <= k)], which is the standard discrete PIT.
  pit_values <- numeric(length(counts))
  for (i in 1:length(counts)) {
    k     <- counts[i]
    lower <- if (k == 0) 0 else ppois(k - 1, lambda)
    upper <- ppois(k, lambda)
    pit_values[i] <- runif(1, lower, upper)
  }
  return(pit_values)
}

# =====================================================================
# 6. LOOP OVER ALL DATASETS: GA DETECTION + COPULA EVALUATION + CORRELATION
# =====================================================================
sim_results <- list()           # store detected CPs per simulation
copula_sim_results <- list()    # store copula evaluation rows
tau_true_list <- list()         # store empirical Kendall's tau per true regime

for (s in 1:n_sims) {
  message("Processing dataset ", s, " / ", n_sims, "...")
  df_sim <- all_datasets[[s]]
  
  # -----------------------------------------------------------------
  # 6.1. Changepoint detection with GA (on S1 and S2 only)
  # -----------------------------------------------------------------
  series_only <- as.matrix(df_sim[, 2:3])
  ga_search <- ga(type      = "binary",
                  fitness   = fitness_bic,
                  series    = series_only,
                  nBits     = nrow(df_sim) - 1,
                  popSize   = 40,
                  maxiter   = 80,
                  run       = 20,
                  parallel  = FALSE,
                  monitor   = FALSE)   # set to FALSE to avoid console clutter
  detected <- sort(which(ga_search@solution[1, ] == 1) + 1)
  sim_results[[s]] <- detected
  
  # -----------------------------------------------------------------
  # 6.2. Copula evaluation using detected CPs (on S1 and S2)
  # -----------------------------------------------------------------
  est_breaks <- c(0, detected, N)
  n_est_regimes <- length(est_breaks) - 1
  
  for (i in 1:n_est_regimes) {
    start_idx <- floor(est_breaks[i]) + 1
    end_idx   <- floor(est_breaks[i + 1])
    if (start_idx > end_idx || (end_idx - start_idx) < 5) next   # skip too short regimes
    
    regime_data <- df_sim[start_idx:end_idx, ]
    
    # True copula family by majority vote in this detected interval.
    predominant_true_copula <- names(sort(table(regime_data$Copula),
                                          decreasing = TRUE))[1]
    
    # True regime index (by midpoint) and corresponding true tau.
    mid_idx <- floor((start_idx + end_idx) / 2)
    true_regime_idx <- findInterval(mid_idx, global_cps) + 1
    true_tau_this <- get_true_tau_regime(true_regime_idx)
    
    # Estimate marginal Poisson means for this regime.
    lambda1 <- mean(regime_data$S1)
    lambda2 <- mean(regime_data$S2)
    
    # PIT transformation.
    pit1 <- calculate_poisson_pit(regime_data$S1, lambda1)
    pit2 <- calculate_poisson_pit(regime_data$S2, lambda2)
    pit_matrix <- cbind(pit1, pit2)
    
    if (num_series == 3) {
      lambda3 <- mean(regime_data$S3)
      pit3 <- calculate_poisson_pit(regime_data$S3, lambda3)
      pit_matrix <- cbind(pit1, pit2, pit3)
    } else {
      pit_matrix <- cbind(pit1, pit2)
    }
    
    # # Fit candidate copulas.
    # fits <- list()
    # fits$Gaussian <- tryCatch(
    #   fitCopula(normalCopula(dim = 2), pit_matrix, method = "ml"),
    #   error = function(e) NULL
    # )
    # fits$Clayton <- tryCatch(
    #   fitCopula(claytonCopula(dim = 2), pit_matrix, method = "ml", lower = 0),
    #   error = function(e) NULL
    # )
    # fits$Gumbel <- tryCatch(
    #   fitCopula(gumbelCopula(dim = 2), pit_matrix, method = "ml", lower = 1),
    #   error = function(e) NULL
    # )
    # fits$Frank <- tryCatch(
    #   fitCopula(frankCopula(dim = 2), pit_matrix, method = "ml"),
    #   error = function(e) NULL
    # )
    # fits <- fits[!sapply(fits, is.null)]
    # if (length(fits) == 0) next
    
    fits <- list()
    # Gaussian (exchangeable)
    fits$Gaussian <- tryCatch(
      fitCopula(normalCopula(dim = 3, dispstr = "ex"), pit_matrix, method = "ml"),
      error = function(e) NULL
    )
    # Clayton
    fits$Clayton <- tryCatch(
      fitCopula(claytonCopula(dim = 3), pit_matrix, method = "ml", lower = 0),
      error = function(e) NULL
    )
    # Gumbel
    fits$Gumbel <- tryCatch(
      fitCopula(gumbelCopula(dim = 3), pit_matrix, method = "ml", lower = 1),
      error = function(e) NULL
    )
    # Frank
    fits$Frank <- tryCatch(
      fitCopula(frankCopula(dim = 3), pit_matrix, method = "ml"),
      error = function(e) NULL
    )
    fits <- fits[!sapply(fits, is.null)]
    if (length(fits) == 0) next
    
    # Select best family by log‑likelihood.
    best_name <- names(which.max(sapply(fits, logLik)))
    best_cop  <- fits[[best_name]]
    loglik_val <- as.numeric(logLik(best_cop))
    
    # Convert parameter to Kendall's tau.
    theta_est <- best_cop@copula@parameters
    tau_est <- switch(best_name,
                      "Gaussian" = 2 * asin(theta_est) / pi,
                      "Clayton"  = theta_est / (theta_est + 2),
                      "Gumbel"   = 1 - 1 / theta_est,
                      "Frank"    = 1 - 4 / theta_est *
                        (1 - copula::debye1(theta_est)))
    
    # Store this regime's results.
    copula_sim_results[[length(copula_sim_results) + 1]] <- data.frame(
      sim          = s,
      regime_id    = i,
      start        = start_idx,
      end          = end_idx,
      n_obs        = nrow(regime_data),
      true_regime  = true_regime_idx,
      true_copula  = predominant_true_copula,
      detected_copula = best_name,
      true_tau     = true_tau_this,
      est_tau      = tau_est,
      logLik       = loglik_val,
      stringsAsFactors = FALSE
    )
  }
  
  # -----------------------------------------------------------------
  # 6.3. Empirical Kendall's tau for each TRUE global regime
  #      (using true CPs) – for correlation table
  # -----------------------------------------------------------------
  for (r in 1:n_global_regimes) {
    start_true <- if (r == 1) 1 else global_cps[r-1] + 1
    end_true   <- if (r <= length(global_cps)) global_cps[r] else N
    regime_true <- df_sim[start_true:end_true, ]
    
    # Always compute tau for S1‑S2.
    tau_s1s2 <- cor(regime_true$S1, regime_true$S2, method = "kendall")
    
    if (num_series == 3) {
      tau_s1s3 <- cor(regime_true$S1, regime_true$S3, method = "kendall")
      tau_s2s3 <- cor(regime_true$S2, regime_true$S3, method = "kendall")
      tau_true_list[[length(tau_true_list) + 1]] <- data.frame(
        sim = s,
        true_regime = r,
        pair = c("S1S2", "S1S3", "S2S3"),
        tau_emp = c(tau_s1s2, tau_s1s3, tau_s2s3),
        stringsAsFactors = FALSE
      )
    } else {
      tau_true_list[[length(tau_true_list) + 1]] <- data.frame(
        sim = s,
        true_regime = r,
        pair = "S1S2",
        tau_emp = tau_s1s2,
        stringsAsFactors = FALSE
      )
    }
  }
}

# =====================================================================
# 7. AGGREGATE AND REPORT RESULTS
# =====================================================================

# 7.1. Changepoint Detection Metrics (Table 1)
# ---------------------------------------------
match_points <- function(detected, true) {
  if (length(detected) == 0) return(rep(NA, length(true)))
  sapply(true, function(t) detected[which.min(abs(detected - t))])
}
eval_matrix <- do.call(rbind,
                       lapply(sim_results, match_points, true = global_cps))
colnames(eval_matrix) <- paste0("Global_CP", 1:length(global_cps))
mean_detected <- colMeans(eval_matrix, na.rm = TRUE)

cp_metrics <- data.frame(
  True_CP      = global_cps,
  Mean_Detected = mean_detected,
  Bias          = mean_detected - global_cps,
  RMSE          = sqrt(colMeans(
    (eval_matrix - matrix(rep(global_cps, each = n_sims),
                          ncol = length(global_cps)))^2,
    na.rm = TRUE))
)

cat("\n=== TABLE 1: CHANGEPOINT DETECTION PERFORMANCE ===\n")
print(cp_metrics)

# 7.2. Copula Evaluation Aggregated over Simulations (Table 2)
# -------------------------------------------------------------
if (length(copula_sim_results) == 0) {
  cat("\nNo valid copula evaluations were obtained.\n")
} else {
  copula_all <- do.call(rbind, copula_sim_results)
  
  copula_summary <- copula_all %>%
    group_by(true_regime) %>%
    summarise(
      n_detected_regimes = n(),
      true_copula        = first(true_copula),
      true_tau           = first(true_tau),
      avg_est_tau        = mean(est_tau, na.rm = TRUE),
      sd_est_tau         = sd(est_tau, na.rm = TRUE),
      avg_logLik         = mean(logLik, na.rm = TRUE),
      prop_correct       = mean(detected_copula == true_copula, na.rm = TRUE),
      RMSE_tau           = sqrt(mean((est_tau - true_tau)^2, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    left_join(
      copula_all %>%
        group_by(true_regime) %>%
        count(detected_copula) %>%
        slice_max(n, n = 1, with_ties = FALSE) %>%
        select(true_regime, majority_detected = detected_copula),
      by = "true_regime"
    )
  
  cat("\n=== TABLE 2: COPULA REGIME EVALUATION (AGGREGATED OVER ALL SIMULATIONS) ===\n")
  print(copula_summary)
}

# 7.3. Correlation Table (Kendall's tau) per True Regime (Table 3)
# -----------------------------------------------------------------
if (length(tau_true_list) > 0) {
  tau_df <- do.call(rbind, tau_true_list)
  cor_table <- tau_df %>%
    group_by(true_regime, pair) %>%
    summarise(
      avg_tau_emp = mean(tau_emp, na.rm = TRUE),
      sd_tau_emp  = sd(tau_emp, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(true_regime, pair)
  
  cat("\n=== TABLE 3: KENDALL'S TAU CORRELATION (EMPIRICAL) PER TRUE REGIME ===\n")
  print(cor_table)
  
  # Optional wide format for three series.
  if (num_series == 3) {
    cor_table_wide <- cor_table %>%
      pivot_wider(id_cols = true_regime,
                  names_from = pair,
                  values_from = c(avg_tau_emp, sd_tau_emp),
                  names_glue = "{pair}_{.value}")
    cat("\n=== TABLE 3 (WIDE FORMAT) ===\n")
    print(cor_table_wide)
  }
}

# =====================================================================
# 8. VISUALIZATION 1 (Post-Detection with True Lambdas) – UNCHANGED
# =====================================================================
# This section uses the single dataset final_df_sim and the mean detected CPs.

# 8.1. Determine Global Regime Boundaries for Plotting
regime_ends   <- c(global_cps, N)
regime_starts <- c(1, global_cps + 1)
fam_names_mapped <- c("Gaussian", "Clayton", "Gumbel", "Frank")[match(true_fams,
                                                                      c(1, 3, 4, 5))]
bg_shading <- data.frame(
  xmin = regime_starts,
  xmax = regime_ends,
  fill = fam_names_mapped
)

# 8.2. True Lambda Segments for S1 and S2
true_cps_s1 <- cps_list[[1]]
true_cps_s2 <- cps_list[[2]]
true_lambda_df_s1 <- data.frame(
  xmin = c(1, true_cps_s1 + 1),
  xmax = c(true_cps_s1, N),
  y_val = lambda_list[[1]]
)
true_lambda_df_s2 <- data.frame(
  xmin = c(1, true_cps_s2 + 1),
  xmax = c(true_cps_s2, N),
  y_val = lambda_list[[2]]
)
if (num_series==3){
  true_lambda_df_s3 <- data.frame(
    xmin = c(1, true_cps_s3 + 1),
    xmax = c(true_cps_s3, N),
    y_val = lambda_list[[3]]
  )
}

# 8.3. Plot for Series 1
p_s1 <- ggplot() +
  geom_rect(data = bg_shading,
            aes(xmin = xmin, xmax = xmax,
                ymin = -Inf, ymax = Inf, fill = fill),
            alpha = 0.15) +
  geom_line(data = final_df_sim, aes(x = time, y = S1),
            color = "steelblue", alpha = 0.6) +
  geom_vline(xintercept = true_cps_s1,
             linetype = "dashed", color = "gray40", size = 2.5) +
  geom_vline(xintercept = mean_detected,
             color = "red", size = 0.8) +
  geom_segment(data = true_lambda_df_s1,
               aes(x = xmin, xend = xmax,
                   y = y_val, yend = y_val),
               color = "black", size = 0.52) +
  scale_fill_manual(values = c("Gaussian" = "gray50",
                               "Clayton"  = "blue",
                               "Gumbel"   = "green",
                               "Frank"    = "orange")) +
  labs(title = "Series 1 (True CP: Gray Dash | Mean_Est_CP: Red Line | True Lambda: Solid Black)",
       y = "Counts", fill = "Copula") +
  theme_minimal()

# 8.4. Plot for Series 2
p_s2 <- ggplot() +
  geom_rect(data = bg_shading,
            aes(xmin = xmin, xmax = xmax,
                ymin = -Inf, ymax = Inf, fill = fill),
            alpha = 0.15) +
  geom_line(data = final_df_sim, aes(x = time, y = S2),
            color = "darkgreen", alpha = 0.6) +
  geom_vline(xintercept = true_cps_s2,
             linetype = "dashed", color = "gray40", size = 2.5) +
  geom_vline(xintercept = mean_detected,
             color = "red", size = 0.8) +
  geom_segment(data = true_lambda_df_s2,
               aes(x = xmin, xend = xmax,
                   y = y_val, yend = y_val),
               color = "black", size = 0.52) +
  scale_fill_manual(values = c("Gaussian" = "gray50",
                               "Clayton"  = "blue",
                               "Gumbel"   = "green",
                               "Frank"    = "orange")) +
  labs(title = "Series 2 (True CP: Gray Dash | Mean_Est_CP: Red Line | True Lambda: Solid Black)",
       y = "Counts", fill = "Copula") +
  theme_minimal()

# 8.5. Plot for Series 3 (if applicable)
if (num_series==3) {
  p_s3 <- ggplot() +
    geom_rect(data = bg_shading,
              aes(xmin = xmin, xmax = xmax,
                  ymin = -Inf, ymax = Inf, fill = fill),
              alpha = 0.15) +
    geom_line(data = final_df_sim, aes(x = time, y = S3),
              color = "darkgreen", alpha = 0.6) +
    geom_vline(xintercept = true_cps_s3,
               linetype = "dashed", color = "gray40", size = 2.5) +
    geom_vline(xintercept = mean_detected,
               color = "red", size = 0.8) +
    geom_segment(data = true_lambda_df_s3,
                 aes(x = xmin, xend = xmax,
                     y = y_val, yend = y_val),
                 color = "black", size = 0.52) +
    scale_fill_manual(values = c("Gaussian" = "gray50",
                                 "Clayton"  = "blue",
                                 "Gumbel"   = "green",
                                 "Frank"    = "orange")) +
    labs(title = "Series 3 (True CP: Gray Dash | Mean_Est_CP: Red Line | True Lambda: Solid Black)",
         y = "Counts", fill = "Copula") +
    theme_minimal()
}

# Arrange the first set of plots
if (num_series==2){
  grid.arrange(p_s1, p_s2, ncol = 1,
               top="Plot for original and estimated average changepoints when we have 2 series")
} else if (num_series==3) {
  grid.arrange(p_s1, p_s2, p_s3, ncol = 1,
               top="Plot for original and estimated average changepoints when we have 3 series")
}

# =====================================================================
# 9. VISUALIZATION 2 (Post-Copula with Est Lambdas + Copula Accuracy)
# =====================================================================
# 9.1. Estimate lambdas on final_df_sim using mean_detected
est_breaks_final <- c(0, mean_detected, N)
n_est_final <- length(est_breaks_final) - 1
est_lambda_list <- list()

for (i in 1:n_est_final) {
  start_idx <- floor(est_breaks_final[i]) + 1
  end_idx   <- floor(est_breaks_final[i + 1])
  if (start_idx > end_idx) next
  regime_data <- final_df_sim[start_idx:end_idx, ]
  est_lambda_list[[i]] <- data.frame(
    xmin = start_idx,
    xmax = end_idx,
    est_s1 = mean(regime_data$S1),
    est_s2 = mean(regime_data$S2)
  )
  if (num_series == 3) {
    est_lambda_list[[i]]$est_s3 <- mean(regime_data$S3)
  }
}
est_lambda_df <- do.call(rbind, est_lambda_list)

# 9.2. Add estimated lambdas to series plots
p_s1_est <- p_s1 +
  geom_segment(data = est_lambda_df,
               aes(x = xmin, xend = xmax,
                   y = est_s1, yend = est_s1),
               color = "purple", linetype = "dashed", size = 1.2) +
  labs(title = "Series 1 (True Lambda: Solid Black | Est. Lambda: Dashed Purple)",
       subtitle = "True CP: Gray Dash | Mean Est. CP: Red Line")+
  theme(
    plot.title = element_text(size = 9, face = "bold"), # face="bold" keeps it readable while small
    plot.subtitle = element_text(size = 8)
  )

p_s2_est <- p_s2 +
  geom_segment(data = est_lambda_df,
               aes(x = xmin, xend = xmax,
                   y = est_s2, yend = est_s2),
               color = "purple", linetype = "dashed", size = 1.2) +
  labs(title = "Series 2 (True Lambda: Solid Black | Est Lambda: Dashed Purple)",
       subtitle = "True CP: Gray Dash | Mean Est. CP: Red Line")+
  theme(
    plot.title = element_text(size = 9, face = "bold"), # face="bold" keeps it readable while small
    plot.subtitle = element_text(size = 8)
  )

if (num_series == 3) {
  p_s3_est <- p_s3 +
    geom_segment(data = est_lambda_df,
                 aes(x = xmin, xend = xmax,
                     y = est_s3, yend = est_s3),
                 color = "purple", linetype = "dashed", size = 1.2) +
    labs(title = "Series 3 (True Lambda: Solid Black | Est Lambda: Dashed Purple)",
         subtitle = "True CP: Gray Dash | Mean Est. CP: Red Line")+
    theme(
      plot.title = element_text(size = 9, face = "bold"), # face="bold" keeps it readable while small
      plot.subtitle = element_text(size = 8)
    )
}

# 9.3. Copula Accuracy Tile Plot (using aggregated results)
if (exists("copula_summary")) {
  tile_data <- copula_summary %>%
    select(true_regime, true_copula, majority_detected) %>%
    pivot_longer(cols = c(true_copula, majority_detected),
                 names_to = "Type", values_to = "Copula")
  tile_data$Type <- factor(tile_data$Type,
                           levels = c("true_copula", "majority_detected"),
                           labels = c("True", "Detected"))
  tile_data$Regime <- paste0("Regime ", tile_data$true_regime)
  
  p_acc <- ggplot(tile_data, aes(x = Regime, y = Type, fill = Copula)) +
    geom_tile(color = "white", size = 1) +
    geom_text(aes(label = Copula), color = "white", fontface = "bold") +
    scale_fill_manual(values = c("Gaussian" = "gray40",
                                 "Clayton"  = "blue",
                                 "Gumbel"   = "green",
                                 "Frank"    = "orange")) +
    labs(title = "Copula Family Capture Accuracy",
         x = "", y = "") +
    theme_minimal() +
    theme(plot.title = element_text(size = 9, face = "bold"), # face="bold" keeps it readable while small, 
          panel.grid = element_blank(),
          axis.text.x = element_text(angle = 15, hjust = 1))
} else {
  p_acc <- ggplot() + annotate("text", x = 1, y = 1, label = "No copula data") + theme_void()
}

# 9.4. Print second set of plots
(final_p <- if (num_series == 2) {
  grid.arrange(p_s1_est, p_s2_est, p_acc, ncol = 1, heights = c(2, 2, 1), 
               top=paste("Plot for original vs. est. average changepoints(CP) for", n_sims, "simulation"))
} else if (num_series == 3) {
  grid.arrange(p_s1_est, p_s2_est, p_s3_est, p_acc, ncol = 1, heights = c(2, 2, 2, 2),
               top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulations."))
} )

# ggsave(filename = "my_simulation_plot.pdf", plot = final_p, width = 5, height = 12)


# =====================================================================
# 10. FINAL SUMMARY TABLES (re‑printed for convenience)
# =====================================================================
cat("\n=== TABLE 1: CHANGEPOINT DETECTION PERFORMANCE ===\n")
print(cp_metrics)
if (exists("copula_summary")) {
  cat("\n=== TABLE 2: COPULA REGIME EVALUATION (AGGREGATED OVER ALL SIMULATIONS) ===\n")
  print(copula_summary[,-1])
}
if (exists("cor_table")) {
  cat("\n=== TABLE 3: KENDALL'S TAU CORRELATION (EMPIRICAL) PER TRUE REGIME ===\n")
  print(cor_table)
}

###############################################################################
# NOTES ON OUR MODIFICATIONS
#
# (1) We now generate all n_sims datasets once and store them in a list.
#     This makes it explicit that the same datasets are used for both CP
#     detection and subsequent copula analysis.
#
# (2) Inside the loop over datasets we:
#       - run GA to detect CPs,
#       - perform copula evaluation on the same dataset using the detected CPs,
#       - compute empirical Kendall's tau for each true global regime.
#
# (3) After the loop, we aggregate:
#       - CP detection metrics (Table 1),
#       - copula evaluation per true regime, now including average log‑likelihood
#         and proportion of correct family (Table 2),
#       - Kendall's tau correlation table (averaged over simulations) for all
#         series pairs and true regimes (Table 3).
#
# (4) Visualisation remains based on a single representative dataset (first one)
#     and the mean detected CPs, exactly as in the original code.
###############################################################################


#=============================For corr ===================================================
# ---------------------------------------------------------------------
# After the simulation loop
# ---------------------------------------------------------------------
if (length(tau_true_list) > 0) {
  tau_df <- do.call(rbind, tau_true_list)
  
  # Long-format summary
  cor_table_long <- tau_df %>%
    group_by(true_regime, pair) %>%
    summarise(
      avg_tau_emp = mean(tau_emp, na.rm = TRUE),
      sd_tau_emp  = sd(tau_emp, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(true_regime, pair)
  
  print(cor_table_long)
  
  # Optional: wide format (one row per regime, columns for each pair's tau)
  if (num_series == 3) {
    cor_table_wide <- cor_table_long %>%
      pivot_wider(
        id_cols = true_regime,
        names_from = pair,
        values_from = c(avg_tau_emp, sd_tau_emp),
        names_glue = "{pair}_{.value}"
      )
    print(cor_table_wide)
  }
}

##------------------------------Saving the pliots for all simulation________________

## Saving single plot
# ggsave(filename = "my_simulation_1_plot.pdf", plot = final_p, width = 5, height = 7)
# ggsave(filename = "my_simulation_2_plot.pdf", plot = final_p, width = 5, height = 7)
# ggsave(filename = "my_simulation_3_plot.pdf", plot = final_p, width = 5, height = 7)

## saving for 3 simulation in a single plot 

# final_plots_list <- vector("list", 3)
#
# final_plots_list[[1]] <- if (num_series == 2) {
#   grid.arrange(p_s1_est, p_s2_est, p_acc, ncol = 1, heights = c(2, 2, 1),
#                top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulation"))
# } else if (num_series == 3) {
#   grid.arrange(p_s1_est, p_s2_est, p_s3_est, p_acc, ncol = 1, heights = c(2, 2, 2, 2),
#                top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulations."))
# }
#
# final_plots_list[[2]] <- if (num_series == 2) {
#   grid.arrange(p_s1_est, p_s2_est, p_acc, ncol = 1, heights = c(2, 2, 1),
#                top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulation"))
# } else if (num_series == 3) {
#   grid.arrange(p_s1_est, p_s2_est, p_s3_est, p_acc, ncol = 1, heights = c(2, 2, 2, 2),
#                top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulations."))
# }
#
# final_plots_list[[3]] <- if (num_series == 2) {
#   grid.arrange(p_s1_est, p_s2_est, p_acc, ncol = 1, heights = c(2, 2, 1),
#                top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulation"))
# } else if (num_series == 3) {
#   grid.arrange(p_s1_est, p_s2_est, p_s3_est, p_acc, ncol = 1, heights = c(2, 2, 2, 2),
#                top=paste("Plot for true vs. est. avg. CP for", n_sims, "simulations."))
# }
# grid.arrange(grobs = final_plots_list,
#                            ncol = 3,
#                            top = "Comparison of 3 Simulations")
#


# ggsave(
#   filename = "Downloads/A.pdf",
#   plot = storm_freq_plot,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on our facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 1200            # Though PDF is vector, this helps with any raster elements
# )
