
# =============================================================================
# LOAD REQUIRED LIBRARIES WITH DETAILED EXPLANATION
# =============================================================================
# WHY: Essential packages for statistical modeling, data manipulation, and visualization
# HOW: Load libraries that provide functions for copula analysis, data processing, and plotting
library(copula)       # Core copula modeling: fitting various copula families, simulation, and goodness-of-fit tests
library(VineCopula)   # Extended copula families and advanced dependence modeling techniques
library(dplyr)        # Data manipulation: filtering, grouping, summarizing with intuitive syntax
library(ggplot2)      # Visualization: creates publication-quality graphs with layered grammar
library(tidyr)        # Data reshaping: converts between wide and long formats for analysis
library(purrr)        # Functional programming: applies functions efficiently across lists and vectors
library(reshape2)     # Data melting: alternative approach for reshaping data frames
library(gridExtra)    # Plot arrangement: combines multiple ggplot objects into grid layouts
library(patchwork)    # Advanced plot composition: more flexible combination of plots
library(maps)         # Geographic data: provides world map coordinates for spatial visualization
library(ggrepel)      # Smart labeling: prevents text overlap in plots with automatic repositioning
library(viridis)      # Color scales: provides colorblind-friendly, perceptually uniform palettes
library(scales)       # Scale formatting: improves axis labels and color scale legends

# Set random seed for reproducibility - ensures consistent results across runs
# WHY: Randomization in PIT calculation and copula simulation should be reproducible
# HOW: Set seed to 123 so that same results are generated each time code is run
set.seed(123)

# =============================================================================
# DATA LOADING AND PREPROCESSING
# =============================================================================

# WHY: Load and verify the input data to ensure data quality and proper analysis
# HOW: Read CSV file and examine structure, summary statistics, and unique basins
# LOGICAL BASIS: Data verification prevents errors in subsequent analysis steps
cat("=== DATA LOADING AND VERIFICATION ===\n")

# Read the actual data
# ASSUMPTION: Data file contains columns SEASON, BASIN, Total_Storms, Major_Storms
cyclone_data <- read.csv("Total, Total_major storms.csv", stringsAsFactors = FALSE)

# Verify data structure to ensure proper loading
cat("Data Structure (first 6 rows):\n")
print(head(cyclone_data))
cat("\nData Summary (statistical overview):\n")
print(summary(cyclone_data))
cat("\nBasins in dataset (spatial coverage):\n")
print(unique(cyclone_data$BASIN))

# Define basins for analysis - these represent major tropical cyclone regions globally
# WHY: Focus on basins with sufficient data and scientific relevance
basins <- c("Eastern North Pacific", "North Atlantic", "Northern Indian", 
            "Southern Indian", "Southern Pacific", "Western North Pacific")

# Define SINGLE change point at 2000 based on climate shift literature
# SCIENTIFIC RATIONALE: Year 2000 marks recognized climate regime shift in tropical cyclone behavior
# HOW: Split data into two regimes: pre-2000 and post-2000
change_point <- 2000
regime_names <- c("1980-1999", "2000-2024")

# change_point <- c(1987,1992,2005,2011,2019)
# regime_names <- c("1980-1986", "1987-1991", "1992-2004", "2005-2010", "2011-2018", "2019-2024")

cat("\nChange point analysis setup:\n")
cat("Single change point at:", change_point, "\n")
cat("Regimes:", paste(regime_names, collapse = " and "), "\n")

# =============================================================================
# DATA PREPARATION BY REGIME
# =============================================================================

# WHY: Organize data into climate regimes for separate analysis to capture non-stationarity
# HOW: Assign each year to a regime based on change point and extract total storms
# LOGICAL BASIS: Climate systems exhibit regime-like behavior that affects cyclone patterns
cat("\n=== DATA PREPARATION BY REGIME ===\n")

# Add regime classification to the data
# METHOD: Use cut() function to bin years into pre-2000 and post-2000 periods
cyclone_data$regime <- cut(cyclone_data$SEASON,
                           breaks = c(-Inf, change_point, Inf),
                           labels = regime_names)

# Verify regime assignment
cat("Regime distribution (number of years per regime):\n")
print(table(cyclone_data$regime))

# Create a nested list to store data for each basin and regime
# STRUCTURE: basin_regime_data$basin_name$regime_name -> vector of storm counts
basin_regime_data <- list()

for(basin in basins) {
  basin_data <- cyclone_data %>% filter(BASIN == basin)
  
  # Split data by regime using the assigned regime labels
  regime_split <- split(basin_data, basin_data$regime)  
  # "1980-1986", "1987-1991", "1992-2004", "2005-2010", "2011-2018", "2019-2024"
  basin_regime_data[[basin]] <- list(
    `1980-1999` = regime_split$`1980-1999`$Total_Storms,
    `2000-2024` = regime_split$`2000-2024`$Total_Storms
    
    # `1980-1986` = regime_split$`1980-1986`$Total_Storms,
    # `1987-1991` = regime_split$`1987-1991`$Total_Storms,
    # `1992-2004` = regime_split$`1992-2004`$Total_Storms,
    # `2005-2010` = regime_split$`2005-2010`$Total_Storms,
    # `2011-2018` = regime_split$`2011-2018`$Total_Storms,
    # `2019-2024` = regime_split$`2019-2024`$Total_Storms
  )
}

# Print comprehensive summary of data by basin and regime
# WHY: Understand data availability and basic statistics before modeling
cat("\nDetailed data summary by basin and regime:\n")
for(basin in basins) {
  cat("\n", basin, ":\n")
  for(regime in regime_names) {
    data_vec <- basin_regime_data[[basin]][[regime]]
    if(length(data_vec) > 0) {
      cat("  ", regime, ": n =", length(data_vec), 
          ", mean =", round(mean(data_vec), 2),
          ", sd =", round(sd(data_vec), 2),
          ", min =", min(data_vec),
          ", max =", max(data_vec), "\n")
    } else {
      cat("  ", regime, ": No data available\n")
    }
  }
}

# =============================================================================
# MARGINAL DISTRIBUTION ESTIMATION - POISSON FOR TOTAL STORMS
# =============================================================================

# WHY: Estimate Poisson parameters for total storms in each basin and regime
# MATHEMATICAL BASIS: Storm counts are discrete events well-modeled by Poisson distribution
# HOW: Calculate lambda (rate parameter) as sample mean for each basin-regime combination
cat("\n=== MARGINAL PARAMETER ESTIMATION (POISSON) ===\n")

marginal_parameters <- list()

for(basin in basins) {
  marginal_parameters[[basin]] <- list()
  
  for(regime in regime_names) {
    storm_data <- basin_regime_data[[basin]][[regime]]
    
    if(length(storm_data) > 0) {
      # Estimate Poisson lambda (mean storm count) - maximum likelihood estimator
      lambda_est <- mean(storm_data)
      n_years <- length(storm_data)
      total_storms <- sum(storm_data)
      
      marginal_parameters[[basin]][[regime]] <- list(
        lambda = lambda_est,
        n_years = n_years,
        total_storms = total_storms,
        variance = var(storm_data)
      )
      
      cat(basin, "-", regime, ": λ =", round(lambda_est, 3), 
          "(n =", n_years, ", total =", total_storms, ")\n")
    } else {
      marginal_parameters[[basin]][[regime]] <- list(
        lambda = NA,
        n_years = 0,
        total_storms = 0,
        variance = NA
      )
      cat(basin, "-", regime, ": Insufficient data for parameter estimation\n")
    }
  }
}

# =============================================================================
# PROBABILITY INTEGRAL TRANSFORM (PIT) FOR DISCRETE DATA - THEORETICAL FOUNDATION
# =============================================================================

#' Calculate PIT values for Poisson-distributed count data
#' 
#' WHY PIT IS NEEDED: Copulas require uniformly distributed marginal inputs on [0,1] scale
#' PROBLEM WITH DISCRETE DATA: Raw counts are discrete, but copulas need continuous uniforms
#' SOLUTION: Use randomized quantile transformation (RQT) for discrete distributions
#' 
#' MATHEMATICAL BASIS: For discrete variable X with CDF F, the PIT is defined as:
#'   U = F(X-1) + V * [F(X) - F(X-1)]
#'   where V ~ Uniform(0,1) provides the randomization
#' 
#' SCIENTIFIC JUSTIFICATION: This approach:
#'   1. Transforms discrete counts to continuous uniform scale
#'   2. Preserves the dependence structure between variables
#'   3. Allows application of continuous copula theory to discrete data
#' 
#' KEY CITATIONS:
#'   - Ruschendorf, L. (2009). On the distributional transform, Sklar's theorem,...
#'   - Genest, C., & Nešlehová, J. (2007). A primer on copulas for count data.
#'   - Smith, M. (2015). Copula modeling of dependence in multivariate count data.
#' 
#' HOW IT WORKS IN THIS CONTEXT:
#'   1. For each storm count, calculate Poisson CDF value
#'   2. Add uniform randomization to handle discrete nature
#'   3. Result is continuous uniform variable suitable for copula analysis
# calculate_poisson_pit <- function(counts, lambda) {
#   pit_values <- numeric(length(counts))
#   
#   for(i in 1:length(counts)) {
#     k <- counts[i]
#     
#     # For discrete data, PIT is randomized between F(k-1) and F(k)
#     # where F is the Poisson CDF
#     # This is the "distributional transform" for discrete variables
#     if(k == 0) {
#       lower <- 0  # F(-1) = 0 by definition
#     } else {
#       lower <- ppois(k - 1, lambda)  # F(k-1)
#     }
#     upper <- ppois(k, lambda)        # F(k)
#     
#     # Random uniform draw between lower and upper
#     # This randomization makes the transform continuous and uniformly distributed
#     pit_values[i] <- runif(1, lower, upper)
#   }
#   
#   return(pit_values)
# }

calculate_poisson_pit <- function(counts, lambda) {
  pit_values <- numeric(length(counts))
  
  for(i in 1:length(counts)) {
    k <- counts[i]
    
    # For discrete data, PIT is randomized between F(k-1) and F(k)
    # where F is the Poisson CDF
    if(k == 0) {
      lower <- 0
    } else {
      lower <- ppois(k - 1, lambda)
    }
    upper <- ppois(k, lambda)
    
    # Random uniform draw between lower and upper
    pit_values[i] <- runif(1, lower, upper)
  }
  
  return(pit_values)
 }

# =============================================================================
# BIVARIATE COPULA ANALYSIS BY REGIME
# =============================================================================

# WHY: Model spatial dependence between basins separately for each climate regime
# SCIENTIFIC RATIONALE: Climate regimes affect teleconnections between ocean basins
# HOW: Fit multiple copula families to PIT-transformed data for each regime and basin pair
# METHODOLOGICAL APPROACH: Compare four Archimedean copula families + Gaussian copula
cat("\n=== BIVARIATE COPULA ANALYSIS BY REGIME ===\n")

# Generate all possible basin pairs for analysis
# WHY: Examine all possible spatial relationships between cyclone basins
basin_pairs <- combn(basins, 2, simplify = FALSE)

# Initialize comprehensive results storage
# STRUCTURE: copula_results$pair_name$regime_name -> detailed results
copula_results <- list()

cat("Total basin pairs to analyze:", length(basin_pairs), "\n")

for(pair in basin_pairs) {
  basin1 <- pair[1]
  basin2 <- pair[2]
  
  cat("\nAnalyzing pair:", basin1, "vs", basin2, "\n")
  cat("----------------------------------------\n")
  
  # Initialize results for this pair across both regimes
  pair_name <- paste(basin1, "vs", basin2, sep = "_")
  copula_results[[pair_name]] <- list()
  
  for(regime in regime_names) {
    cat("  Regime:", regime, "\n")
    
    # Get data for both basins in this regime
    data1 <- basin_regime_data[[basin1]][[regime]]
    data2 <- basin_regime_data[[basin2]][[regime]]
    
    # Check if we have enough data for both basins in this regime
    # REQUIREMENT: Minimum 5 years of concurrent data for stable estimation
    if(length(data1) < 5 || length(data2) < 5) {
      cat("    Insufficient data for copula fitting (n < 5)\n")
      copula_results[[pair_name]][[regime]] <- list(
        success = FALSE,
        message = "Insufficient data: less than 5 years of concurrent data"
      )
      next
    }
    
    # Ensure we have the same number of years (should be the case by regime definition)
    n_common <- min(length(data1), length(data2))
    data1_common <- data1[1:n_common]
    data2_common <- data2[1:n_common]
    
    # Get lambda parameters for this regime
    lambda1 <- marginal_parameters[[basin1]][[regime]]$lambda
    lambda2 <- marginal_parameters[[basin2]][[regime]]$lambda
    
    # Calculate PIT values for both basins using randomized quantile transform
    # WHY: Transform discrete counts to continuous uniform [0,1] for copula analysis
    pit1 <- calculate_poisson_pit(data1_common, lambda1)
    pit2 <- calculate_poisson_pit(data2_common, lambda2)
    
    # Create PIT matrix for copula analysis
    pit_matrix <- cbind(pit1, pit2)
    colnames(pit_matrix) <- c(basin1, basin2)
    
    # Calculate empirical correlations on PIT values
    # WHY: Compare model-based dependence with empirical measures
    pearson_empirical <- cor(pit1, pit2, method = "pearson")   # Linear correlation
    #kendall_empirical <- cor(pit1, pit2, method = "kendall")   # Rank correlation
    kendall_empirical <- cor(data1, data2, method = "kendall")   # Rank correlation
    #kendall_original_data <- cor(data1, data2, method = "kendall")   # Rank correlation
    kendall_test <- cor.test(data1, data2, method = "kendall")
    kendall_empirical_pvalue <- kendall_test$p.value
    
    # Fit different copula families to capture various dependence structures
    copula_fits <- list()
    
    # Gaussian and Frank have natural bounds; you can also set them explicitly:
    # Gaussian: lower = -1, upper = 1
    # Frank: lower = -Inf, upper = Inf (default)
    
    # 1. Gaussian copula - symmetric dependence, no tail dependence
    # USAGE: Good for general symmetric dependence without extreme value focus
    copula_fits$gaussian <- tryCatch({
      fitCopula(normalCopula(dim = 2), pit_matrix, method = "ml")
    }, error = function(e) NULL)
    
    # 2. Clayton copula - lower tail dependence, asymmetric
    # USAGE: Captures dependence during low-activity periods
    copula_fits$clayton <- tryCatch({
      fitCopula(claytonCopula(dim = 2), pit_matrix, method = "ml",
                lower = 0,        # forces θ ≥ 0
                upper = Inf)      # no upper bound
    }, error = function(e) NULL)
    
    # 3. Gumbel copula - upper tail dependence, asymmetric  
    # USAGE: Captures dependence during high-activity (extreme) periods
    copula_fits$gumbel <- tryCatch({
      fitCopula(gumbelCopula(dim = 2), pit_matrix, method = "ml",
                lower = 1,        # forces θ ≥ 1
                upper = Inf)      # no upper bound
    }, error = function(e) NULL)
    
    # 4. Frank copula - symmetric dependence, no tail dependence
    # USAGE: Good alternative to Gaussian with different dependence structure
    copula_fits$frank <- tryCatch({
      fitCopula(frankCopula(dim = 2), pit_matrix, method = "ml")
    }, error = function(e) NULL)
    
    # Remove failed fits (common with small sample sizes or boundary cases)
    copula_fits <- copula_fits[!sapply(copula_fits, is.null)]
    
    if(length(copula_fits) == 0) {
      cat("    All copula fits failed for this regime (numerical instability)\n")
      copula_results[[pair_name]][[regime]] <- list(
        success = FALSE,
        message = "All copula fits failed due to numerical issues"
      )
      next
    }
    
    # Select best copula based on maximum log-likelihood
    # WHY: Standard model selection criterion for parametric models
    log_liks <- sapply(copula_fits, logLik)
    best_copula_name <- names(which.max(log_liks))
    best_copula <- copula_fits[[best_copula_name]]
    
    # Calculate Kendall's tau from copula parameter
    # WHY: Convert copula parameter to interpretable dependence measure
    theta <- best_copula@copula@parameters
    if(best_copula_name == "gaussian") {
      tau <- 2 * asin(theta) / pi  # Conversion for Gaussian copula
    } else if(best_copula_name == "clayton") {
      tau <- theta / (theta + 2)   # Conversion for Clayton copula
    } else if(best_copula_name == "gumbel") {
      tau <- 1 - 1/theta           # Conversion for Gumbel copula
    } else if(best_copula_name == "frank") {
      # Use approximation for Frank copula's Kendall's tau
      tau <- ifelse(theta == 0, 0, 1 - 4/theta * (1 - copula::debye1(theta)))
    } else {
      tau <- NA
    }
    
    #_____________________________________________________________________________________________________
    #____________________p values for copula kindels______________Start
    #_____________________________________________________________________________________________________
    # --- After best copula is selected and tau is computed ---
    
    # Compute p-value for the copula-derived Kendall's tau
    # The null hypothesis is independence: 
    #   Gaussian & Frank: theta = 0   => tau = 0
    #   Clayton: theta = 0           => tau = 0
    #   Gumbel:  theta = 1           => tau = 0
    # We use a Wald test with delta method to get SE(tau) and its p-value.
    
    tau_pvalue <- NA  # default if computation fails
    
    if (!is.null(best_copula) && !is.na(theta)) {
      
      # Get parameter estimate and standard error
      theta_hat <- coef(best_copula)
      theta_se <- tryCatch(sqrt(vcov(best_copula)[1,1]), error = function(e) NA)
      
      if (!is.na(theta_se) && theta_se > 0) {
        
        # Set null value according to copula family
        null_theta <- switch(best_copula_name,
                             "gaussian" = 0,
                             "clayton"  = 0,
                             "gumbel"   = 1,
                             "frank"    = 0,
                             NA)
        
        if (!is.na(null_theta)) {
          # Wald z-score for the parameter
          z_theta <- (theta_hat - null_theta) / theta_se
          p_value_theta <- 2 * (1 - pnorm(abs(z_theta)))
          
          # --- Delta method for Kendall's tau ---
          # Derivative of tau w.r.t theta at the estimate
          d_tau_dtheta <- switch(best_copula_name,
                                 "gaussian" = 2 / (pi * sqrt(1 - theta_hat^2)),
                                 "clayton"  = 2 / (theta_hat + 2)^2,
                                 "gumbel"   = 1 / theta_hat^2,
                                 "frank"    = {
                                   # Numerical derivative because debye1 is complicated
                                   eps <- 1e-6
                                   tau_plus <- 1 - 4/(theta_hat+eps) * (1 - copula::debye1(theta_hat+eps))
                                   tau_minus <- 1 - 4/(theta_hat-eps) * (1 - copula::debye1(theta_hat-eps))
                                   (tau_plus - tau_minus) / (2*eps)
                                 },
                                 0)
          
          # Standard error of tau via delta method
          tau_se <- abs(d_tau_dtheta) * theta_se
          
          # Wald test for tau (null = 0, except Gumbel where tau=0 when theta=1)
          null_tau <- ifelse(best_copula_name == "gumbel", 0, 0)  # always 0 for all families under independence
          z_tau <- (tau - null_tau) / tau_se
          tau_pvalue <- 2 * (1 - pnorm(abs(z_tau)))
        }
      }
    }
    #_____________________________________________________________________________________________________
    #____________________p values for copula kindels______________End
    #_____________________________________________________________________________________________________
    
    
    
    # Simulate from fitted copula to validate dependence structure
    # WHY: Check if simulated data reproduces empirical dependence patterns
    set.seed(123)  # For reproducible simulation
    n_sim <- 10000  # Large sample for stable correlation estimation
    U_sim <- rCopula(n_sim, best_copula@copula)
    pearson_simulated <- cor(U_sim[,1], U_sim[,2], method = "pearson")
    
    # Goodness-of-fit test for copula selection
    # WHY: Statistical validation of copula family appropriateness
    gof_result <- tryCatch({
      gofCopula(best_copula@copula, pit_matrix, N = 50)  # Bootstrap-based test
    }, error = function(e) {
      list(p.value = NA)  # Handle cases where test fails
    })
    
    # Store comprehensive results for this regime
    copula_results[[pair_name]][[regime]] <- list(
      success = TRUE,
      pit_matrix = pit_matrix,
      best_copula = best_copula,
      best_copula_name = best_copula_name,
      parameter = theta,
      kendalls_tau = tau,
      kendalls_tau_pvalue = tau_pvalue,                     # NEW: p-value for copula tau
      #kendall_original_data = kendall_original_data,
      kendall_empirical = kendall_empirical,
      kendall_empirical_pvalue = kendall_empirical_pvalue,  # NEW: p-value for original tau
      pearson_empirical = pearson_empirical,
      pearson_simulated = pearson_simulated,
      log_likelihood = as.numeric(logLik(best_copula)),
      gof_pvalue = gof_result$p.value,
      n_years = n_common,
      lambda1 = lambda1,
      lambda2 = lambda2,
      raw_data1 = data1_common,
      raw_data2 = data2_common
    )
    
    # Print detailed results for this regime
    cat("    Best copula:", best_copula_name, "\n")
    cat("    Parameter (θ):", round(theta, 3), "\n")
    cat("    Kendall's τ (model):", round(tau, 3), "\n")
    cat("    Kendall's τ (empirical):", round(kendall_empirical, 3), "\n")
    cat("    Pearson r (empirical):", round(pearson_empirical, 3), "\n")
    cat("    Pearson r (simulated):", round(pearson_simulated, 3), "\n")
    cat("    Log-likelihood:", round(logLik(best_copula), 3), "\n")
    cat("    GOF p-value:", round(gof_result$p.value, 4), "\n")
    cat("    Sample size:", n_common, "years\n")
  }
}

# =============================================================================
# COMPREHENSIVE RESULTS SUMMARY BY REGIME
# =============================================================================

cat("\n=== COMPREHENSIVE RESULTS SUMMARY BY REGIME ===\n")

# Create summary tables for each regime for easy comparison
results_summary_by_regime <- list()

for(regime in regime_names) {
  cat("\n---", regime, "---\n")
  
  # Initialize data frame for this regime's summary
  regime_summary <- data.frame(
    Basin1 = character(),
    Basin2 = character(),
    Best_Copula = character(),
    Parameter = numeric(),
    Kendalls_Tau = numeric(),
    #kendall_original_data = numeric(),
    Kendall_Empirical = numeric(),
    Pearson_Empirical = numeric(),
    Pearson_Simulated = numeric(),
    LogLikelihood = numeric(),
    GOF_pvalue = numeric(),
    Sample_Size = numeric(),
    stringsAsFactors = FALSE
  )
  
  # Compile results for all pairs in this regime
  for(pair_name in names(copula_results)) {
    pair_result <- copula_results[[pair_name]][[regime]]
    
    if(!is.null(pair_result) && pair_result$success) {
      # Extract basin names from pair name
      basins_split <- strsplit(pair_name, "_vs_")[[1]]
      
      regime_summary <- rbind(regime_summary, data.frame(
        Basin1 = basins_split[1],
        Basin2 = basins_split[2],
        Best_Copula = pair_result$best_copula_name,
        Parameter = round(pair_result$parameter, 3),
        Kendalls_Tau = round(pair_result$kendalls_tau, 3),
        Kendalls_Tau_pvalue = format.pval(pair_result$kendalls_tau_pvalue, digits = 4), # NEW
        #kendall_original_data = round(pair_result$kendall_original_data, 3),
        Kendall_Orig = round(pair_result$kendall_empirical, 3),
        Kendall_Orig_pvalue = format.pval(pair_result$kendall_empirical_pvalue, digits = 4), # NEW
        Delta_Tau = round(pair_result$kendall_empirical, 3) - round(pair_result$kendalls_tau, 3),
        #Pearson_Empirical = round(pair_result$pearson_empirical, 3),
        #Pearson_Simulated = round(pair_result$pearson_simulated, 3),
        LogLikelihood = round(pair_result$log_likelihood, 3),
        GOF_pvalue = round(pair_result$gof_pvalue, 4)
        #Sample_Size = pair_result$n_years
      ))
    }
  }
  
  results_summary_by_regime[[regime]] <- regime_summary
  
  # Print summary for this regime
  if(nrow(regime_summary) > 0) {
    cat("Successful pairs:", nrow(regime_summary), "out of", length(basin_pairs), "\n")
    print(regime_summary)
  } else {
    cat("No successful copula fits for this regime\n")
  }
}

# write.csv(results_summary_by_regime$`1980-1999`, "results_summary_by_regime1_cp.csv", row.names = TRUE)
# write.csv(results_summary_by_regime$`2000-2024`, "results_summary_by_regime2_cp.csv", row.names = TRUE)
# 
# library(readr)
# write_csv(results_summary_by_regime, "results_summary_by_regime_cp.csv")

# =============================================================================
# VISUALIZATION 1: STORM FREQUENCY BY BASIN AND REGIME
# =============================================================================

cat("\n=== STORM FREQUENCY VISUALIZATION ===\n")

# Create comprehensive data for storm frequency plot
# WHY: Visualize how average storm counts changed between regimes
storm_freq_data <- data.frame()
for(basin in basins) {
  for(regime in regime_names) {
    params <- marginal_parameters[[basin]][[regime]]
    if(params$n_years > 0) {
      storm_freq_data <- rbind(storm_freq_data, data.frame(
        Basin = basin,
        Regime = regime,
        Lambda = params$lambda,
        Years = params$n_years,
        Total_Storms = params$total_storms,
        Variance = params$variance
      ))
    }
  }
}

# Create enhanced storm frequency plot with regime comparison
storm_freq_plot <- ggplot(storm_freq_data, aes(x = Regime, y = Lambda, fill = Regime)) +
  geom_col(alpha = 0.8, position = position_dodge(width = 0.9)) +
  # geom_errorbar(aes(ymin = Lambda - sqrt(Variance)/sqrt(Years), 
  #                   ymax = Lambda + sqrt(Variance)/sqrt(Years)),
  #               width = 0.2, position = position_dodge(width = 0.9)) +
  geom_text(aes(label = paste0(round(Lambda, 1))), 
            vjust = -0.5, size = 3, fontface = "bold", position = position_dodge(width = 0.9)) +
  geom_text(aes(label = paste0("n=", Years), y = 0.05 * max(storm_freq_data$Lambda, na.rm = TRUE)), 
            size = 2.5, color = "white", fontface = "bold", position = position_dodge(width = 0.9)) +
  facet_wrap(~ Basin, ncol = 3, scales = "free_y") +
  labs(
    title = "Evolution of Average Tropical Cyclone Counts Across Climate Regimes",
    subtitle = paste(#"Bars show Poisson rate parameter λ with standard error bars,",
                     "numbers show sample size (n) and average count"),
    y = "Average Storm Count (λ)",
    x = "Climate Regime",
    caption = paste("Change point at 2000 based on climate regime shift analysis.") #, "Error bars show standard error of the mean.")
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    strip.text = element_text(face = "bold", size = 9)
  ) +
  scale_fill_manual(values = c("#1f77b4", "#ff7f0e" )) +  # Blue and orange for pre/post 2000
  #scale_fill_manual(values = c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", )) +
  # scale_fill_manual(values = c("black","blue","green","red","white","yellow", )) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)))  # Add space for labels

print(storm_freq_plot)

# #  Saving as pdf for overleaf (C:/Users/m1hossai/OneDrive - Old Dominion University/m1hossai/Research 2nd Chapter/Ideas/Biveriate copula/ Paper for Bivariate copula with changepoints integration for Tropical Cyclone data/Results with CP 2000/)
# ggsave(
#   filename = "Downloads/A.pdf", 
#   plot = storm_freq_plot,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )


# =============================================================================
# VISUALIZATION 2: KENDALL'S TAU HEATMAP BY REGIME - IMPROVED DISPLAY
# =============================================================================

cat("\n=== KENDALL'S TAU HEATMAPS BY REGIME ===\n")

# Create Kendall's tau matrices for each regime
tau_matrices <- list()
heatmap_plots <- list()

for(regime in regime_names) {
  cat("Creating heatmap for:", regime, "\n")
  
  # Initialize matrix with NA values
  tau_matrix <- matrix(NA, nrow = length(basins), ncol = length(basins))
  rownames(tau_matrix) <- basins
  colnames(tau_matrix) <- basins
  
  # Fill diagonal with 1 (perfect correlation with self)
  diag(tau_matrix) <- 1
  
  # Fill off-diagonal with Kendall's tau values from copula results
  for(i in 1:length(basins)) {
    for(j in 1:length(basins)) {
      if(i != j) {
        pair_name1 <- paste(basins[i], "vs", basins[j], sep = "_")
        pair_name2 <- paste(basins[j], "vs", basins[i], sep = "_")
        
        # Check both possible pair naming conventions
        if(pair_name1 %in% names(copula_results)) {
          pair_result <- copula_results[[pair_name1]][[regime]]
          if(!is.null(pair_result) && pair_result$success) {
            tau_matrix[i,j] <- pair_result$kendalls_tau
          }
        } else if(pair_name2 %in% names(copula_results)) {
          pair_result <- copula_results[[pair_name2]][[regime]]
          if(!is.null(pair_result) && pair_result$success) {
            tau_matrix[i,j] <- pair_result$kendalls_tau
          }
        }
      }
    }
  }
  
  tau_matrices[[regime]] <- tau_matrix
  
  # Convert to long format for ggplot
  tau_melted <- melt(tau_matrix)
  colnames(tau_melted) <- c("Basin1", "Basin2", "Kendalls_Tau")
  
  # Create enhanced heatmap with better visualization
  tau_heatmap <- ggplot(tau_melted, aes(x = Basin1, y = Basin2, fill = Kendalls_Tau)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(Kendalls_Tau), "NA", 
                                 ifelse(Basin1 == Basin2, "", round(Kendalls_Tau, 3)))), 
              color = "black", size = 3.5, fontface = "bold") +
    scale_fill_gradient2(low = "blue", mid = "white", high = "red", 
                         midpoint = 0, limits = c(-1, 1), name = "Kendall's τ",
                         na.value = "gray90",
                         labels = scales::number_format(accuracy = 0.1)) +
    labs(title = paste("Spatial Dependence Matrix -", regime),
         subtitle = "Kendall's Tau values showing dependence strength between basins",
         x = "Basin", y = "Basin") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5),
      legend.position = "right"
    ) +
    coord_fixed(ratio = 1)  # Square aspect ratio for proper heatmap display
  
  heatmap_plots[[regime]] <- tau_heatmap
  
  # Print each heatmap individually
  print(tau_heatmap)
  cat("Heatmap created for", regime, "\n\n")
}

heatmap_plots$`1980-1999`
heatmap_plots$`2000-2024`

# =======================================lower right triangle values only in the Heatmap plot===================
cat("\n=== KENDALL'S TAU HEATMAPS BY REGIME ===\n")

tau_matrices   <- list()
heatmap_plots  <- list()

for (regime in regime_names) {
  cat("Creating heatmap for:", regime, "\n")
  
  # Initialize matrix with NA
  tau_matrix <- matrix(NA, nrow = length(basins), ncol = length(basins))
  rownames(tau_matrix) <- basins
  colnames(tau_matrix) <- basins
  
  # Diagonal = 1
  diag(tau_matrix) <- 1
  
  # Fill off-diagonals from copula_results
  for (i in 1:length(basins)) {
    for (j in 1:length(basins)) {
      if (i != j) {
        pair_name1 <- paste(basins[i], "vs", basins[j], sep = "_")
        pair_name2 <- paste(basins[j], "vs", basins[i], sep = "_")
        
        if (pair_name1 %in% names(copula_results)) {
          pair_result <- copula_results[[pair_name1]][[regime]]
          if (!is.null(pair_result) && pair_result$success) {
            tau_matrix[i, j] <- pair_result$kendalls_tau
          }
        } else if (pair_name2 %in% names(copula_results)) {
          pair_result <- copula_results[[pair_name2]][[regime]]
          if (!is.null(pair_result) && pair_result$success) {
            tau_matrix[i, j] <- pair_result$kendalls_tau
          }
        }
      }
    }
  }
  
  tau_matrices[[regime]] <- tau_matrix
  
  # ========= NEW PART: keep the *other* triangle (mirror of previous) =========
  tau_matrix_plot <- tau_matrix
  
  # Previously we did: lower.tri(..., diag = TRUE) <- NA
  # Now we do the opposite: remove the upper triangle + diagonal
  tau_matrix_plot[upper.tri(tau_matrix_plot, diag = TRUE)] <- NA
  
  # Long format
  tau_melted <- melt(tau_matrix_plot)
  colnames(tau_melted) <- c("Basin1", "Basin2", "Kendalls_Tau")
  
  tau_melted$Basin1 <- factor(tau_melted$Basin1, levels = basins)
  tau_melted$Basin2 <- factor(tau_melted$Basin2, levels = basins)
  
  # ========= HEATMAP WITH LEGEND IN BLANK TRIANGLE =========
  tau_heatmap <- ggplot(tau_melted, aes(x = Basin1, y = Basin2, fill = Kendalls_Tau)) +
    geom_tile(color = "white", linewidth = 0.5, na.rm = FALSE) +
    geom_text(
      aes(label = ifelse(is.na(Kendalls_Tau), "", round(Kendalls_Tau, 3))),
      color = "black", size = 3.5, fontface = "bold"
    ) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = 0, limits = c(-1, 1), name = "Kendall's τ",
      na.value = NA,
      labels = scales::number_format(accuracy = 0.1)
    ) +
    labs(
      title = paste("Spatial Dependence Matrix -", regime),
      subtitle = "Copula Kendall's Tau values",
      x = "Basin", y = "Basin"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
      axis.text.y = element_text(size = 9),
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5),
      
      # Put legend **inside** the blank triangular area
      legend.position = c(0.15, 0.81),        # (x, y) in [0,1] panel coords
      legend.justification = c(0, 1),
      legend.background = element_rect(fill = "white", color = "grey80"),
      legend.box.background = element_blank()
    ) +
    coord_fixed(ratio = 1)
  
  heatmap_plots[[regime]] <- tau_heatmap
  
  print(tau_heatmap)
  cat("Heatmap created for", regime, "\n\n")
}

heatmap_plots$`1980-1999`
heatmap_plots$`2000-2024`

# #  Saving as pdf for overleaf (C:/Users/m1hossai/OneDrive - Old Dominion University/m1hossai/Research 2nd Chapter/Ideas/Biveriate copula/ Paper for Bivariate copula with changepoints integration for Tropical Cyclone data/Results with CP 2000/)
# ggsave(
#   filename = "Downloads/Copula_tau_1980-1999.pdf", 
#   plot = heatmap_plots$`1980-1999`,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )

# #  Saving as pdf for overleaf (C:/Users/m1hossai/OneDrive - Old Dominion University/m1hossai/Research 2nd Chapter/Ideas/Biveriate copula/ Paper for Bivariate copula with changepoints integration for Tropical Cyclone data/Results with CP 2000/)
# ggsave(
#   filename = "Downloads/Copula_tau_2000-2024.pdf", 
#   plot = heatmap_plots$`2000-2024`,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )



# heatmap_plots$`1980-1986`
# heatmap_plots$`1987-1991`
# heatmap_plots$`1992-2004`
# heatmap_plots$`2005-2010`
# heatmap_plots$`2011-2018`
# heatmap_plots$`2019-2024`


# ggsave(
#   filename = "tau_heatmap_1980-1999.pdf",  # name of the file
#   plot     = heatmap_plots$`1980-1999`,                      # your ggplot object
#   width    = 18,                         # width in cm (good for \textwidth)
#   height   = 18,                         # adjust as you like
#   units    = "cm",
#   device   = cairo_pdf                  # or just "pdf" if cairo not installed
# )
# ggsave(
#   filename = "tau_heatmap_2000-2024.pdf",  # name of the file
#   plot     = heatmap_plots$`2000-2024`,                      # your ggplot object
#   width    = 18,                         # width in cm (good for \textwidth)
#   height   = 18,                         # adjust as you like
#   units    = "cm",
#   device   = cairo_pdf                  # or just "pdf" if cairo not installed
# )
# ================================= Single heatmap for both regime ======================
library(ggplot2)

## --- Choose the two regimes ---
regime1 <- "1980-1999"
regime2 <- "2000-2024"

tau1 <- tau_matrices[[regime1]]
tau2 <- tau_matrices[[regime2]]

# basic checks
stopifnot(all(dim(tau1) == dim(tau2)))
basins <- rownames(tau1)
n <- length(basins)

## --- Prepare cell info for the LOWER-RIGHT triangle only (i > j) ---
cells <- expand.grid(i = 1:n, j = 1:n)

# Keep only lower-right part relative to the diagonal (i > j)
cells <- subset(cells, i > j)

cells$Basin1 <- basins[cells$i]
cells$Basin2 <- basins[cells$j]
cells$tau1   <- tau1[cbind(cells$i, cells$j)]
cells$tau2   <- tau2[cbind(cells$i, cells$j)]
cells$cell_id <- paste(cells$Basin1, cells$Basin2, sep = "_")

## --- Build triangle polygons: top-left = regime1, bottom-right = regime2 ---

triangles <- do.call(
  rbind,
  lapply(seq_len(nrow(cells)), function(k) {
    i  <- cells$i[k]
    j  <- cells$j[k]
    id <- cells$cell_id[k]
    t1 <- cells$tau1[k]
    t2 <- cells$tau2[k]
    
    # skip if both are NA
    if (is.na(t1) && is.na(t2)) return(NULL)
    
    x_left   <- i - 0.5
    x_right  <- i + 0.5
    y_bottom <- j - 0.5
    y_top    <- j + 0.5
    
    # Triangle 1 (top-left) for regime1
    tri1 <- data.frame(
      x = c(x_left, x_left, x_right),
      y = c(y_bottom, y_top, y_top),
      value  = t1,
      regime = regime1,
      cell_id = id
    )
    
    # Triangle 2 (bottom-right) for regime2
    tri2 <- data.frame(
      x = c(x_left, x_right, x_right),
      y = c(y_bottom, y_bottom, y_top),
      value  = t2,
      regime = regime2,
      cell_id = id
    )
    
    rbind(tri1, tri2)
  })
)

# drop triangles where value is NA
triangles <- triangles[!is.na(triangles$value), ]

## --- Text labels (one in each half of the cell) ---

# label positions for regime1 (top-left)
text1 <- subset(cells, !is.na(tau1))
text1 <- transform(
  text1,
  x = i - 0.2,
  y = j + 0.2,
  label = round(tau1, 2),
  regime = regime1
)

# label positions for regime2 (bottom-right)
text2 <- subset(cells, !is.na(tau2))
text2 <- transform(
  text2,
  x = i + 0.2,
  y = j - 0.2,
  label = round(tau2, 2),
  regime = regime2
)

text_df <- rbind(text1, text2)

## --- Plot: lower-right triangle kept, legend in upper-left blank area ---

p_tri <- ggplot() +
  # two triangles per cell
  geom_polygon(
    data = triangles,
    aes(x = x, y = y,
        group = interaction(cell_id, regime),
        fill = value),
    color = "white", linewidth = 0.3
  ) +
  # text labels in each half
  geom_text(
    data = text_df,
    aes(x = x, y = y, label = label),
    size = 3, fontface = "bold"
  ) +
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red",
    midpoint = 0, limits = c(-1, 1),
    name = "Kendall's τ",
    labels = scales::number_format(accuracy = 0.1),
    na.value = NA
  ) +
  scale_x_continuous(
    breaks = 1:n,
    labels = basins,
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    breaks = 1:n,
    labels = basins,
    expand = expansion(mult = 0)
  ) +
  coord_fixed() +
  labs(
    title = "Spatial Dependence Matrix (Two Regimes, Diagonal-Split Cells)",
    subtitle = paste0(
      "Lower-right (right-angle) region only\n",
      "Top-left triangle: ", regime1, "   |   Bottom-right triangle: ", regime2
    ),
    x = "Basin", y = "Basin"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
    plot.subtitle = element_text(size = 9, hjust = 0.5),
    # Legend in the upper-left blank triangular region
    legend.position = c(0.2, 0.8),
    legend.background = element_rect(fill = "white", colour = "grey80")
  )

print(p_tri)

# ggsave(
#   filename = "tau_heatmap_Both_regimes.pdf",  # name of the file
#   plot     = p_tri,                      # your ggplot object
#   width    = 18,                         # width in cm (good for \textwidth)
#   height   = 18,                         # adjust as you like
#   units    = "cm",
#   device   = cairo_pdf                  # or just "pdf" if cairo not installed
# )


# =============================================================================
# VISUALIZATION 3: WORLD MAP WITH REGIME-SPECIFIC DEPENDENCE NETWORK
# =============================================================================

cat("\n=== SPATIAL DEPENDENCE NETWORK ON WORLD MAP ===\n")

# Define approximate coordinates for each basin center
# WHY: Visualize spatial relationships and dependence patterns geographically
basin_coords <- data.frame(
  Basin = basins,
  Longitude = c(-110, -60, 85, 70, 160, 140),  # Approximate basin centers
  Latitude = c(15, 25, 15, -20, -20, 15),      # Approximate basin centers
  Label = c("ENP", "NA", "NI", "SI", "SP", "WNP")  # Abbreviations for plotting
)

# Create world map visualizations for each regime
world_map_plots <- list()

for(regime in regime_names) {
  cat("Creating world map for:", regime, "\n")
  
  # Create connection data for basin pairs with successful copula fits
  connections <- data.frame()
  for(pair_name in names(copula_results)) {
    result <- copula_results[[pair_name]][[regime]]
    
    if(!is.null(result) && result$success) {
      # Extract basin names from pair name
      basin_names <- strsplit(pair_name, "_vs_")[[1]]
      basin1_name <- basin_names[1]
      basin2_name <- basin_names[2]
      
      # Get coordinates for both basins
      basin1_coords <- basin_coords[basin_coords$Basin == basin1_name, ]
      basin2_coords <- basin_coords[basin_coords$Basin == basin2_name, ]
      
      # Only proceed if both basins found
      if(nrow(basin1_coords) > 0 && nrow(basin2_coords) > 0) {
        connections <- rbind(connections, data.frame(
          Basin1 = basin1_name,
          Basin2 = basin2_name,
          Lon1 = basin1_coords$Longitude,
          Lat1 = basin1_coords$Latitude,
          Lon2 = basin2_coords$Longitude,
          Lat2 = basin2_coords$Latitude,
          Kendalls_Tau = result$kendalls_tau,
          Copula_Type = result$best_copula_name,
          Line_Width = abs(result$kendalls_tau)  # Width proportional to dependence strength
        ))
      }
    }
  }
  
  # Get world map data
  world_map <- map_data("world")
  
  # Create basin statistics for point sizes and colors
  basin_stats <- data.frame()
  for(basin in basins) {
    params <- marginal_parameters[[basin]][[regime]]
    if(params$n_years > 0) {
      basin_stats <- rbind(basin_stats, data.frame(
        Basin = basin,
        Lambda = params$lambda,
        Total_Storms = params$total_storms,
        Years = params$n_years
      ))
    }
  }
  
  # Merge with coordinates
  basin_display_data <- merge(basin_coords, basin_stats, by = "Basin", all.x = TRUE)
  
  # Create the world map visualization
  if(nrow(connections) > 0) {
    world_plot <- ggplot() +
      # Base world map
      geom_polygon(data = world_map, aes(x = long, y = lat, group = group), 
                   fill = "lightgray", color = "white", alpha = 0.8) +
      
      # Dependence connections between basins
      geom_segment(data = connections, 
                   aes(x = Lon1, xend = Lon2, y = Lat1, yend = Lat2, 
                       color = Kendalls_Tau, linewidth = Line_Width),
                   alpha = 0.7, lineend = "round") +
      
      # Basin points with size proportional to storm frequency
      geom_point(data = basin_display_data, 
                 aes(x = Longitude, y = Latitude, size = Lambda, fill = Lambda), 
                 shape = 21, color = "black", alpha = 0.9) +
      
      # Basin labels with repelling to avoid overlap
      geom_label_repel(data = basin_display_data, 
                       aes(x = Longitude, y = Latitude, 
                           label = paste0(Label, "\nλ=", round(Lambda, 1))),
                       size = 3, box.padding = 0.5, max.overlaps = Inf,
                       min.segment.length = 0.2, segment.color = "gray50") +
      
      # Color scale for dependence strength
      scale_color_gradient2(low = "blue", mid = "white", high = "red", 
                            midpoint = 0, name = "Kendall's τ",
                            limits = c(-1, 1)) +
      
      # Fill scale for storm frequency
      scale_fill_viridis_c(name = "Avg Storms\n(λ)", option = "plasma") +
      
      # Line width scale for dependence strength
      scale_linewidth_continuous(range = c(0.5, 3), 
                                 name = "|τ| Strength",
                                 guide = guide_legend(override.aes = list(color = "gray50"))) +
      
      # Size scale for points
      scale_size_continuous(range = c(4, 10), name = "Avg Storms\n(λ)") +
      
      # Plot labels and theme
      labs(
        title = paste("Global Tropical Cyclone Basin Dependence Network -", regime),
        subtitle = paste("Lines show dependence strength (color = Kendall's τ, width = |τ|),",
                         "Points show basins (size/fill = average storm count λ)"),
        x = "Longitude", 
        y = "Latitude"
      ) +
      theme_void() +
      theme(
        plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, size = 10),
        legend.position = "right",
        legend.box = "vertical"
      ) +
      coord_fixed(ratio = 1.3)  # Proper aspect ratio for world map
    
    world_map_plots[[regime]] <- world_plot
    print(world_plot)
    cat("World map created for", regime, "\n\n")
  } else {
    cat("No successful connections to plot for", regime, "\n")
  }
}

world_map_plots$`1980-1999`
world_map_plots$`2000-2024`

# world_map_plots$`1980-1986`
# world_map_plots$`1987-1991`
# world_map_plots$`1992-2004`
# world_map_plots$`2005-2010`
# world_map_plots$`2011-2018`
# world_map_plots$`2019-2024`




# ggsave(
#   filename = "Dependence_Network_1980_1999.pdf",  # name of the file
#   plot     = world_map_plots$`1980-1999`,                      # your ggplot object
#   width    = 28,                         # width in cm (good for \textwidth)
#   height   = 16,                         # adjust as you like
#   units    = "cm",
#   device   = cairo_pdf                  # or just "pdf" if cairo not installed
# )
# 
# ggsave(
#   filename = "Dependence_Network_2000_2024.pdf",  # name of the file
#   plot     = world_map_plots$`2000-2024`,                      # your ggplot object
#   width    = 28,                         # width in cm (good for \textwidth)
#   height   = 16,                         # adjust as you like
#   units    = "cm",
#   device   = cairo_pdf                  # or just "pdf" if cairo not installed
# )

# =============================================================================
# VISUALIZATION 4: COPULA FAMILY DISTRIBUTION BY REGIME
# =============================================================================

cat("\n=== COPULA FAMILY DISTRIBUTION BY REGIME ===\n")

# Create data for copula family distribution analysis
# WHY: Understand which dependence structures best capture basin relationships
copula_family_data <- data.frame()
for(regime in regime_names) {
  regime_summary <- results_summary_by_regime[[regime]]
  if(nrow(regime_summary) > 0) {
    family_counts <- table(regime_summary$Best_Copula)
    for(family in names(family_counts)) {
      copula_family_data <- rbind(copula_family_data, data.frame(
        Regime = regime,
        Copula_Family = family,
        Count = as.numeric(family_counts[family]),
        Proportion = as.numeric(family_counts[family]) / nrow(regime_summary)
      ))
    }
  }
}

if(nrow(copula_family_data) > 0) {
  # Create enhanced copula family distribution plot
  copula_family_plot <- ggplot(copula_family_data, aes(x = Regime, y = Count, fill = Copula_Family)) +
    geom_col(position = "stack", alpha = 0.8, color = "white", linewidth = 0.2) +
    geom_text(aes(label = paste0(Count, " (", round(Proportion * 100, 0), "%)")), 
              position = position_stack(vjust = 0.5), size = 3.5, fontface = "bold") +
    labs(
      title = "Distribution of Best-Fitting Copula Families by Regime",
      subtitle = "Numbers show count and percentage of basin pairs for each copula family",
      x = "Regime",
      y = "Number of Basin Pairs",
      fill = "Copula Family"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5),
      legend.position = "right"
    ) +
    scale_fill_brewer(palette = "Set2", 
                      labels = c("clayton" = "Clayton (lower tail)", 
                                 "frank" = "Frank (symmetric)",
                                 "gaussian" = "Gaussian (symmetric)", 
                                 "gumbel" = "Gumbel (upper tail)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
  
  print(copula_family_plot)
} else {
  cat("No copula family data available for visualization\n")
}

# ggsave(
#   filename = "Distribution_of_Best-Fitting_Copula_Families_by_Regime.pdf",
#   plot = copula_family_plot,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )

# =============================================================================
# VISUALIZATION 5: DEPENDENCE EVOLUTION ACROSS REGIMES
# =============================================================================

cat("\n=== DEPENDENCE EVOLUTION ACROSS REGIMES ===\n")

# Create data for tracking dependence changes between regimes
# WHY: Visualize how spatial relationships evolved after climate shift
dependence_evolution_data <- data.frame()
for(pair_name in names(copula_results)) {
  for(regime in regime_names) {
    pair_result <- copula_results[[pair_name]][[regime]]
    if(!is.null(pair_result) && pair_result$success) {
      dependence_evolution_data <- rbind(dependence_evolution_data, data.frame(
        Basin_Pair = pair_name,
        Regime = regime,
        Kendalls_Tau = pair_result$kendalls_tau,
        Copula_Family = pair_result$best_copula_name,
        Sample_Size = pair_result$n_years
      ))
    }
  }
}

if(nrow(dependence_evolution_data) > 0) {
  # Create enhanced evolution plot
  dependence_evolution_plot <- ggplot(dependence_evolution_data, 
                                      aes(x = Regime, y = Kendalls_Tau, group = Basin_Pair)) +
    geom_line(aes(color = Kendalls_Tau), linewidth = 1, alpha = 0.7) +
    geom_point(aes(color = Kendalls_Tau, size = Sample_Size), alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", alpha = 0.7) +
    labs(
      title = "Evolution of Spatial Dependence Strength Across Climate Regimes",
      subtitle = "Lines show how Kendall's Tau between basin pairs changed from 1980-1999 to 2000-2024",
      x = "Climate Regime",
      y = "Kendall's Tau (Dependence Strength)",
      color = "Kendall's Tau",
      size = "Sample Size"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5),
      legend.position = "right"
    ) +
    scale_color_gradient2(low = "blue", mid = "white", high = "red", 
                          midpoint = 0, limits = c(-1, 1)) +
    scale_size_continuous(range = c(2, 6)) +
    scale_y_continuous(limits = c(-1, 1))
  
  print(dependence_evolution_plot)
  
  # Calculate and display summary of dependence changes
  evolution_summary <- dependence_evolution_data %>%
    pivot_wider(names_from = Regime, values_from = Kendalls_Tau) %>%
    filter(!is.na(`1980-1999`) & !is.na(`2000-2024`)) %>%
    mutate(Change = `2000-2024` - `1980-1999`)
  
  if(nrow(evolution_summary) > 0) {
    cat("\nDependence Change Summary:\n")
    cat("Pairs with increased dependence:", sum(evolution_summary$Change > 0), "\n")
    cat("Pairs with decreased dependence:", sum(evolution_summary$Change < 0), "\n")
    cat("Pairs with no change:", sum(evolution_summary$Change == 0), "\n")
    cat("Average change in Kendall's Tau:", round(mean(evolution_summary$Change), 3), "\n")
    
    # Display pairs with largest changes
    largest_increases <- evolution_summary %>% arrange(desc(Change)) %>% head(3)
    largest_decreases <- evolution_summary %>% arrange(Change) %>% head(3)
    
    cat("\nLargest dependence increases:\n")
    print(largest_increases[, c("Basin_Pair", "1980-1999", "2000-2024", "Change")])
    
    cat("\nLargest dependence decreases:\n")
    print(largest_decreases[, c("Basin_Pair", "1980-1999", "2000-2024", "Change")])
  }
} else {
  cat("No dependence evolution data available for visualization\n")
}

# =============================================================================
# VISUALIZATION 6: SCATTER PLOTS BY REGIME FOR SELECTED PAIRS
# =============================================================================

cat("\n=== DETAILED SCATTER PLOTS BY REGIME ===\n")

# Select representative pairs for detailed visualization
# WHY: Provide concrete examples of dependence patterns
if(length(names(copula_results)) > 0) {
  selected_pairs <- names(copula_results)[1:min(4, length(copula_results))]
  
  for(pair_name in selected_pairs) {
    cat("Creating detailed scatter plots for:", pair_name, "\n")
    
    scatter_plots <- list()
    
    for(regime in regime_names) {
      pair_result <- copula_results[[pair_name]][[regime]]
      
      if(!is.null(pair_result) && pair_result$success) {
        # Extract basin names
        basin_names <- strsplit(pair_name, "_vs_")[[1]]
        basin1 <- basin_names[1]
        basin2 <- basin_names[2]
        
        # Create data frame for plotting with both PIT and raw values
        plot_data <- data.frame(
          PIT1 = pair_result$pit_matrix[,1],
          PIT2 = pair_result$pit_matrix[,2],
          Raw1 = pair_result$raw_data1,
          Raw2 = pair_result$raw_data2,
          Year = seq_along(pair_result$raw_data1)
        )
        
        # Get statistical information for annotation
        tau_value <- pair_result$kendalls_tau
        copula_type <- pair_result$best_copula_name
        n_years <- pair_result$n_years
        lambda1 <- round(pair_result$lambda1, 2)
        lambda2 <- round(pair_result$lambda2, 2)
        
        # Create enhanced scatter plot
        p <- ggplot(plot_data, aes(x = PIT1, y = PIT2)) +
          geom_point(aes(color = Year), alpha = 0.7, size = 3) +
          geom_smooth(method = "lm", se = TRUE, color = "red", linetype = "dashed", 
                      linewidth = 0.7, alpha = 0.2) +
          # Statistical annotation
          annotate("text", 
                   x = 0.05, y = 0.95, 
                   label = paste0("Kendall's τ = ", round(tau_value, 3),
                                  "\nCopula: ", copula_type,
                                  "\nn = ", n_years,
                                  "\nλ₁ = ", lambda1, ", λ₂ = ", lambda2),
                   hjust = 0, vjust = 1, 
                   size = 3, color = "darkblue", fontface = "bold",
                   bg = "white", alpha = 0.8) +
          labs(
            title = paste0(regime, ": ", abbreviate(basin1, 15), " vs ", abbreviate(basin2, 15)),
            subtitle = "PIT values with linear trend and 95% confidence interval",
            x = paste("PIT -", abbreviate(basin1, 20)),
            y = paste("PIT -", abbreviate(basin2, 20))
          ) +
          theme_minimal() +
          theme(
            plot.title = element_text(size = 11, face = "bold"),
            plot.subtitle = element_text(size = 9),
            axis.title = element_text(size = 9)
          ) +
          scale_color_viridis_c() +
          xlim(0, 1) + ylim(0, 1)
        
        scatter_plots[[regime]] <- p
      }
    }
    
    # Combine scatter plots for this pair if we have plots for both regimes
    if(length(scatter_plots) >= 2) {
      combined_plot <- scatter_plots[[1]] + scatter_plots[[2]] + 
        plot_layout(ncol = 2) +
        plot_annotation(
          title = paste("PIT Scatter Plots Comparison -", pair_name),
          subtitle = "Comparison of dependence structure between climate regimes",
          theme = theme(plot.title = element_text(face = "bold", size = 14))
        )
      print(combined_plot)
    } else if(length(scatter_plots) == 1) {
      print(scatter_plots[[1]])
    }
  }
} else {
  cat("No successful copula results available for scatter plots\n")
}

scatter_plots$`1980-1986`
scatter_plots$`1987-1991`
scatter_plots$`1992-2004`
scatter_plots$`2005-2010`
scatter_plots$`2011-2018`
scatter_plots$`2019-2024`

