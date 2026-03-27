# ==========================================================================================================================================================
# Need to run after the copula model from the "Bivariate copula for total storms_CP 2000 for BIC (Lund).R"
# ==========================================================================================================================================================


# =============================================================================
# WORLD MAP VISUALIZATION FOR EACH REGIME
# =============================================================================

cat("\n=== GENERATING WORLD MAPS FOR EACH REGIME ===\n")

# Helper function to convert p-value strings (e.g., "<0.001", "0.123") to numeric
parse_pval <- function(pval_str) {
  if (is.na(pval_str) || pval_str == "") return(NA_real_)
  pval_str <- trimws(pval_str)
  if (grepl("^<", pval_str)) {
    # Extract the number after '<' – treat as upper bound
    num <- as.numeric(gsub("<", "", pval_str))
    return(num)   # actual p < num, so if num < 0.05 it's still significant
  } else {
    return(as.numeric(pval_str))
  }
}

# Define basin coordinates (same as original map)
basin_coords <- data.frame(
  Basin = basins,
  Longitude = c(-147, -60, 85, 70, -160, 140),
  Latitude  = c(40, 35, 15, -20, -20, 15),
  Label     = c("ENP", "NA", "NI", "SI", "SP", "WNP"),
  stringsAsFactors = FALSE
)

# Create a list to store the two map objects
regime_maps <- list()

for (regime in regime_names) {
  cat("\nProcessing regime:", regime, "\n")
  
  # ---- 1. Get basin means (λ) for this regime (for point size) ----
  basin_lambda <- sapply(basins, function(b) {
    if (!is.null(marginal_parameters[[b]][[regime]]$lambda)) {
      marginal_parameters[[b]][[regime]]$lambda
    } else {
      NA_real_
    }
  })
  
  # Add lambda to basin_coords for this regime
  coords_regime <- basin_coords %>%
    mutate(Lambda = basin_lambda[Basin])
  
  # ---- 2. Build connections from the regime summary ----
  summary_reg <- results_summary_by_regime[[regime]]
  
  if (nrow(summary_reg) == 0) {
    cat("  No successful fits for this regime – skipping map.\n")
    next
  }
  
  # Convert p-value strings to numeric for significance test
  pval_num <- sapply(summary_reg$Kendalls_Tau_pvalue, parse_pval)
  
  connections <- summary_reg %>%
    mutate(
      p_numeric = pval_num,
      Is_Significant = !is.na(p_numeric) & p_numeric < 0.05,
      # Line width proportional to absolute tau (scaled for visibility)
      Line_Width = abs(Kendalls_Tau) * 8
    ) %>%
    # Join coordinates of Basin1 and Basin2
    left_join(coords_regime, by = c("Basin1" = "Basin")) %>%
    rename(Lon1 = Longitude, Lat1 = Latitude) %>%
    left_join(coords_regime, by = c("Basin2" = "Basin")) %>%
    rename(Lon2 = Longitude, Lat2 = Latitude)
  
  # ---- 3. Create the map ----
  world_map <- map_data("world")
  
  p <- ggplot() +
    # World map background
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group),
                 fill = "grey90", color = "white", size = 0.1) +
    # Curved connections
    geom_curve(data = connections,
               aes(x = Lon1, y = Lat1, xend = Lon2, yend = Lat2,
                   color = Kendalls_Tau, linewidth = Line_Width,
                   alpha = Is_Significant),
               curvature = 0.2, lineend = "round") +
    # Basin points (size = mean storm count)
    geom_point(data = coords_regime,
               aes(x = Longitude, y = Latitude, size = Lambda),
               fill = "white", color = "#333333", shape = 21, stroke = 1.5) +
    # Basin labels
    geom_text_repel(data = coords_regime,
                    aes(x = Longitude, y = Latitude, label = Label),
                    fontface = "bold", size = 3.5, min.segment.length = 0,
                    box.padding = 0.5, point.padding = 0.3) +
    # Styling
    scale_color_gradient2(low = "red", mid = "white", high = "blue",
                          midpoint = 0, name = "Kendall's Tau") +
    scale_alpha_manual(values = c("TRUE" = 0.9, "FALSE" = 0.2), guide = "none") +
    scale_linewidth_continuous(range = c(0.5, 4), guide = "none") +
    scale_size_continuous(range = c(3, 8), name = "Mean storms (λ)") +
    coord_fixed(1.3, xlim = c(-180, 180), ylim = c(-60, 70)) +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          axis.title = element_blank(),
          legend.position = c(0.02, 0.3),  # bottom-left corner
          legend.background = element_rect(fill = "white", color = NA),
          legend.key.size = unit(0.6, "cm")) +
    labs(title = paste("Tropical Cyclone Spatial Dependence –", regime),
         subtitle = "Stronger colors and solid lines indicate significant correlations (p < 0.05)")
  
  regime_maps[[regime]] <- p
  print(p)  # display in the current graphics device
  
  # Optional: save each map as a PDF
  # ggsave(
  #   filename = paste0("TC_Dependence_Network_", gsub("-", "_", regime), ".pdf"),
  #   plot = p, device = "pdf", width = 9, height = 4, units = "in", dpi = 600
  # )
}

# Optional: arrange the two maps side by side
if (length(regime_maps) == 2) {
  library(patchwork)
  combined <- regime_maps[[1]] + regime_maps[[2]] +
    plot_annotation(title = "Tropical Cyclone Dependence Networks by Climate Regime")
  print(combined)
  
  # ggsave("TC_Dependence_Networks_Combined.pdf", combined, width = 16, height = 6)
}



# =============================================================================
# WORLD MAP VISUALIZATION FOR EACH REGIME – STACKED VERTICALLY
# =============================================================================

cat("\n=== GENERATING WORLD MAPS FOR EACH REGIME ===\n")

# Helper to convert p-value strings (e.g., "<0.001", "0.123") to numeric
parse_pval <- function(pval_str) {
  if (is.na(pval_str) || pval_str == "") return(NA_real_)
  pval_str <- trimws(pval_str)
  if (grepl("^<", pval_str)) {
    # Extract the number after '<' – treat as upper bound
    num <- as.numeric(gsub("<", "", pval_str))
    return(num)   # actual p < num, so if num < 0.05 it's still significant
  } else {
    return(as.numeric(pval_str))
  }
}

# Define basin coordinates (same as original map)
basin_coords <- data.frame(
  Basin = basins,
  Longitude = c(-147, -60, 85, 70, -160, 140),
  Latitude  = c(40, 35, 15, -20, -20, 15),
  Label     = c("ENP", "NA", "NI", "SI", "SP", "WNP"),
  stringsAsFactors = FALSE
)

# List to store the two map objects
regime_maps <- list()

for (regime in regime_names) {
  cat("\nProcessing regime:", regime, "\n")
  
  # ---- 1. Get basin means (λ) for this regime (for point size) ----
  basin_lambda <- sapply(basins, function(b) {
    if (!is.null(marginal_parameters[[b]][[regime]]$lambda)) {
      marginal_parameters[[b]][[regime]]$lambda
    } else {
      NA_real_
    }
  })
  
  # Add lambda to basin_coords for this regime
  coords_regime <- basin_coords %>%
    mutate(Lambda = basin_lambda[Basin])
  
  # ---- 2. Build connections from the regime summary ----
  summary_reg <- results_summary_by_regime[[regime]]
  
  if (nrow(summary_reg) == 0) {
    cat("  No successful fits for this regime – skipping map.\n")
    next
  }
  
  # Convert p-value strings to numeric for significance test
  pval_num <- sapply(summary_reg$Kendalls_Tau_pvalue, parse_pval)
  
  connections <- summary_reg %>%
    mutate(
      p_numeric = pval_num,
      Is_Significant = !is.na(p_numeric) & p_numeric < 0.05,
      # Line width proportional to absolute tau (scaled for visibility)
      Line_Width = abs(Kendalls_Tau) * 8
    ) %>%
    # Join coordinates of Basin1 and Basin2
    left_join(coords_regime, by = c("Basin1" = "Basin")) %>%
    rename(Lon1 = Longitude, Lat1 = Latitude) %>%
    left_join(coords_regime, by = c("Basin2" = "Basin")) %>%
    rename(Lon2 = Longitude, Lat2 = Latitude)
  
  # ---- 3. Create the map ----
  world_map <- map_data("world")
  
  p <- ggplot() +
    # World map background
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group),
                 fill = "grey90", color = "white", size = 0.1) +
    # Curved connections
    geom_curve(data = connections,
               aes(x = Lon1, y = Lat1, xend = Lon2, yend = Lat2,
                   color = Kendalls_Tau, linewidth = Line_Width,
                   alpha = Is_Significant),
               curvature = 0.2, lineend = "round") +
    # Basin points (size = mean storm count)
    geom_point(data = coords_regime,
               aes(x = Longitude, y = Latitude, size = Lambda),
               fill = "white", color = "#333333", shape = 21, stroke = 1.5) +
    # Basin labels
    geom_text_repel(data = coords_regime,
                    aes(x = Longitude, y = Latitude, label = Label),
                    fontface = "bold", size = 3.5, min.segment.length = 0,
                    box.padding = 0.5, point.padding = 0.3) +
    # Styling – legends placed on the right (default)
    scale_color_gradient2(low = "red", mid = "white", high = "blue",
                          midpoint = 0, name = "Kendall's Tau") +
    scale_alpha_manual(values = c("TRUE" = 0.9, "FALSE" = 0.2), guide = "none") +
    scale_linewidth_continuous(range = c(0.5, 4), guide = "none") +
    scale_size_continuous(range = c(3, 8), name = "Mean storms") +
    coord_fixed(1.3, xlim = c(-180, 180), ylim = c(-60, 70)) +
    theme_minimal() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          axis.title = element_blank(),
          legend.position = "right",          # explicitly place legend on right
          legend.background = element_rect(fill = "white", color = NA),
          legend.key.size = unit(0.6, "cm")) +
    labs(title = paste("Tropical Cyclone Spatial Dependence –", regime),
         subtitle = "Stronger colors and solid lines indicate significant correlations (p < 0.05)")
  
  regime_maps[[regime]] <- p
  print(p)  # display individually (optional)
}

# ---- Combine the two maps vertically (if both exist) ----
if (length(regime_maps) == 2) {
  library(patchwork)
  combined_plot <- regime_maps[[1]] / regime_maps[[2]] +
    plot_annotation(title = "Tropical Cyclone Dependence Networks by Climate Regime",
                    tag_levels = "A") &   # adds (a) and (b) subplot labels
    theme(plot.tag = element_text(face = "bold", size = 14))
  
  print(combined_plot)
  
  # Optional: save the combined figure
  # ggsave("TC_Dependence_Networks_Stacked.pdf", combined_plot, width = 9, height = 8)
}

# ggsave(
#   filename = "TC_Spatial_Dependence_Network_by_Regime.pdf",
#   plot = combined_plot,
#   device = "pdf",
#   width = 9,           # Standard width for a full-page figure
#   height = 9,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )
