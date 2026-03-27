# =======================================================================================================================================================================================================================================
# This r coden will only work after executing the bivariate copula analysys code including the summary of results from "Bivariate copula for total storms_CP 2000 for BIC (Lund).R" untill line 575.
# =======================================================================================================================================================================================================================================


# =============================================================================
# LOAD LIBRARIES
# =============================================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)

# Define your regime names
regime_1_name <- "1980-1999" 
regime_2_name <- "2000-2024" 

# =============================================================================
# 1. FIXED EXTRACTION: Creating symmetric data
# =============================================================================
extract_heatmap_data <- function(results_list, regime_names) {
  plot_data <- data.frame()
  
  for(pair_name in names(results_list)) {
    basins <- strsplit(pair_name, "_vs_")[[1]]
    b1 <- basins[1]
    b2 <- basins[2]
    
    for(regime in regime_names) {
      res <- results_list[[pair_name]][[regime]]
      
      if(!is.null(res) && isTRUE(res$success)) {
        # Ensure numeric values
        k_tau_p <- as.numeric(unlist(if(!is.null(res$kendalls_tau_pvalue)) res$kendalls_tau_pvalue else 1))
        k_emp_p <- as.numeric(unlist(if(!is.null(res$kendall_empirical_pvalue)) res$kendall_empirical_pvalue else 1))
        t_model <- as.numeric(unlist(res$kendalls_tau))
        t_emp   <- as.numeric(unlist(res$kendall_empirical))
        
        # ADD BOTH PERMUTATIONS (A-B and B-A) so both triangles can be filled
        plot_data <- rbind(plot_data, 
                           data.frame(Basin1=b1, Basin2=b2, Regime=regime, Tau_Model=t_model, Pval_Model=k_tau_p, Tau_Empirical=t_emp, Pval_Empirical=k_emp_p),
                           data.frame(Basin1=b2, Basin2=b1, Regime=regime, Tau_Model=t_model, Pval_Model=k_tau_p, Tau_Empirical=t_emp, Pval_Empirical=k_emp_p)
        )
      }
    }
  }
  return(unique(plot_data)) # Remove any accidental duplicates
}

df_all <- extract_heatmap_data(copula_results, regime_names)
all_basins <- sort(unique(c(df_all$Basin1, df_all$Basin2)))

# =============================================================================
# 2. ASSIGNING TRIANGLES
# =============================================================================
df_final <- df_all %>%
  mutate(
    x_idx = match(Basin1, all_basins),
    y_idx = match(Basin2, all_basins),
    Triangle = case_when(
      x_idx < y_idx ~ "Upper",
      x_idx > y_idx ~ "Lower",
      TRUE ~ "Diagonal"
    )
  ) %>%
  filter(Triangle != "Diagonal") %>%
  # NOW THIS FILTER WILL WORK:
  # It picks Regime 1 for the bottom-left and Regime 2 for the top-right
  filter(
    (Triangle == "Lower" & Regime == regime_1_name) |
      (Triangle == "Upper" & Regime == regime_2_name)
  )

# Set factors for the plot
df_final$Basin1 <- factor(df_final$Basin1, levels = all_basins)
df_final$Basin2 <- factor(df_final$Basin2, levels = rev(all_basins))

# Vectorized label function
format_cell_label <- function(val, pval) {
  ifelse(is.na(val), "", ifelse(pval < 0.001, "<.001", sprintf("%.3f", pval)))
}

# =============================================================================
# 3. HEATMAP 1: EMPIRICAL (SHOWING BOTH TRIANGLES)
# =============================================================================
p1 <- ggplot(df_final, aes(x = Basin1, y = Basin2)) +
  geom_tile(aes(fill = Tau_Empirical), color = "white") +
  geom_text(aes(label = sprintf("%.2f", Tau_Empirical)), vjust = -0.5, size = 5) +
  geom_text(aes(label = paste0("(", format_cell_label(Tau_Empirical, Pval_Empirical), ")"),
                fontface = ifelse(Pval_Empirical < 0.05, "bold", "italic")), 
            vjust = 1.5, size = 3.5) +
  scale_fill_gradient2(low = "red", mid = "white", high = "blue", midpoint = 0, limit = c(-1, 1), name = "Tau") +
  theme_minimal() +
  labs(title = "Heatmap of Original Kendall's Tau",
       subtitle = paste("Upper Right:", regime_1_name, "| Lower Left:", regime_2_name),
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p1)

# ggsave(
#   filename = "Heatmap_Original_Kendall_Tau_CP.pdf", 
#   plot = p1,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )



# =============================================================================
# HEATMAP 2: MODEL KENDALL'S TAU
# (Using the previously created 'df_final')
# =============================================================================

p2 <- ggplot(df_final, aes(x = Basin1, y = Basin2)) +
  geom_tile(aes(fill = Tau_Model), color = "white") +
  # Model Tau Value
  geom_text(aes(label = sprintf("%.2f", Tau_Model)), 
            vjust = -0.5, size = 5, na.rm = TRUE) +
  # P-value (Formatted and Bolded if significant)
  geom_text(aes(label = paste0("(", format_cell_label(Tau_Model, Pval_Model), ")"),
                fontface = ifelse(Pval_Model < 0.05, "bold", "italic")), 
            vjust = 1.5, size = 3.5, na.rm = TRUE) +
  scale_fill_gradient2(low = "red", mid = "white", high = "blue", midpoint = 0, 
                       limit = c(-1, 1), name = "Model Tau", na.value = "grey90") +
  theme_minimal() +
  labs(title = "Heatmap of Copula Kendall's Tau",
       subtitle = paste("Upper Right:", regime_1_name, "| Lower Left:", regime_2_name),
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p2)

# ggsave(
#   filename = "Heatmap_Copula_Kendall_Tau_CP.pdf", 
#   plot = p2,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )


# =============================================================================
# HEATMAP 3: SPLIT CELLS (MODEL VS EMPIRICAL)
# Across the Two Regimes
# =============================================================================

# Step 1: Re-generate the polygon data using our working df_final
create_split_cell_data <- function(df) {
  poly_list <- list()
  text_list <- list()
  
  for(i in 1:nrow(df)) {
    row <- df[i, ]
    # Skip if everything is NA
    if(is.na(row$Tau_Model) && is.na(row$Tau_Empirical)) next
    
    # Map factors to numeric coordinates for geometry
    x_pos <- as.numeric(row$Basin1)
    y_pos <- as.numeric(row$Basin2)
    
    # --- Top-Left Polygon (Model Tau) ---
    p1 <- data.frame(
      x = c(x_pos - 0.5, x_pos - 0.5, x_pos + 0.5),
      y = c(y_pos - 0.5, y_pos + 0.5, y_pos + 0.5),
      group = paste0(i, "_M"),
      value = row$Tau_Model
    )
    
    # --- Bottom-Right Polygon (Empirical Tau) ---
    p2 <- data.frame(
      x = c(x_pos - 0.5, x_pos + 0.5, x_pos + 0.5),
      y = c(y_pos - 0.5, y_pos - 0.5, y_pos + 0.5),
      group = paste0(i, "_E"),
      value = row$Tau_Empirical
    )
    
    poly_list[[i]] <- rbind(p1, p2)
    
    # --- Text Labels ---
    # Model Label (Top Left)
    t1 <- data.frame(
      x = x_pos - 0.18, y = y_pos + 0.18, 
      val = row$Tau_Model, 
      p = row$Pval_Model,
      label_type = "Model"
    )
    # Empirical Label (Bottom Right)
    t2 <- data.frame(
      x = x_pos + 0.18, y = y_pos - 0.18, 
      val = row$Tau_Empirical, 
      p = row$Pval_Empirical,
      label_type = "Empirical"
    )
    text_list[[i]] <- rbind(t1, t2)
  }
  
  return(list(polys = do.call(rbind, poly_list), text = do.call(rbind, text_list)))
}

# Process the data
split_data <- create_split_cell_data(df_final)

# Plotting Heatmap 3
p3 <- ggplot() +
  # Draw the split background triangles
  geom_polygon(data = split_data$polys, aes(x = x, y = y, group = group, fill = value), 
               color = "white", linewidth = 0.2) +
  
  # Add Tau Values
  geom_text(data = split_data$text, aes(x = x, y = y, label = sprintf("%.2f", val)), 
            vjust = -0.3, size = 4, fontface = "bold") +
  
  # Add P-values (Vectorized formatting)
  geom_text(data = split_data$text, 
            aes(x = x, y = y, label = paste0("(", format_cell_label(val, p), ")"),
                fontface = ifelse(p < 0.05, "bold", "italic")), 
            vjust = 1.2, size = 2.8) +
  
  # Color and Axis Setup
  scale_fill_gradient2(low = "red", mid = "white", high = "blue", midpoint = 0, 
                       limit = c(-1, 1), name = "Tau") +
  scale_x_continuous(breaks = 1:length(all_basins), labels = all_basins, expand = c(0,0)) +
  scale_y_continuous(breaks = 1:length(all_basins), labels = rev(all_basins), expand = c(0,0)) +
  
  theme_minimal() +
  labs(title = "Heatmap of Tau values in Split Cells (Copula vs Original)",
       subtitle = paste("Upper Right Triangle:", regime_1_name, "| Lower Left Triangle:", regime_2_name,
                        "\nWithin Each Cell: Top-Left = Copula Tau, Bottom-Right = Original Tau"),
       x = NULL, y = NULL) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    plot.subtitle = element_text(size = 9)
  )

print(p3)

# ggsave(
#   filename = "Heatmap_Cpla_VS_Ori_Kendall_Tau_CP.pdf", 
#   plot = p3,
#   device = "pdf",
#   width = 8,           # Standard width for a full-page figure
#   height = 6,          # Adjust height based on your facet rows
#   units = "in",        # Use inches for easier paper planning
#   dpi = 600            # Though PDF is vector, this helps with any raster elements
# )
