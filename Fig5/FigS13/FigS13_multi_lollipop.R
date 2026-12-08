library(dplyr)
library(ggplot2)
library(ggview)

metadata <- read.delim("metadata_sup_temperature.tsv", stringsAsFactors = FALSE)
required_cols <- c("sampleID", "COD_inf", "TP_inf", "TN_inf", 
                   "conductivity_inf", "treatment_capacity", "Temperature")
param_list <- c("COD_inf", "TP_inf", "TN_inf", 
                "conductivity_inf", "treatment_capacity", 
                "ammonium_inf", "COD_TP_inf", "TN_TP_inf", 
                "Temperature")

dist_G_overall <- read.csv("distance_G.csv", row.names = 1, check.names = FALSE)
dist_E_overall <- read.csv("distance_E.csv", row.names = 1, check.names = FALSE)
dist_G_concerned <- read.csv("distance_G_function_all.csv", row.names = 1, check.names = FALSE)
dist_E_concerned <- read.csv("distance_E_function_all.csv", row.names = 1, check.names = FALSE)

common_samples_overall <- intersect(rownames(dist_G_overall), metadata$sampleID)
common_samples_concerned <- intersect(rownames(dist_G_concerned), metadata$sampleID)

metadata_overall <- metadata %>% filter(sampleID %in% common_samples_overall)
metadata_concerned <- metadata %>% filter(sampleID %in% common_samples_concerned)

metadata_overall <- metadata_overall[match(rownames(dist_G_overall), metadata_overall$sampleID), ]
metadata_concerned <- metadata_concerned[match(rownames(dist_G_concerned), metadata_concerned$sampleID), ]


process_distance <- function(distance_g, distance_e, metadata, param_col) {
  metadata$has_na <- is.na(metadata[[param_col]])
  metadata$has_na <- as.logical(metadata$has_na)
  metadata_sorted <- metadata %>%
    arrange(!!sym(param_col))
  
  window_size <- 10
  bins <- list()
  start_index <- 1
  
  while (TRUE) {
    end_index <- start_index + window_size - 1
    
    if (end_index > nrow(metadata_sorted)) {
      real_part <- metadata_sorted[start_index:nrow(metadata_sorted), , drop = FALSE]
      na_count_needed <- window_size - nrow(real_part)
      
      if (na_count_needed <= 0) break
      
      na_rows <- as.data.frame(matrix(NA, nrow = na_count_needed, ncol = ncol(metadata_sorted)))
      names(na_rows) <- names(metadata_sorted)
      na_rows$sampleID <- paste0("NA_", 1:na_count_needed)
      na_rows[[param_col]] <- NA
      na_rows$has_na <- TRUE
      na_rows$has_na <- as.logical(na_rows$has_na)
      
      for (col in names(metadata_sorted)) {
        if (is.factor(metadata_sorted[[col]])) {
          na_rows[[col]] <- factor(na_rows[[col]], levels = levels(metadata_sorted[[col]]))
        }
      }
      
      current_bin <- rbind(real_part, na_rows, make.row.names = FALSE)
    } else {
      current_bin <- metadata_sorted[start_index:end_index, , drop = FALSE]
    }
    
    na_in_bin <- sum(current_bin$has_na, na.rm = TRUE)
    if (is.na(na_in_bin) || na_in_bin == window_size) break
    
    if (na_in_bin %% 2 == 0) {
      bins[[length(bins) + 1]] <- current_bin
    }
    
    start_index <- start_index + 1
  }
  
  median_ratios <- numeric(length(bins))
  median_param_values <- numeric(length(bins))
  p_values <- numeric(length(bins))
  
  wilcox_test_vs_one <- function(ratios) {
    ratios_valid <- ratios[is.finite(ratios)]
    if (length(ratios_valid) < 2) return(1.0)
    tryCatch(wilcox.test(ratios_valid, mu = 1)$p.value, error = function(e) 1.0)
  }
  
  for (i in seq_along(bins)) {
    bin_df <- bins[[i]]
    real_samples <- bin_df[!grepl("^NA_", bin_df$sampleID), ]
    sample_ids <- real_samples$sampleID
    
    if (nrow(real_samples) >= 2 && all(sample_ids %in% rownames(distance_g))) {
      g_sub <- as.matrix(distance_g[sample_ids, sample_ids])
      e_sub <- as.matrix(distance_e[sample_ids, sample_ids])
      
      ratio_mat <- e_sub / g_sub
      ratio_mat[!is.finite(ratio_mat)] <- 0
      
      ratios <- ratio_mat[!diag(nrow(ratio_mat))]
      median_ratios[i] <- median(ratios[is.finite(ratios) & ratios != 0], na.rm = TRUE)
      p_values[i] <- wilcox_test_vs_one(ratios)
    } else {
      median_ratios[i] <- NA
      p_values[i] <- 1.0
    }
    
    non_na_param <- real_samples[[param_col]][!is.na(real_samples[[param_col]])]
    median_param_values[i] <- if (length(non_na_param) > 0) median(non_na_param) else NA
  }
  
  corrected_p <- p.adjust(p_values, method = "holm")
  significant <- corrected_p < 0.05
  
  results_df <- data.frame(
    Bin = 1:length(bins),
    Median_Param = median_param_values,
    Median_Ratio = median_ratios,
    Raw_P_Value = p_values,
    Corrected_P_Value = corrected_p,
    Significant = significant
  )
  
  return(results_df)
}

plot_for_param <- function(param_name, 
                           dist_G_overall, dist_E_overall, metadata_overall,
                           dist_G_concerned, dist_E_concerned, metadata_concerned) {
  
  cat("Processing:", param_name, "\n")

  res_overall <- process_distance(dist_G_overall, dist_E_overall, 
                                  metadata_overall, param_name)
  res_overall <- res_overall %>% mutate(Type = "Overall")
  
  res_concerned <- process_distance(dist_G_concerned, dist_E_concerned,
                                    metadata_concerned, param_name)
  res_concerned <- res_concerned %>% mutate(Type = "Concerned")

  combined <- bind_rows(res_overall, res_concerned) %>%
    mutate(
      y_value = ifelse(Type == "Overall", Median_Ratio, -Median_Ratio),
      y_start = 0,
      Type = factor(Type, levels = c("Overall", "Concerned"))
    )

  y_min <- min(combined$y_value, na.rm = TRUE)
  y_max <- max(combined$y_value, na.rm = TRUE)
  y_upper <- y_max + (y_max - y_min) * 0.05
  y_lower <- y_min - (y_max - y_min) * 0.05

  y_lower_int <- floor(y_lower)
  y_upper_int <- ceiling(y_upper)

  n_ticks <- y_upper_int - y_lower_int + 1
  if (n_ticks <= 12) {
    step <- 1
  } else {
    step <- 2^(ceiling(log2(n_ticks / 8)))
    if (step > 10) step <- round(step / 5) * 5
  }
  
  y_breaks <- seq(floor(y_lower / step) * step, 
                  ceiling(y_upper / step) * step, 
                  by = step)
  y_breaks <- y_breaks[y_breaks >= y_lower & y_breaks <= y_upper]
  y_labels <- abs(y_breaks)
  
  color_scheme <- c("Overall" = "#528FAC", "Concerned" = "#EEAE5B")
  shape_scheme <- c("TRUE" = 21, "FALSE" = 23)
 
  p <- ggplot(combined, aes(x = Median_Param)) +
    geom_segment(aes(xend = Median_Param, y = y_start, yend = y_value),
                 color = "#E7E7E7", size = 2) +
    geom_point(aes(y = y_value, shape = Significant, fill = Type),
               size = 4, stroke = 1) +
    scale_fill_manual(values = color_scheme) +
    scale_shape_manual(values = shape_scheme) +
    scale_x_continuous(name = paste("Median", param_name, "in Window")) +
    scale_y_continuous(
      name = "Median Ratio (E/G)",
      breaks = y_breaks,
      limits = c(y_lower, y_upper),
      labels = y_labels
    ) +
    geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 0.2) +
    theme_test() +
    theme(
      legend.position = "none",
      panel.grid.major = element_line(color = "gray95", size = 0.3),
      axis.text.y = element_text(color = "black")
    )
  
  outfile <- paste0("Fig6a_lollipop_", param_name, ".pdf")
  ggsave(outfile, plot = p, width = 6, height = 3)
  cat("Saved:", outfile, "\n")
}

for (param in param_list) {
  if (all(is.na(metadata_overall[[param]])) || all(is.na(metadata_concerned[[param]]))) {
    warning(paste(param, "has all NA, skipping."))
    next
  }
  plot_for_param(param,
                 dist_G_overall, dist_E_overall, metadata_overall,
                 dist_G_concerned, dist_E_concerned, metadata_concerned)
}