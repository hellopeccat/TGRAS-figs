library(dplyr)
library(ggplot2)
library(tidyr)
library(ggview)
library(tidyverse)

color_overall <- "#528FAC"
color_concerned <- "#EEAE5B"
color_taxo <- "#ECF8BC"
color_metaG <- "#CF4D42"
color_metaT <- "#2178B4"

taxo_mat <- read.csv("vsd_taxo_new.csv", check.names = FALSE)
metaG_mat <- read.csv("vsd_metaG.csv", check.names = FALSE)
metaT_mat <- read.csv("vsd_metaT.csv", check.names = FALSE)

common_samples_a <- Reduce(intersect, list(colnames(taxo_mat), colnames(metaG_mat), colnames(metaT_mat)))
taxo_mat <- taxo_mat[, common_samples_a, drop = FALSE]
metaG_mat <- metaG_mat[, common_samples_a, drop = FALSE]
metaT_mat <- metaT_mat[, common_samples_a, drop = FALSE]

dist_taxo <- dist(t(taxo_mat), method = "euclidean")
dist_metaG <- dist(t(metaG_mat), method = "euclidean")
dist_metaT <- dist(t(metaT_mat), method = "euclidean")

extract_upper <- function(dist_obj, group_name) {
  mat <- as.matrix(dist_obj)
  mat[lower.tri(mat, diag = TRUE)] <- NA
  data.frame(Distance = na.omit(as.vector(mat)), Group = group_name)
}

df_a <- bind_rows(
  extract_upper(dist_taxo, "Taxo"),
  extract_upper(dist_metaG, "MetaG"),
  extract_upper(dist_metaT, "MetaT")
)

df_a$Group <- factor(df_a$Group, levels = c("Taxo", "MetaG", "MetaT"))

p_box <- ggplot(df_a, aes(x = Group, y = Distance, fill = Group)) +
  geom_boxplot(width = 0.5, color = "black", outlier.shape = 21, alpha = 0.8) +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Taxo" = color_taxo, "MetaG" = color_metaG, "MetaT" = color_metaT)) +
  theme_test() +
  theme(
    legend.position = "none",
    panel.grid.major = element_line(color = "gray95", linewidth = 0.3),
    axis.text.x = element_text(color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.y = element_text(size = 14)
  ) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6)) +
  scale_x_discrete(expand = expansion(add = 0.8)) +
  labs(x = NULL, y = "Euclidean Distance")

view_plot <- p_box + canvas(width = 4.5, height = 5)
print(view_plot)
ggsave("Fig6a_boxplot.pdf", plot = p_box, width = 4.5, height = 5)

g_overall <- read.csv("distance_G.csv", row.names = 1, check.names = FALSE)
e_overall <- read.csv("distance_E.csv", row.names = 1, check.names = FALSE)
g_concerned <- read.csv("distance_G_function_all.csv", row.names = 1, check.names = FALSE)
e_concerned <- read.csv("distance_E_function_all.csv", row.names = 1, check.names = FALSE)

common_samples <- Reduce(intersect, list(
  rownames(g_overall), rownames(e_overall), 
  rownames(g_concerned), rownames(e_concerned)
))

g_overall   <- as.matrix(g_overall[common_samples, common_samples])
e_overall   <- as.matrix(e_overall[common_samples, common_samples])
g_concerned <- as.matrix(g_concerned[common_samples, common_samples])
e_concerned <- as.matrix(e_concerned[common_samples, common_samples])

calc_mean_dist <- function(mat) {
  diag(mat) <- NA
  rowMeans(mat, na.rm = TRUE)
}

mean_g_overall   <- calc_mean_dist(g_overall)
mean_e_overall   <- calc_mean_dist(e_overall)
mean_g_concerned <- calc_mean_dist(g_concerned)
mean_e_concerned <- calc_mean_dist(e_concerned)

ratio_df <- data.frame(
  Sample = common_samples,
  Overall = mean_e_overall / mean_g_overall,
  Subdivision = mean_e_concerned / mean_g_concerned
)

plot_df <- ratio_df %>%
  pivot_longer(
    cols = c(Overall, Subdivision),
    names_to = "Group",
    values_to = "Ratio"
  ) %>%
  mutate(Group = factor(Group, levels = c("Overall", "Subdivision")))

p_box <- ggplot(plot_df, aes(x = Group, y = Ratio, fill = Group)) +
  geom_boxplot(width = 0.5, color = "black", outlier.shape = 21, alpha = 0.8) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5, color = "black") +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, 
               colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("Overall" = color_overall, "Subdivision" = color_concerned)) +
  theme_test() +
  theme(
    legend.position = "none",
    panel.grid.major = element_line(color = "gray95", linewidth = 0.3),
    axis.text.x = element_text(color = "black", size = 12),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.y = element_text(size = 14)
  ) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 6)) +
  scale_x_discrete(expand = expansion(add = 0.8)) +
  labs(x = NULL, y = "Gene Expression / Abundance Distance Ratio")

view_plot <- p_box + canvas(width = 4.5, height = 5)
print(view_plot)

ggsave("Fig5b_boxplot.pdf", plot = p_box, width = 4.5, height = 5)

n_features_concerned <- 97
n_features_overall <- 82508

g_concerned <- as.matrix(read.csv("distance_G_function_all.csv", row.names = 1, check.names = FALSE))
e_concerned <- as.matrix(read.csv("distance_E_function_all.csv", row.names = 1, check.names = FALSE))
i_concerned <- as.matrix(read.csv("distance_I_function_all.csv", row.names = 1, check.names = FALSE))

g_overall <- as.matrix(read.csv("distance_G.csv", row.names = 1, check.names = FALSE))
e_overall <- as.matrix(read.csv("distance_E.csv", row.names = 1, check.names = FALSE))
i_overall <- as.matrix(read.csv("distance_I.csv", row.names = 1, check.names = FALSE))

metadata <- read.csv("metadata.csv", stringsAsFactors = FALSE)
metadata <- metadata[match(rownames(g_concerned), metadata$sampleID), ]
sample_ids <- metadata$sampleID

g_concerned <- g_concerned[sample_ids, sample_ids]
e_concerned <- e_concerned[sample_ids, sample_ids]
i_concerned <- i_concerned[sample_ids, sample_ids]

g_overall <- g_overall[sample_ids, sample_ids]
e_overall <- e_overall[sample_ids, sample_ids]
i_overall <- i_overall[sample_ids, sample_ids]

normalize_distance <- function(distance_matrix, feature_count) {
  distance_normalized <- as.matrix(distance_matrix) / feature_count
  return(distance_normalized)
}

g_concerned_norm <- normalize_distance(g_concerned, n_features_concerned)
e_concerned_norm <- normalize_distance(e_concerned, n_features_concerned)
i_concerned_norm <- normalize_distance(i_concerned, n_features_concerned)

g_overall_norm <- normalize_distance(g_overall, n_features_overall)
e_overall_norm <- normalize_distance(e_overall, n_features_overall)
i_overall_norm <- normalize_distance(i_overall, n_features_overall)

prepare_data <- function(distances, group_label) {
  dist_vector <- as.vector(distances)
  dist_vector <- as.numeric(dist_vector)
  dist_vector <- dist_vector[is.finite(dist_vector)]
  
  data.frame(
    distance = dist_vector,
    group = group_label,
    stringsAsFactors = FALSE
  )
}

concerned_data <- bind_rows(
  prepare_data(g_concerned_norm, "G"),
  prepare_data(e_concerned_norm, "E"),
  prepare_data(i_concerned_norm, "I")
) %>%
  mutate(type = "Concerned")

overall_data <- bind_rows(
  prepare_data(g_overall_norm, "G"),
  prepare_data(e_overall_norm, "E"),
  prepare_data(i_overall_norm, "I")
) %>%
  mutate(type = "Overall")

custom_colors <- c("G" = "#CF4D42", "E" = "#386795", "I" = "#F7A956")

p1 <- ggplot(concerned_data, aes(x = distance, color = group, fill = group)) +
  geom_density(alpha = 0.5) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  labs(title = "Concerned: Density Distribution of Features",
       x = "Normalized Distance",
       y = "Density",
       fill = "Feature") + 
  theme_test() +
  theme(panel.grid.major = element_line(color = "gray95", size = 0.3)) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 5))

p2 <- ggplot(overall_data, aes(x = distance, color = group, fill = group)) +
  geom_density(alpha = 0.5) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  labs(title = "Overall: Density Distribution of Features",
       x = "Normalized Distance",
       y = "Density",
       fill = "Feature") + 
  theme_test() +
  theme(panel.grid.major = element_line(color = "gray95", size = 0.3)) +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 5)) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 5))

view_plot <- p1 + canvas(width = 7, height = 3.5)
print(view_plot)

ggsave("Fig5c_concerned_density.pdf", plot = p1, width = 7, height = 3.5)
ggsave("Fig5c_overall_density.pdf", plot = p2, width = 7, height = 3.5)
