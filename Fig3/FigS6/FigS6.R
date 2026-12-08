library(tidyverse)
library(patchwork)
library(ComplexHeatmap)
library(circlize)
library(scales)
library(ggview)

ce_dq  <- read.delim(file.path(path, "CE_Dq_genus.tsv"),  check.names = FALSE)
jaccard <- read.delim(file.path(path, "Full_Metrics_with_Ratios.tsv"), check.names = FALSE)

dat <- full_join(ce_dq, jaccard, by = c("Pathway", "group"))

cnps_order <- c("Carbon", "Nitrogen", "Phosphorus", "Sulfur")
dat <- dat %>%
  mutate(Pathway = factor(Pathway, levels = cnps_order)) %>%
  arrange(Pathway, group) %>%
  mutate(group = factor(group, levels = rev(unique(group))))

make_dumbbell <- function(data, col_g, col_t, title, x_label = NULL) {
  df_long <- data %>%
    select(group, Pathway, all_of(c(col_g, col_t))) %>%
    pivot_longer(cols = all_of(c(col_g, col_t)), names_to = "source", values_to = "value") %>%
    mutate(source = ifelse(source == col_g, "metaG", "T"))
  
  df_diff <- data %>%
    mutate(diff = .data[[col_t]] - .data[[col_g]]) %>%
    select(group, diff)
  
  df_long <- df_long %>% left_join(df_diff, by = "group")
  
  ggplot(df_long, aes(x = value, y = group)) +
    geom_line(aes(group = group), color = "#E7E7E7", linewidth = 3.5) +
    geom_point(aes(color = source), size = 3) +
    scale_color_manual(values = c(metaG = "#CF4D42", T = "#386795")) +
    labs(title = title, x = x_label, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      legend.position = "none",
      axis.text.y  = element_text(color = "black", size = 8),
      axis.text.x  = element_text(color = "#989898", size = 8),
      axis.title   = element_blank(),
      panel.grid   = element_blank(),
      plot.title   = element_text(size = 10, face = "bold", hjust = 0.5)
    )
}

p_dq0   <- make_dumbbell(dat, "Dq_G_q0",   "Dq_T_q0",   "Richness\n(q=0)")
p_dq05  <- make_dumbbell(dat, "Dq_G_q0.5", "Dq_T_q0.5", "Effective richness\n(q=0.5)")
p_dq1   <- make_dumbbell(dat, "Dq_G_q1",   "Dq_T_q1",   "Shannon\n(q=1)")
p_dq2   <- make_dumbbell(dat, "Dq_G_q2",   "Dq_T_q2",   "Simpson\n(q=2)")
p_ce05  <- make_dumbbell(dat, "CE_G_q0.5", "CE_T_q0.5", "Contribution\nevenness (q=0.5)")

jaccard_cols <- grep("^jaccard_", names(dat), value = TRUE)

mat <- dat %>%
  select(group, all_of(jaccard_cols)) %>%
  column_to_rownames("group") %>%
  as.matrix()

my_color <- colorRamp2(c(0, 0.25, 0.5, 0.75, 1), 
                       c("#F5F6E6", "#93D4B9", "#44B3C2", "#2178B4", "#1C3387"))

ht <- Heatmap(
  mat,
  name = "Jaccard\nsimilarity",
  col = my_color,                  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 8),
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 45,    
  column_title = "Jaccard similarity"
)

pdf("FigS6_heatmap.pdf", width = 7.5, height = 7.5)
draw(ht)
dev.off()

p_final <- (p_dq0 | p_dq05 | p_dq1 | p_dq2 | p_ce05) +
  plot_layout(widths = c(1, 1, 1, 1, 1, 1.2))


view_plot <- p_final + canvas(width = 18, height = 10)
print(view_plot)
ggsave("FigS6_lollipop.pdf", p_final, width = 18, height = 10, units = "in")


mat_rho <- dat %>%
  select(group, spearman_rho) %>%
  column_to_rownames("group") %>%
  as.matrix()
colnames(mat_rho) <- "Spearman's rho"

my_color_rho <- colorRamp2(
  c(0, 0.25, 0.5, 0.75, 1),
  c("#FFFFFF", "#E0E0E0", "#BDBDBD", "#737373", "#000000") 
)

ht_rho <- Heatmap(
  mat_rho,
  name = "Spearman\nrho",
  col = my_color_rho,
  cluster_rows = FALSE,
  cluster_columns = FALSE,          
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 8),
  show_column_names = TRUE,
  column_names_rot = 0,
  column_names_gp = gpar(fontsize = 10, fontface = "bold"),
  column_names_centered = TRUE,
  rect_gp = gpar(col = "white", lwd = 1),
  column_title = "Spearman correlation",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  width = unit(1.5, "cm")
)

pdf("FigS6_Spearman_heatmap.pdf", width = 7.5, height = 7.5)
draw(ht_rho)
dev.off()
