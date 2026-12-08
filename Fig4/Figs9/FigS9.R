library(readxl)
library(ggplot2)
library(ggbreak)
library(dplyr)
library(tidyr)
library(ggview)
library(corrplot)

fmt_pval <- function(p, digits = 2) {
  if (is.na(p)) return("p = NA")
  if (p <= 0) return("p = 0")
  sprintf("p = %.*e", digits, p)
}

rel_df <- read_excel("relationship.xlsx")
meta_df <- read.delim("metadata_sup_temperature.tsv", stringsAsFactors = FALSE)

x_var <- "Mean of competition index"
y_var <- "Mean of complementary index"

data1 <- rel_df %>%
  select(sampleID, all_of(c(x_var, y_var))) %>%
  na.omit()

corr_comp_compl_r <- cor.test(data1[[x_var]], data1[[y_var]])$estimate
corr_comp_compl_p <- cor.test(data1[[x_var]], data1[[y_var]])$p.value

label_text <- paste0("r = ", round(corr_comp_compl_r, 3), "\n", fmt_pval(corr_comp_compl_p))

x_range <- range(data1[[x_var]])
y_range <- range(data1[[y_var]])
x_pos <- x_range[1] + 0.02 * diff(x_range)
y_pos <- y_range[2] - 0.05 * diff(y_range)

p1 <- ggplot(data1, aes(x = .data[[x_var]], y = .data[[y_var]])) +
  geom_point(shape = 21, size = 5, alpha = 1, fill = "#E4E4E4", color = "#7D7D7D") +
  geom_smooth(method = "lm", se = TRUE, color = "#7D7D7D", linetype = "solid", lwd = 1.5) +
  annotate("text", x = x_pos, y = y_pos, label = label_text, hjust = 0, vjust = 1, size = 4, family = "serif") +
  theme_classic() +
  theme(axis.title.x = element_blank(), axis.title.y = element_blank())

view_plot <- p1 + canvas(width = 7, height = 7)
print(view_plot)
ggsave("FigS9A.pdf", plot = p1, width = 7, height = 7)

data2_raw <- rel_df %>%
  select(
    sampleID,
    `Number of active species`,
    `Mean of competition index`,
    `Mean of complementary index`
  ) %>%
  na.omit()

data2_long <- data2_raw %>%
  pivot_longer(
    cols = c(`Mean of competition index`, `Mean of complementary index`),
    names_to = "index_type",
    values_to = "Mean of metabolic index"
  ) %>%
  mutate(
    index_type = recode(index_type,
                        "Mean of competition index" = "Competition",
                        "Mean of complementary index" = "Complementary")
  )

corr_comp_active_r <- cor.test(data2_raw$`Mean of competition index`, data2_raw$`Number of active species`)$estimate
corr_comp_active_p <- cor.test(data2_raw$`Mean of competition index`, data2_raw$`Number of active species`)$p.value
label_comp <- paste0("Competition:\nr = ", round(corr_comp_active_r, 3), "\n", fmt_pval(corr_comp_active_p))

corr_compl_active_r <- cor.test(data2_raw$`Mean of complementary index`, data2_raw$`Number of active species`)$estimate
corr_compl_active_p <- cor.test(data2_raw$`Mean of complementary index`, data2_raw$`Number of active species`)$p.value
label_compl <- paste0("Complementary:\nr = ", round(corr_compl_active_r, 3), "\n", fmt_pval(corr_compl_active_p))

x_min <- min(data2_long$`Number of active species`)
x_max <- max(data2_long$`Number of active species`)
y_min <- 0.16
y_max <- 0.502
x_left  <- x_min + 0.02 * (x_max - x_min)
x_right <- x_max - 0.02 * (x_max - x_min)
y_top   <- y_max - 0.03 * (y_max - y_min)

p2 <- ggplot(data2_long, aes(
  x = `Number of active species`,
  y = `Mean of metabolic index`,
  fill = index_type,
  color = index_type)) +
  geom_point(shape = 21, size = 5, alpha = 1) +
  geom_smooth(method = "lm", se = TRUE, linetype = "solid", lwd = 1.5) +
  scale_color_manual(values = c("Competition" = "#FED06E", "Complementary" = "#73BCD5")) +
  scale_fill_manual(values = c("Competition" = "#FDE5B2", "Complementary" = "#ABDCE0")) +
  scale_y_continuous(limits = c(0.160, 0.502), breaks = seq(0.160, 0.502, by = 0.02)) +
  guides(fill = "none", color = "none") +
  annotate("text", x = x_left,  y = y_top, label = label_comp,  hjust = 0, vjust = 1, size = 3.5, family = "serif") +
  annotate("text", x = x_right, y = y_top, label = label_compl, hjust = 1, vjust = 1, size = 3.5, family = "serif") +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.ticks.y.right = element_blank(),
    axis.text.y.right = element_blank(),
    axis.line.y.right = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank()
  ) +
  scale_y_break(breaks = c(0.18, 0.48))
view_plot <- p2 + canvas(width = 7, height = 7)
print(view_plot)
ggsave("FigS9B.pdf", plot = p2, width = 7, height = 7)

plot_species_drg <- function(data, drg_var, drg_name, file_name) {
  data_long <- data %>%
    pivot_longer(
      cols = c(`Mean of competition index`, `Mean of complementary index`),
      names_to = "index_type",
      values_to = "Mean of metabolic index"
    ) %>%
    mutate(
      index_type = recode(index_type,
                          "Mean of competition index" = "Competition",
                          "Mean of complementary index" = "Complementary")
    )
  
  corr_comp <- cor.test(data[[drg_var]], data$`Mean of competition index`)
  corr_compl <- cor.test(data[[drg_var]], data$`Mean of complementary index`)
  
  label_comp <- paste0("Competition:\nr = ", round(corr_comp$estimate, 3), "\n", fmt_pval(corr_comp$p.value))
  label_compl <- paste0("Complementary:\nr = ", round(corr_compl$estimate, 3), "\n", fmt_pval(corr_compl$p.value))
  
  x_min <- min(data[[drg_var]])
  x_max <- max(data[[drg_var]])
  y_min <- 0.16
  y_max <- 0.502
  x_left <- x_min + 0.02 * (x_max - x_min)
  x_right <- x_max - 0.02 * (x_max - x_min)
  y_top <- y_max - 0.03 * (y_max - y_min)
  
  p <- ggplot(data_long, aes(
    x = .data[[drg_var]],
    y = `Mean of metabolic index`,
    fill = index_type,
    color = index_type)) +
    geom_point(shape = 21, size = 5, alpha = 1) +
    geom_smooth(method = "lm", se = TRUE, linetype = "solid", lwd = 1.5) +
    scale_color_manual(values = c("Competition" = "#FED06E", "Complementary" = "#73BCD5")) +
    scale_fill_manual(values = c("Competition" = "#FDE5B2", "Complementary" = "#ABDCE0")) +
    scale_y_continuous(limits = c(0.160, 0.502), breaks = seq(0.160, 0.502, by = 0.02)) +
    guides(fill = "none", color = "none") +
    annotate("text", x = x_left, y = y_top, label = label_comp, hjust = 0, vjust = 1, size = 3.5, family = "serif") +
    annotate("text", x = x_right, y = y_top, label = label_compl, hjust = 1, vjust = 1, size = 3.5, family = "serif") +
    theme_classic() +
    theme(
      legend.position = "none",
      axis.ticks.y.right = element_blank(),
      axis.text.y.right = element_blank(),
      axis.line.y.right = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank()
    ) +
    scale_y_break(breaks = c(0.18, 0.48))
  
  view_plot <- p + canvas(width = 7, height = 7)
  print(view_plot)
  ggsave(file_name, plot = p, width = 7, height = 7)
}

data5_2 <- rel_df %>%
  select(sampleID, mean_downregulated_genes, `Mean of competition index`, `Mean of complementary index`) %>%
  na.omit()
plot_species_drg(data5_2, "mean_downregulated_genes", "Species Downregulated DRGs", "FigS9C.pdf")

merged_df <- inner_join(
  rel_df %>%
    select(sampleID,
           significant_genes_in_sample,
           upregulated_in_sample,
           downregulated_in_sample,
           mean_significant_genes,
           mean_upregulated_genes,
           mean_downregulated_genes,
           `Mean of competition index`,
           `Mean of complementary index`,
           `Number of active species`),
  meta_df %>%
    select(sampleID,
           COD_inf, TP_inf, TN_inf, ammonium_inf, conductivity_inf,
           treatment_capacity, COD_TN_inf, COD_TP_inf, TN_TP_inf, Temperature),
  by = "sampleID"
) %>%
  na.omit()

bio_vars <- c(
  "significant_genes_in_sample",
  "upregulated_in_sample",
  "downregulated_in_sample",
  "mean_significant_genes",
  "mean_upregulated_genes",
  "mean_downregulated_genes",
  "Mean of competition index",
  "Mean of complementary index",
  "Number of active species"
)

env_vars <- c(
  "COD_inf", "TP_inf", "TN_inf", "ammonium_inf", "conductivity_inf",
  "treatment_capacity", "COD_TN_inf", "COD_TP_inf", "TN_TP_inf", "Temperature"
)

cor_mat <- matrix(NA, nrow = length(bio_vars), ncol = length(env_vars))
p_mat   <- matrix(NA, nrow = length(bio_vars), ncol = length(env_vars))

for (i in seq_along(bio_vars)) {
  for (j in seq_along(env_vars)) {
    test <- cor.test(merged_df[[bio_vars[i]]], merged_df[[env_vars[j]]], method = "pearson")
    cor_mat[i, j] <- test$estimate
    p_mat[i, j]   <- test$p.value
  }
}

rownames(cor_mat) <- c(
  "Community Total DRGs",
  "Community Upregulated DRGs",
  "Community Downregulated DRGs",
  "Species Total DRGs",
  "Species Upregulated DRGs",
  "Species Downregulated DRGs",
  "Competition",
  "Complementary",
  "Active Species"
)
colnames(cor_mat) <- env_vars

pdf(file = "FigS9D.pdf", width = 12, height = 10)

corrplot(
  cor_mat,
  method = "color",
  type = "full",
  tl.col = "black",
  tl.srt = 45,
  tl.cex = 0.9,
  cl.cex = 1.0,
  mar = c(1, 0, 1, 0),
  addCoef.col = "black",
  number.cex = 0.7,
  number.font = 1,
  outline = TRUE,
  addgrid.col = "gray90"
)

dev.off()
