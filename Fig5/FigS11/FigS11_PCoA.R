library(vegan)
library(dplyr)
library(ggplot2)
library(ggview)
library(ggpubr)

# replace input files with other compositions
metaT <- read.csv("vsd_metaT.csv")

meta_ex <- read.delim("metadata_sup_temperature.tsv", header = TRUE, sep = "\t")
rownames(meta_ex) <- meta_ex$sampleID
meta_ex$sampleID <- NULL
numeric_vars <- sapply(meta_ex, is.numeric)
vars_to_use <- names(numeric_vars)[numeric_vars]
complete_samples <- rownames(meta_ex)[complete.cases(meta_ex[, vars_to_use])]

common_samples <- intersect(colnames(metaT), complete_samples)
metaT <- metaT[, common_samples, drop = FALSE]
meta_ex <- meta_ex[common_samples, , drop = FALSE]

meta_ex$location_group <- as.factor(meta_ex$location_group)
meta_ex$tech_group <- as.factor(meta_ex$tech_group)
data_community <- t(metaT)
dist_bray <- vegdist(data_community, method = "bray", binary = FALSE)

pcoa_full <- cmdscale(dist_bray, k = 7, eig = TRUE)
pcoa_coords <- pcoa_full$points
rownames(pcoa_coords) <- rownames(data_community)

pcoa_df <- data.frame(
  SampleID = rownames(pcoa_coords),
  PCoA1 = pcoa_coords[, 1],
  PCoA2 = pcoa_coords[, 2],
  location_group = meta_ex[rownames(pcoa_coords), "location_group"],
  tech_group = meta_ex[rownames(pcoa_coords), "tech_group"]
)

eig <- pcoa_full$eig
total_var <- sum(eig)
expl_prop1 <- round(eig[1] / total_var * 100, 2)
expl_prop2 <- round(eig[2] / total_var * 100, 2)

permanova_location <- adonis2(dist_bray ~ location_group, 
                              data = meta_ex, 
                              permutations = 999)

permanova_tech <- adonis2(dist_bray ~ tech_group, 
                          data = meta_ex, 
                          permutations = 999)

permanova_interaction <- adonis2(dist_bray ~ location_group * tech_group, 
                                 data = meta_ex, 
                                 permutations = 999)

location_colors <- c(
  "Dongguan" = "#B9539F",
  "Foshan" = "#66C7C2",
  "Guangzhou" = "#DB7092",
  "Shenzhen" = "#ACA935",
  "Zhanjiang" = "#7F1417",
  "Zhongshan" = "#1A6532",
  "Zhuhai" = "#F68C20"
)

tech_colors <- c(
  "AAO" = "#807FAB",
  "AO" = "#7FB3DF",
  "MBR" = "#CCE9EB",
  "OD" = "#F0DDC4",
  "SBR" = "#FB827F"
)

p_pcoa_location <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = location_group)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(aes(group = location_group), type = "t", linetype = 2, linewidth = 0.6) +
  scale_color_manual(values = location_colors, name = "Location Group", guide = "none") +
  labs(
    x = paste0("PCoA1 (", expl_prop1, "%)"),
    y = paste0("PCoA2 (", expl_prop2, "%)")
  ) +
  theme_test() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold")
  ) +
  annotate("text", x = -Inf, y = Inf, 
           label = paste0("PERMANOVA\nR2 = ", round(permanova_location$R2[1], 3),
                          "\np = ", format(permanova_location$`Pr(>F)`[1], digits = 3, scientific = TRUE)),
           hjust = -0.1, vjust = 1.5, size = 4, family = "serif")

p_pcoa_tech <- ggplot(pcoa_df, aes(x = PCoA1, y = PCoA2, color = tech_group)) +
  geom_point(size = 4, alpha = 0.8) +
  stat_ellipse(aes(group = tech_group), type = "t", linetype = 2, linewidth = 0.6) +
  scale_color_manual(values = tech_colors, name = "Tech Group", guide = "none") +
  labs(
    x = paste0("PCoA1 (", expl_prop1, "%)"),
    y = paste0("PCoA2 (", expl_prop2, "%)")
  ) +
  theme_test() +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold")
  ) +
  annotate("text", x = -Inf, y = Inf,
           label = paste0("PERMANOVA\nR2 = ", round(permanova_tech$R2[1], 3),
                          "\np = ", format(permanova_tech$`Pr(>F)`[1], digits = 3, scientific = TRUE)),
           hjust = -0.1, vjust = 1.5, size = 4, family = "serif")

ggsave("FigS11_PCoA_location_group_metaT.pdf", plot = p_pcoa_location, width = 7, height = 7)
ggsave("FigS11_PCoA_tech_group_metaT.pdf", plot = p_pcoa_tech, width = 7, height = 7)