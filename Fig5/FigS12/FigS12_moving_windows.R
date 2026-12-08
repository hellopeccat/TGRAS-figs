library(vegan)
library(EcolUtils)
library(ggplot2)
library(ggh4x)
library(ggview)

# for wastewater treatment functions, replace input files with those of "function" suffix
metaT <- read.csv("vsd_metaT.csv")
metaG <- read.csv("vsd_metaG.csv")
taxo  <- read.csv("vsd_taxo_new.csv")

env_var <- read.delim("metadata_sup_temperature.tsv", header = TRUE, sep = "\t")
rownames(env_var) <- env_var$sampleID
env_var <- env_var[, -1]

common_samples <- intersect(intersect(colnames(metaT), colnames(metaG)), 
                            intersect(colnames(taxo), rownames(env_var)))
metaT <- metaT[, common_samples]
metaG <- metaG[, common_samples]
taxo <- taxo[, common_samples]
env_var <- env_var[common_samples, ]
all(colnames(metaT) == rownames(env_var))

# replace $treatment_capacity with other variables
env_var_target <- env_var$treatment_capacity

metaT_dist <- as.matrix(vegdist(t(metaT), method = "euclidean"))
metaG_dist <- as.matrix(vegdist(t(metaG), method = "euclidean"))
taxo_dist  <- as.matrix(vegdist(t(taxo),  method = "euclidean"))

eco_windows_taxo  <- smwda(taxo_dist,  env_var_target, w.size = 10, nrep = 1000, probs = c(0.025, 0.975))
eco_windows_metaT <- smwda(metaT_dist, env_var_target, w.size = 10, nrep = 1000, probs = c(0.025, 0.975))
eco_windows_metaG <- smwda(metaG_dist, env_var_target, w.size = 10, nrep = 1000, probs = c(0.025, 0.975))

df_taxo <- eco_windows_taxo$windows
df_taxo$source <- "taxo"
df_taxo <- df_taxo[order(df_taxo$env.var.mean), ]

df_metaT <- eco_windows_metaT$windows
df_metaT$source <- "metaT"
df_metaT <- df_metaT[order(df_metaT$env.var.mean), ]

df_metaG <- eco_windows_metaG$windows
df_metaG$source <- "metaG"
df_metaG <- df_metaG[order(df_metaG$env.var.mean), ]

windows_df <- rbind(df_taxo, df_metaG, df_metaT)

windows_df$source_label <- ifelse(
  windows_df$source == "taxo",
  "Taxonomic Distance",
  ifelse(
    windows_df$source == "metaG",
    "Functional Distance (metaG)",
    "Functional Distance (metaT)"
  )
)

color_taxo <- "#ECF8BC"
color_metaG <- "#CF4D42"
color_metaT <- "#2178B4"

border_colors <- c(
  taxo = color_taxo,
  metaG = color_metaG,
  metaT = color_metaT
)

windows_df$sign_source <- interaction(windows_df$sign, windows_df$source)

fill_mapping <- c(
  "N.S.taxo"  = "white",
  "sign.taxo" = "#ECF8BC",
  "N.S.metaG"  = "white",
  "sign.metaG" = "#CF4D42",
  "N.S.metaT" = "white",
  "sign.metaT" = "#2178B4"
)

major_breaks <- pretty(windows_df$env.var.mean, n = 5)

p <- ggplot(windows_df, aes(x = env.var.mean, y = stat.real.zscore)) +
  
  geom_line(
    data = subset(windows_df, source == "taxo"),
    aes(group = 1, color = source_label),
    linetype = 1, size = 0.8
  ) +
  
  geom_line(
    data = subset(windows_df, source == "metaG"),
    aes(group = 1, color = source_label),
    linetype = 1, size = 0.8
  ) +
  
  geom_line(
    data = subset(windows_df, source == "metaT"),
    aes(group = 1, color = source_label),
    linetype = 1, size = 0.8
  ) +
  
  geom_point(
    aes(
      fill  = sign_source,
      alpha = sign,
      color = source_label
    ),
    shape = 21,
    stroke = 1,
    size = 3
  ) +
  
  scale_color_manual(
    values = c("Taxonomic Distance" = color_taxo, "Functional Distance (metaG)" = color_metaG, "Functional Distance (metaT)" = color_metaT),
    guide = guide_legend(override.aes = list(fill = NA, alpha = 1, shape = 21, size = 3))
  ) +
  scale_fill_manual(values = fill_mapping, guide = "none") +
  scale_alpha_manual(
    values = c("N.S" = 0.5, "sign" = 1),
    guide = "none"  # 通常不单独显示 alpha 图例
  ) +
  labs(
    x = "Environmental Variable Mean (COD_TN)",
    y = "Z-Score",
    color = "Distance Type",
    fill = "Significance"
  ) +
  
  scale_x_continuous(
    name = "Environmental Variable Mean (COD_TN)",
    breaks = major_breaks,
    #minor_breaks = minor_breaks,
    guide = guide_axis(minor.ticks = TRUE)
  )+
  scale_y_continuous(
    name = "Z-Score",
    breaks = pretty(windows_df$stat.real.zscore, n = 5),
    minor_breaks = pretty(windows_df$stat.real.zscore, n = 10)
  )+ 
  theme_test() +
  theme(
    legend.position = "top",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    plot.title = element_text(size = 14),
    panel.grid.major = element_line(color = "gray90", size = 0.3),
    #panel.grid.minor = element_line(color = "gray95", size = 0.2),
    axis.ticks = element_line(color = "black", size = 0.3)
  )

view_plot <- p + canvas(width =4.5, height =3)
print(view_plot)

ggsave("FigS12_overall_treatment_capacity.pdf", plot = p, width = 4.5, height = 3)