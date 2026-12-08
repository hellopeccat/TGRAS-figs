library(openxlsx)
library(ggplot2)
library(ggrepel)
library(ggview)
library(ggalluvial)
library(dplyr)
library(tidyr)

data_b <- read.xlsx("means_stats.xlsx")

colors <- c(
  "Pseudomonadota" = "#FF4F4C",
  "Patescibacteria" = "#548FD1",
  "Chloroflexota" = "#73C5BE",
  "Bacteroidota" = "#E8EFA7",
  "Actinomycetota" = "#EF905C",
  "Acidobacteriota" = "#98C8F3",
  "Planctomycetota" = "#2EA99D",
  "Bdellovibrionota" = "#BADCBC",
  "Armatimonadota" = "#FA721E",
  "Myxococcota" = "#AFB28E",
  "Gemmatimonadota" = "#BAAB00"
)
colors["Others"] <- "#233D40"

data_to_label <- subset(data_b, metaG_mean >= 1 | metaT_mean >= 1)

data_b$label <- ifelse(data_b$genus == "unclassified",
                       ifelse(data_b$family != "unclassified", paste("unclassified", data_b$family),
                              ifelse(data_b$order != "unclassified", paste("unclassified", data_b$order),
                                     ifelse(data_b$class != "unclassified", paste("unclassified", data_b$class),
                                            "unclassified"))),
                       data_b$genus)

data_to_label$label <- ifelse(data_to_label$genus == "unclassified",
                              ifelse(data_to_label$family != "unclassified", paste("unclassified", data_to_label$family),
                                     ifelse(data_to_label$order != "unclassified", paste("unclassified", data_to_label$order),
                                            ifelse(data_to_label$class != "unclassified", paste("unclassified", data_to_label$class),
                                                   "unclassified"))),
                              data_to_label$genus)

p_b <- ggplot(data_b, aes(x = metaG_mean, y = metaT_mean, fill = phylum)) +
  geom_hline(yintercept = 1, size = 1, linetype = 'dashed', col = "red") +
  geom_vline(xintercept = 1, size = 1, linetype = 'dashed', col = "red") +
  geom_point(shape = 21, size = 5, stroke = 1, alpha = 1, color = "black") +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  geom_text_repel(
    data = data_to_label,
    aes(label = label),
    box.padding = 0.33,
    point.padding = 0.5,
    segment.color = 'grey50',
    fontface = "italic",
    size = 5
  ) +
  theme_test(base_size = 17) +
  theme(legend.position = "none")

view_plot <- p_b + canvas(width = 7.5, height = 7.5)
print(view_plot)
ggsave("Fig2c_genus.pdf", plot = p_b, width = 7.5, height = 7.5)

# replace metaT with metaG input for another pic
rel_phy <- read.csv("metaT_phylum_relative_abundance_updated.csv", header = TRUE)

selected_phyla <- c(
  "Pseudomonadota",
  "Patescibacteria",
  "Chloroflexota",
  "Bacteroidota",
  "Actinomycetota",
  "Acidobacteriota",
  "Planctomycetota",
  "Bdellovibrionota",
  "Armatimonadota",
  "Myxococcota",
  "Gemmatimonadota"
)

rel_phy$phylum <- ifelse(rel_phy$phylum %in% selected_phyla, rel_phy$phylum, "Others")

sample_cols <- setdiff(names(rel_phy), "phylum")
rel_phy_agg <- rel_phy %>%
  group_by(phylum) %>%
  summarise(across(all_of(sample_cols), sum, na.rm = TRUE))

rel_long <- rel_phy_agg %>%
  pivot_longer(cols = -phylum, names_to = "sample", values_to = "abun") %>%
  mutate(grazing = sample, depth = "Depth")

mypal <- c(
  "Pseudomonadota" = "#FF4F4C",
  "Patescibacteria" = "#548FD1",
  "Chloroflexota" = "#73C5BE",
  "Bacteroidota" = "#E8EFA7",
  "Actinomycetota" = "#EF905C",
  "Acidobacteriota" = "#98C8F3",
  "Planctomycetota" = "#2EA99D",
  "Bdellovibrionota" = "#BADCBC",
  "Armatimonadota" = "#FA721E",
  "Myxococcota" = "#AFB28E",
  "Gemmatimonadota" = "#BAAB00",
  "Others" = "#233D40"
)

rel_area <- ggplot(data = rel_long,
                   aes(x = grazing, y = abun, fill = reorder(phylum, -abun), colour = reorder(phylum, -abun),
                       stratum = reorder(phylum, -abun), alluvium = reorder(phylum, -abun))) +
  geom_alluvium(alpha = 1) +
  geom_stratum(width = 0.5, size = 0.2, color = "white") +
  theme_bw() +
  scale_fill_manual(values = mypal, name = "Phylum") +
  scale_color_manual(values = mypal, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = unit(0, units = "cm"),
    axis.line.y.left = element_line(color = "black", size = 0.3),
    axis.line.x.bottom = element_blank(),
    axis.text.x = element_blank(),
    axis.text = element_text(face = "bold", size = 12, color = "black"),
    axis.title = element_blank(),
    legend.title = element_blank(),
    legend.text = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_line(size = 0.3),
    legend.position = "none"
  )

view_plot <- rel_area + canvas(width = 7.5, height = 2.5)
print(view_plot)

ggsave("Fig2b_metaT_phylum.pdf", plot = rel_area, width = 7.5, height = 2.5)
