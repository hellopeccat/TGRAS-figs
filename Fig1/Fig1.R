library(tidyverse)
library(jsonlite)
library(patchwork)
library(ggview)
library(openxlsx)
library(ggplot2)
library(tidyr)
library(dplyr)
library(forcats)
library(readxl)

file_path <- "bin_stats_ext.tsv"
lines <- readLines(file_path, warn = FALSE)

extract_data <- function(line) {
  pattern_completeness <- "'Completeness':\\s*([0-9]+\\.?[0-9]*)"
  pattern_contamination <- "'Contamination':\\s*([0-9]+\\.?[0-9]*)"
  line <- as.character(line)
  parts <- unlist(strsplit(line, "\t", fixed = TRUE))
  bin_name <- parts[1]
  completeness <- as.numeric(str_match(line, pattern_completeness)[2])
  contamination <- as.numeric(str_match(line, pattern_contamination)[2])
  if (all(!is.na(c(completeness, contamination)))) {
    return(list(bin_name = bin_name, Completeness = completeness, Contamination = contamination))
  } else {
    return(NULL)
  }
}

parsed_data <- lapply(lines, extract_data)
parsed_data <- Filter(Negate(is.null), parsed_data)
df_metrics <- bind_rows(parsed_data)
df_metrics$bin_name <- as.character(df_metrics$bin_name)

df_qa <- read.delim("quality_assessment.tsv", header = TRUE, stringsAsFactors = FALSE)
df_combined <- left_join(df_metrics, df_qa, by = "bin_name")

active_bins <- read.table("filtered_metaT_10_mag_list.tsv", header = FALSE, stringsAsFactors = FALSE)
df_active <- df_combined %>% filter(bin_name %in% active_bins$V1)
df_active_hq <- df_active %>% filter(Completeness > 90, Contamination < 5)
df_active_strict_hq <- df_active_hq %>% filter(rrna_quality == "TRUE", trna_quality == "TRUE")

active_hq_count <- nrow(df_active_hq)
active_strict_hq_count <- nrow(df_active_strict_hq)
active_hq_count <- active_hq_count - active_strict_hq_count
active_mq_count <- 3633 - active_hq_count - active_strict_hq_count

hq_count <- df_combined %>% filter(Completeness > 90, Contamination < 5) %>% nrow()
strict_hq_count <- df_combined %>% filter(Completeness > 90, Contamination < 5, rrna_quality == "TRUE", trna_quality == "TRUE") %>% nrow()
hq_count <- hq_count - strict_hq_count
mq_count <- 4835 - hq_count - strict_hq_count

dormant_hq_count <- hq_count - active_hq_count
dormant_strict_hq_count <- strict_hq_count - active_strict_hq_count
dormant_mq_count <- mq_count - active_mq_count

df_piedonut <- data.frame(
  total_v = c(mq_count, mq_count, hq_count, hq_count, strict_hq_count, strict_hq_count),
  split_v = c(active_mq_count, dormant_mq_count, active_hq_count, dormant_hq_count, active_strict_hq_count, dormant_strict_hq_count),
  split_group = c("active_mq_count", "dormant_mq_count", "active_hq_count", "dormant_hq_count", "active_strict_hq_count", "dormant_strict_hq_count"),
  total_group = c("mq_count", "mq_count", "hq_count", "hq_count", "strict_hq_count", "strict_hq_count")
)

hsize <- 3
df_piedonut <- df_piedonut %>% mutate(x = hsize) %>% arrange(split_v)

p_a <- ggplot(df_piedonut, aes(x = hsize, y = split_v, fill = factor(split_group, levels = c(
  "dormant_hq_count", "active_hq_count",
  "dormant_mq_count", "active_mq_count",
  "dormant_strict_hq_count", "active_strict_hq_count"
)))) +
  geom_col(color = "white") +
  geom_text(aes(label = split_v), position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y") +
  scale_fill_manual(values = c("gray", "#D0DC62", "gray", "#89B0D3", "gray", "#EA7C70")) +
  xlim(c(0.2, hsize + 0.5)) +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank()
  )

print(p_a)
ggsave("Fig1a_donut.pdf", plot = p_a, width = 8, height = 6)

extract_data2 <- function(line) {
  bin_name <- str_match(line, "^(\\S+)")[2]
  pattern_completeness <- "'Completeness':\\s*([0-9]+\\.?[0-9]*)"
  pattern_contamination <- "'Contamination':\\s*([0-9]+\\.?[0-9]*)"
  pattern_n50_contigs <- "'N50 \\(contigs\\)':\\s*([0-9]+)"
  pattern_contigs_count <- "'# contigs':\\s*([0-9]+)"
  completeness <- as.numeric(str_match(line, pattern_completeness)[2])
  contamination <- as.numeric(str_match(line, pattern_contamination)[2])
  n50_contigs <- as.numeric(str_match(line, pattern_n50_contigs)[2])
  contigs_count <- as.numeric(str_match(line, pattern_contigs_count)[2])
  if (all(!is.na(c(bin_name, completeness, contamination, n50_contigs, contigs_count)))) {
    return(list(Bin = bin_name, Completeness = completeness, Contamination = contamination, N50_contigs = n50_contigs, contigs_count = contigs_count))
  } else {
    return(NULL)
  }
}

parsed_data2 <- lapply(lines, extract_data2)
parsed_data2 <- Filter(Negate(is.null), parsed_data2)
df_b <- bind_rows(parsed_data2)

active_bins_b <- readLines("filtered_metaT_10_mag_list.tsv", warn = FALSE)
df_b$is_active <- df_b$Bin %in% active_bins_b
df_long <- df_b %>% pivot_longer(cols = c(Completeness, Contamination, N50_contigs, contigs_count), names_to = "Metric", values_to = "Value")
df_long <- df_long %>% mutate(Value = ifelse(Metric %in% c("N50_contigs", "contigs_count"), log10(Value), Value))

colors <- list(
  "Completeness (%)" = list(light = "#EC2425", dark = "#F37171"),
  "Contamination (%)" = list(light = "#4A92CE", dark = "#8CBAE0"),
  "N50 (log10)" = list(light = "#88C18C", dark = "#BDDDBF"),
  "Number of contigs (log10)" = list(light = "#FF6600", dark = "#FFB27D")
)

colors_active <- list(
  "Completeness (%)" = list(light = "#A20E0E", dark = "#EF3D3D"),
  "Contamination (%)" = list(light = "#23557F", dark = "#2F79B7"),
  "N50 (log10)" = list(light = "#356538", dark = "#59A75F"),
  "Number of contigs (log10)" = list(light = "#BC4C00", dark = "#FF8837")
)

create_violin_plot <- function(df, metric, x_range = NULL){
  axis_label <- switch(metric,
                       "Completeness" = "Completeness (%)",
                       "Contamination" = "Contamination (%)",
                       "N50_contigs" = "N50 (log10)",
                       "contigs_count" = "Number of contigs (log10)")
  if (!(axis_label %in% names(colors))) {
    stop(paste("No color defined for", axis_label))
  }
  p <- ggplot(df %>% filter(Metric == metric), aes(x = Value, y = factor(1))) +
    geom_violin(trim = FALSE, position = position_dodge(width = 0.8), scale = "width", width = 1.4, fill = colors[[axis_label]]$dark) +
    geom_boxplot(width = 0.4, position = position_dodge(width = 0.8), fill = colors[[axis_label]]$light) +
    theme_void() +
    labs(x = axis_label, y = "") +
    theme_classic(base_size = 20) +
    theme(axis.text.y = element_blank(),
          legend.position = "none",
          axis.line.x = element_line(colour = "black", size = 0.5, linetype = "solid"),
          axis.ticks.x = element_line(colour = "black", size = 0.5),
          axis.line.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.border = element_blank())
  if (metric == "N50_contigs") {
    if(!is.null(x_range)){
      p <- p + scale_x_continuous(limits = x_range, breaks = seq(3.5, 6.5, by = 1), labels = seq(3.5, 6.5, by = 1))
    } else {
      p <- p + scale_x_continuous(breaks = seq(3.5, 6.5, by = 1), labels = seq(3.5, 6.5, by = 1))
    }
  } else if (!is.null(x_range)) {
    p <- p + xlim(x_range[1], x_range[2])
  }
  return(p)
}

create_violin_plot_active <- function(df, metric, x_range = NULL){
  axis_label <- switch(metric,
                       "Completeness" = "Completeness (%)",
                       "Contamination" = "Contamination (%)",
                       "N50_contigs" = "N50 (log10)",
                       "contigs_count" = "Number of contigs (log10)")
  if (!(axis_label %in% names(colors_active))) {
    stop(paste("No color defined for", axis_label))
  }
  p1 <- ggplot(df %>% filter(Metric == metric), aes(x = Value, y = factor(1))) +
    geom_violin(data = subset(df_long, is_active == TRUE), trim = FALSE, position = position_dodge(width = 0.8), scale = "width", width = 1.4, fill = colors_active[[axis_label]]$dark) +
    geom_boxplot(data = subset(df_long, is_active == TRUE), width = 0.4, position = position_dodge(width = 0.8), fill = colors_active[[axis_label]]$light) +
    theme_void() +
    labs(x = axis_label, y = "") +
    theme_classic(base_size = 20) +
    labs(x = axis_label, y = "") +
    theme(axis.text.y = element_blank(),
          legend.position = "none",
          axis.line.x = element_line(colour = "black", size = 0.5, linetype = "solid"),
          axis.ticks.x = element_line(colour = "black", size = 0.5),
          axis.line.y = element_blank(),
          axis.ticks.y = element_blank(),
          panel.border = element_blank())
  if (metric == "N50_contigs") {
    if(!is.null(x_range)){
      p1 <- p1 + scale_x_continuous(limits = x_range, breaks = seq(3.5, 6.5, by = 1), labels = seq(3.5, 6.5, by = 1))
    } else {
      p1 <- p1 + scale_x_continuous(breaks = seq(3.5, 6.5, by = 1), labels = seq(3.5, 6.5, by = 1))
    }
  } else if (!is.null(x_range)) {
    p1 <- p1 + xlim(x_range[1], x_range[2])
  }
  return(p1)
}

x_ranges <- list(
  "Completeness" = c(50, 100),
  "Contamination" = c(0, 10),
  "N50_contigs" = range(df_long %>% filter(Metric == "N50_contigs") %>% pull(Value)),
  "contigs_count" = range(df_long %>% filter(Metric == "contigs_count") %>% pull(Value))
)

p_completeness <- create_violin_plot(df_long, "Completeness", x_ranges[["Completeness"]])
p_contamination <- create_violin_plot(df_long, "Contamination", x_ranges[["Contamination"]])
p_n50_contigs <- create_violin_plot(df_long, "N50_contigs", x_ranges[["N50_contigs"]])
p_contigs_count <- create_violin_plot(df_long, "contigs_count", x_ranges[["contigs_count"]])

combined_plot_b <- p_completeness / p_contamination / p_n50_contigs / p_contigs_count
p_b <- combined_plot_b + canvas(width = 7, height = 7)

p1_completeness <- create_violin_plot_active(df_long, "Completeness", x_ranges[["Completeness"]])
p1_contamination <- create_violin_plot_active(df_long, "Contamination", x_ranges[["Contamination"]])
p1_n50_contigs <- create_violin_plot_active(df_long, "N50_contigs", x_ranges[["N50_contigs"]])
p1_contigs_count <- create_violin_plot_active(df_long, "contigs_count", x_ranges[["contigs_count"]])

combined_plot_active <- p1_completeness / p1_contamination / p1_n50_contigs / p1_contigs_count
p1_b <- combined_plot_active + canvas(width = 7, height = 7)

print(p1_b)

ggsave("Fig1b_all_mags.pdf", plot = combined_plot_b, width = 7, height = 7)
ggsave("Fig1b_active_mags.pdf", plot = combined_plot_active, width = 7, height = 7)

genus_df <- read.csv("genus_coverage.csv")
species_df <- read.csv("species_coverage.csv")

genus_long <- genus_df %>% pivot_longer(cols = c(Archaea, Bacteria), names_to = "Domain", values_to = "Genus")
species_long <- species_df %>% pivot_longer(cols = c(Archaea, Bacteria), names_to = "Domain", values_to = "Species")

combined_df_c <- inner_join(genus_long, species_long, by = c("Sample", "Domain"))
combined_df_c$Domain <- factor(combined_df_c$Domain, levels = c("Archaea", "Bacteria"))

p_scatter <- ggplot(data = combined_df_c, aes(x = Species, y = Genus, fill = Domain)) +
  geom_point(shape = 21, size = 5, stroke = 1) +
  scale_fill_manual(name = "Domain", values = c("Archaea" = "#F37171", "Bacteria" = "#8CBAE0")) +
  guides(fill = "none") +
  theme_test()

p_ydensity <- ggplot(combined_df_c, aes(x = Genus, fill = Domain)) +
  geom_density(alpha = 0.6) +
  scale_fill_manual(values = c(Archaea = "#F37171", Bacteria = "#8CBAE0")) +
  coord_flip() +
  theme_void() +
  theme(legend.position = "none", axis.title = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())

p_xdensity <- ggplot(combined_df_c, aes(x = Species, fill = Domain)) +
  geom_density(alpha = 0.6) +
  scale_fill_manual(values = c(Archaea = "#F37171", Bacteria = "#8CBAE0")) +
  theme_void() +
  theme(legend.position = "none", axis.title = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank())

blank <- ggplot() + theme_void()

layout_matrix <- "
AB
CD
"

combined_plot_c <- wrap_plots(
  list(p_xdensity, blank, p_scatter, p_ydensity),
  design = layout_matrix
) + plot_layout(widths = c(10, 1), heights = c(1, 10))

view_plot_c <- combined_plot_c + canvas(width = 7, height = 7)
print(view_plot_c)

ggsave("Fig1c_singlem.pdf", plot = combined_plot_c, width = 7, height = 7)

data_d <- read.xlsx("bins_distribution.xlsx", sheet = "Tech_Groups_Detail")
data_d$delta_count <- pmax(data_d$metaG_count - data_d$metaT_count, 0)

data_long_d <- pivot_longer(data_d, cols = c("delta_count", "metaT_count"), names_to = "Category", values_to = "Count")
data_long_d$Category <- factor(data_long_d$Category, levels = c("delta_count", "metaT_count"), labels = c("Winner", "Loser"))
data_long_d$Tech_group <- factor(data_long_d$Tech_group, levels = unique(data_d[order(-data_d$metaG_count), "Tech_group"]))

p_d <- ggplot(data_long_d, aes(x = Tech_group, y = Count, fill = Category)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE), width = 0.6, color = "black", size = 0.2) +
  scale_fill_manual(values = c("Winner" = "#DCDCDC", "Loser" = "#969696")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, ceiling(max(data_long_d$Count) / 500) * 500), breaks = seq(0, ceiling(max(data_long_d$Count) / 500) * 500, by = 500), name = "Number of Bins") +
  labs(x = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(color = "black", linewidth = 0.2), axis.ticks = element_line(color = "black", linewidth = 0.2), plot.title = element_text(hjust = 0.5))

view_plot_d <- p_d + canvas(width = 7.5, height = 5)
print(view_plot_d)
ggsave("Fig1d_species_distribution_updated.pdf", plot = p_d, width = 7.5, height = 5)

data_left <- read.table(text = "
Groups	tech_count	dormant_count	active_count
exclusive	267	266	1
all	2788	0	2788
", header = TRUE, stringsAsFactors = FALSE)

data_long_left <- pivot_longer(data_left, cols = c("dormant_count", "active_count"), names_to = "Category", values_to = "Count")
data_long_left$Category <- factor(data_long_left$Category, levels = c("dormant_count", "active_count"), labels = c("Winner", "Loser"))
winner_color <- "#DCDCDC"
loser_color <- "#BDBDBD"
data_long_left$Groups <- factor(data_long_left$Groups, levels = unique(data_left[order(-data_left$tech_count), "Groups"]))

p_left <- ggplot(data_long_left, aes(x = Groups, y = Count, fill = Category)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE), width = 0.5, color = "black", size = 0.2) +
  scale_fill_manual(values = c("Winner" = winner_color, "Loser" = loser_color)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA), name = "Number of Bins", breaks = seq(0, max(data_long_left$Count), by = 500)) +
  labs(x = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(color = "black", linewidth = 0.2), axis.ticks = element_line(color = "black", linewidth = 0.2), plot.title = element_text(hjust = 0.5))

view_plot_left <- p_left + canvas(width = 7, height = 7)
print(view_plot_left)
ggsave("Fig1d_species_distribution_left.pdf", plot = p_left, width = 7, height = 7)

data_stack <- read.table(text = "
Tech_Group	metaG_count	metaT_count
AAO	4575	3630
AO	3765	3387
OD	3809	3520
SBR	4351	3278
MBR	4095	3589
", header = TRUE, stringsAsFactors = FALSE)

data_stack$delta_count <- ifelse(data_stack$metaT_count > data_stack$metaG_count, 0, data_stack$metaG_count - data_stack$metaT_count)

data_long_stack <- pivot_longer(data_stack, cols = c("delta_count", "metaT_count"), names_to = "Category", values_to = "Count")
data_long_stack$Category <- factor(data_long_stack$Category, levels = c("delta_count", "metaT_count"), labels = c("Winner", "Loser"))
winner_color2 <- "#DCDCDC"
loser_color2 <- "#969696"
data_long_stack$Tech_Group <- factor(data_long_stack$Tech_Group, levels = unique(data_stack[order(-data_stack$metaG_count), "Tech_Group"]))

p_stack <- ggplot(data_long_stack, aes(x = Tech_Group, y = Count, fill = Category)) +
  geom_bar(stat = "identity", position = position_stack(reverse = TRUE), width = 0.5, color = "black", size = 0.2) +
  scale_fill_manual(values = c("Winner" = winner_color2, "Loser" = loser_color2)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05)), limits = c(0, NA), name = "Number of Bins") +
  labs(x = "") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(color = "black", linewidth = 0.2), axis.ticks = element_line(color = "black", linewidth = 0.2), plot.title = element_text(hjust = 0.5))

print(p_stack)
ggsave("Fig1d_species_distribution_sup.pdf", plot = p_stack, width = 7, height = 7)

data_tax <- readxl::read_excel("phylum_composition_by_group.xlsx", sheet = "Stats_proportion")

data_long_tax <- data_tax %>%
  select(-RANK) %>%
  pivot_longer(cols = -phylum, names_to = "Group", values_to = "Count")

data_long_tax <- data_long_tax %>%
  mutate(Group = factor(Group, levels = c("AAO_AO_MBR_OD_SBR", "AAO", "SBR", "OD", "MBR", "AO"))) %>%
  mutate(phylum = factor(phylum, levels = c("Pseudomonadota","Patescibacteria","Chloroflexota","Bacteroidota","Actinomycetota","Acidobacteriota","Planctomycetota","Bdellovibrionota","Armatimonadota","Myxococcota","Gemmatimonadota","Others")))

colors_tax <- c(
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

p_tax <- ggplot(data_long_tax, aes(x = Group, y = Count, fill = phylum)) +
  geom_bar(stat = "identity", position = "stack", color = "black", width = 0.5, size = 0.2) +
  scale_fill_manual(values = colors_tax) +
  labs(x = "", y = "Relative contribution (%)", fill = "Phylum") +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right", panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.line = element_line(color = "black"), axis.ticks = element_line(color = "black"))

view_plot_tax <- p_tax + canvas(width = 7, height = 7)
print(view_plot_tax)
ggsave("Fig1d_taxonomy.pdf", plot = p_tax, width = 7, height = 7)