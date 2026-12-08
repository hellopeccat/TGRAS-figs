library(dplyr)
library(ggplot2)
library(ggalt)
library(ggrepel)
library(readr)
library(purrr)
library(ggview)

avg_final      <- read_tsv("avg_final.tsv")
module_list    <- read_tsv("module_list.tsv")
module_summary <- read_csv("module_summary.csv")

# replace ETC with other modules in Fig. 4a
target_group <- "ETC"

modules_in_group <- module_list %>%
  filter(group_name == target_group) %>%
  select(module, subgroup_name)

subgroup_genes <- modules_in_group %>%
  split(.$subgroup_name) %>%
  map(~ {
    m_list <- .x$module
    module_summary %>%
      filter(module %in% m_list, found_in_data == TRUE) %>%
      pull(gene_id)
  })

hull_data <- map_df(subgroup_genes, ~ {
  avg_final %>%
    mutate(ko_id = gsub("^kegg:", "", Geneid)) %>%
    filter(ko_id %in% .x) %>%
    mutate(
      DNA = avg_rel_abund_DNA,
      RNA = avg_rel_abund_RNA
    ) %>%
    select(DNA, RNA) %>%
    mutate(subgroup_name = cur_group_id(), .before = 1)
}, .id = "subgroup_name")

hull_data <- hull_data %>%
  group_by(subgroup_name) %>%
  filter(n() >= 2)

group_data <- module_summary %>%
  filter(module %in% modules_in_group$module, found_in_data == TRUE) %>%
  select(gene_id, avg_rel_abund_DNA, avg_rel_abund_RNA, significant, fold_change) %>%
  rename(DNA = avg_rel_abund_DNA, RNA = avg_rel_abund_RNA) %>%
  mutate(
    color_group = case_when(
      is.na(significant) ~ "Not Significant",
      significant == FALSE ~ "Not Significant",
      significant == TRUE & fold_change > 2 ~ "Up (Strong)",
      significant == TRUE & fold_change >= 1 & fold_change <= 2 ~ "Up (Weak)",
      significant == TRUE & fold_change < 0.5 ~ "Down (Strong)",
      significant == TRUE & fold_change >= 0.5 & fold_change < 1 ~ "Down (Weak)",
      TRUE ~ "Not Significant"
    )
  )

color_palette <- c(
  "Not Significant" = "#7D7D7D",
  "Up (Strong)"     = "#0066C0",
  "Up (Weak)"       = "#9BC4E5",
  "Down (Strong)"   = "#CF4D42",
  "Down (Weak)"     = "#E39791"
)

group_data <- group_data %>%
  mutate(
    regulation = case_when(
      color_group %in% c("Up (Strong)", "Up (Weak)") ~ "Up",
      color_group %in% c("Down (Strong)", "Down (Weak)") ~ "Down",
      TRUE ~ "Not Significant"
    )
  )

gene_to_subgroup <- module_summary %>%
  filter(module %in% modules_in_group$module, found_in_data == TRUE) %>%
  inner_join(modules_in_group %>% select(module, subgroup_name), by = "module")

regulation_by_subgroup <- group_data %>%
  select(gene_id, regulation) %>%
  inner_join(gene_to_subgroup, by = "gene_id") %>%
  distinct(gene_id, subgroup_name, .keep_all = TRUE)

determine_color <- function(regulations) {
  significant_only <- regulations[regulations != "Not Significant"]
  if (length(significant_only) == 0) {
    return("#F6B900")
  }
  n_up <- sum(significant_only == "Up")
  n_down <- sum(significant_only == "Down")
  total_sig <- length(significant_only)
  prop_up <- n_up / total_sig
  prop_down <- n_down / total_sig
  if (prop_up >= 0.6) {
    return("#008FD5")
  } else if (prop_down >= 0.6) {
    return("#FF2600")
  } else {
    return("#F6B900")
  }
}

color_by_subgroup <- regulation_by_subgroup %>%
  group_by(subgroup_name) %>%
  summarise(color = determine_color(regulation), .groups = 'drop')

hull_data <- merge(hull_data, color_by_subgroup, by = "subgroup_name")

hull_label_data <- hull_data %>%
  group_by(subgroup_name) %>%
  summarise(
    DNA = mean(DNA, na.rm = TRUE),
    RNA = mean(RNA, na.rm = TRUE),
    .groups = 'drop'
  )

avg_final <- avg_final %>%
  rename(DNA = avg_rel_abund_DNA, RNA = avg_rel_abund_RNA)

label_data <- group_data %>%
  filter(color_group == "Up (Strong)") %>%
  select(DNA, RNA, gene_id)

p <- ggplot(avg_final, aes(x = DNA, y = RNA)) +
  labs(x = "", y = "") +
  coord_fixed(ratio = 1, clip = "off") +
  theme_test() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_blank(),
    legend.position = "none",
    panel.grid.major = element_line(color = "gray95", size = 0.3),
    plot.title = element_text(size = 14, face = "bold")
  ) +
  geom_bin2d(bins = 70) +
  scale_fill_gradient(low = "gray90", high = "gray45", guide = "none") +
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed", size = 0.8) +
  geom_point(
    data = group_data,
    aes(x = DNA, y = RNA),
    shape = 21,
    size = 7.5,
    alpha = 1,
    fill = color_palette[group_data$color_group],
    color = "black",
    show.legend = FALSE
  ) +
  geom_text_repel(
    data = label_data,
    aes(x = DNA, y = RNA, label = gene_id),
    size = 3.5,
    color = "black",
    box.padding = 0.5,
    point.padding = 0.5,
    segment.color = "grey50",
    segment.size = 0.5,
    max.overlaps = 20,
    force = 1,
    direction = "both",
    min.segment.length = 0
  ) +
  scale_x_log10(
    breaks = 10^(-11:-1),
    labels = parse(text = paste0("10^", -11:-1)),
    limits = c(1e-11, 1e-1),
    expand = expansion(mult = 0)
  ) +
  scale_y_log10(
    breaks = 10^(-11:-1),
    labels = parse(text = paste0("10^", -11:-1)),
    limits = c(1e-11, 1e-1),
    expand = expansion(mult = 0)
  )

ggsave("Fig4a_updated.pdf", plot = p, width = 7, height = 7)
