library(tidyverse)
library(readxl)
library(ggalluvial)
library(ggrepel) 
library(ggnewscale)
library(patchwork)

file_path <- "core_pathways.xlsx"
sheets <- c("80_1e5_core", "80_1e5_moderate_core", "80_1e5_loose_core", "80_1e5_less_core")

data_list <- lapply(sheets, function(s) {
  df <- read_excel(file_path, sheet = s)
  level <- gsub("80_1e5_|_core", "", s) 
  dna_df <- df %>% filter(!is.na(DNA)) %>% select(name, class, DNA) %>%
    mutate(Meta = "metaG", Level = level, Module = DNA) %>% select(name, class, Module, Meta, Level)
  rna_df <- df %>% filter(!is.na(RNA)) %>% select(name, class, RNA) %>%
    mutate(Meta = "metaT", Level = level, Module = RNA) %>% select(name, class, Module, Meta, Level)
  bind_rows(dna_df, rna_df)
})

level_order <- c("core", "moderate", "loose", "less")
level_colors <- c("core" = "#2764A7", "moderate" = "#F7A953", "loose" = "#168462", "less" = "#DC4636")

df_clean <- bind_rows(data_list) %>% 
  mutate(Level = factor(Level, levels = level_order),
         Category = str_trim(sapply(str_split(class, ";"), tail, 1)))

counts <- df_clean %>% group_by(Meta, Level) %>% summarise(n = n(), .groups = "drop")
max_counts <- counts %>% group_by(Level) %>% summarise(target_n = max(n), .groups = "drop")
fill_info <- counts %>% left_join(max_counts, by = "Level") %>% filter(n < target_n)

dummy_list <- list()
for (i in 1:nrow(fill_info)) {
  gap <- fill_info$target_n[i] - fill_info$n[i]
  dummy_list[[i]] <- data.frame(
    Meta = fill_info$Meta[i], Level = factor(fill_info$Level[i], levels = level_order),
    Module = paste0("Dummy_", fill_info$Meta[i], "_", fill_info$Level[i], "_", 1:gap),
    Category = "Placeholder"
  )
}

df_plot <- bind_rows(df_clean %>% mutate(Category = as.character(Category)), bind_rows(dummy_list)) %>%
  mutate(Stratum = paste0(Category, "_", Level))

all_strata <- df_plot %>% arrange(Level, Category == "Placeholder", Category) %>% pull(Stratum) %>% unique()

df_plot <- df_plot %>%
  mutate(
    Stratum = factor(Stratum, levels = all_strata),
    x_pos = ifelse(Meta == "metaG", 1, 2),
    Fill_Level = factor(ifelse(Category == "Placeholder", "Placeholder", as.character(Level)), 
                        levels = c(level_order, "Placeholder"))
  )

dict_df <- read.csv("Core_Variable_Classification.csv")
df_plot <- df_plot %>%
  select(-any_of(c("Median_log2_RNA_DNA_Ratio", "DNA_Prevalence", "RNA_Prevalence"))) %>%
  left_join(dict_df %>% select(Module_ID, DNA_Prevalence, RNA_Prevalence, Median_log2_RNA_DNA_Ratio),
            by = c("Module" = "Module_ID"))

p_base <- ggplot(df_plot, aes(x = x_pos, stratum = Stratum, alluvium = Module)) + geom_stratum(width = 0.05)
stratum_coords <- ggplot_build(p_base)$data[[1]] %>%
  filter(!grepl("Placeholder", as.character(stratum))) %>%
  select(x, stratum, ymin, ymax) %>%
  distinct() %>% 
  mutate(Label_Name = gsub("_[^_]+$", "", as.character(stratum)))

global_ymin <- min(ggplot_build(p_base)$data[[1]]$ymin)
global_ymax <- max(ggplot_build(p_base)$data[[1]]$ymax)

heatmap_df <- df_plot %>%
  filter(!grepl("Placeholder", as.character(Stratum))) %>%
  left_join(stratum_coords, by = c("x_pos" = "x", "Stratum" = "stratum")) %>% 
  group_by(Meta, Stratum) %>%
  arrange(Module) %>% 
  mutate(
    n = n(),
    y_min_tile = ymin + (n - row_number()) * (ymax - ymin) / n,
    y_max_tile = ymin + (n - row_number() + 1) * (ymax - ymin) / n,
    y_center = (y_min_tile + y_max_tile) / 2
  ) %>% ungroup()

prev_colors <- c("#F0F0F0", "#D9D9D9", "#BDBDBD", "#969696", 
                 "#737373", "#626262", "#525252", "#080D12")
log2_colors_corrplot <- c("#67001F", "#AB1729", "#D7614F", "#F2A381", "#FEDBCA", 
                          "#FFFFFF", 
                          "#D1E4F0", "#90C3DC", "#4393C2", "#1A5EA0", "#073264")

p_main <- ggplot(df_plot, aes(x = x_pos, stratum = Stratum, alluvium = Module, fill = Fill_Level)) +
  geom_flow(alpha = 0.4, color = "white", size = 0.2, width = 0.05) +
  geom_stratum(width = 0.05, color = "white", size = 0.5) +
  scale_fill_manual(values = c(level_colors, "Placeholder" = "transparent"), name = "Level") +
  scale_x_continuous(limits = c(0.8, 2.2), breaks = c(1, 2), labels = c("metaG", "metaT")) +
  coord_cartesian(ylim = c(global_ymin, global_ymax)) +
  theme_void() +
  theme(legend.position = "bottom", 
        plot.margin = margin(0,0,0,0),
        axis.text.x = element_text(size = 12, margin = margin(t = 5)))

p_left <- ggplot() +
  geom_tile(data = filter(heatmap_df, Meta == "metaG"), 
            aes(x = 0.9, y = y_center, height = y_max_tile - y_min_tile, fill = DNA_Prevalence), width = 0.08) +
  scale_fill_gradientn(colors = prev_colors, 
                       breaks = seq(0, 1, by = 0.2),
                       limits = c(0, 1),
                       name = "DNA\nPrevalence") +
  new_scale_fill() +
  geom_tile(data = filter(heatmap_df, Meta == "metaG"), 
            aes(x = 0.8, y = y_center, height = y_max_tile - y_min_tile, fill = Median_log2_RNA_DNA_Ratio), width = 0.08) +
  scale_fill_gradientn(colors = log2_colors_corrplot, limits = c(-5, 5), name = "Log2\n(RNA/DNA)") +
  geom_text_repel(
    data = filter(stratum_coords, x == 1),
    aes(x = 0.75, y = ymin + (ymax - ymin)/2, label = Label_Name),
    inherit.aes = FALSE, size = 3.5, color = "black",
    nudge_x = -0.1, direction = "y", hjust = 1, 
    segment.color = "grey60", segment.size = 0.3, max.overlaps = 100, min.segment.length = 0
  ) +
  scale_x_continuous(limits = c(-0.8, 1)) +
  coord_cartesian(ylim = c(global_ymin, global_ymax)) +
  theme_void() +
  theme(legend.position = "bottom",
        plot.margin = margin(0,0,0,0))

p_right <- ggplot() +
  geom_tile(data = filter(heatmap_df, Meta == "metaT"), 
            aes(x = 1.1, y = y_center, height = y_max_tile - y_min_tile, fill = RNA_Prevalence), width = 0.08) +
  scale_fill_gradientn(colors = prev_colors,
                       breaks = seq(0, 1, by = 0.2),
                       limits = c(0, 1),
                       name = "RNA\nPrevalence") +
  new_scale_fill() +
  geom_tile(data = filter(heatmap_df, Meta == "metaT"), 
            aes(x = 1.2, y = y_center, height = y_max_tile - y_min_tile, fill = Median_log2_RNA_DNA_Ratio), width = 0.08) +
  scale_fill_gradientn(colors = log2_colors_corrplot, limits = c(-5, 5), name = "Log2\n(RNA/DNA)") +
  geom_text_repel(
    data = filter(stratum_coords, x == 2),
    aes(x = 1.25, y = ymin + (ymax - ymin)/2, label = Label_Name),
    inherit.aes = FALSE, size = 3.5, color = "black",
    nudge_x = 0.15, direction = "y", hjust = 0, 
    segment.color = "grey60", segment.size = 0.3, max.overlaps = 100, min.segment.length = 0
  ) +

  scale_x_continuous(limits = c(0, 2.5)) +
  coord_cartesian(ylim = c(global_ymin, global_ymax)) +
  theme_void() +
  theme(legend.position = "bottom",
        plot.margin = margin(0,0,0,0))

final_plot <- p_left + p_main + p_right + 
  plot_layout(widths = c(3.0, 5.0, 4.5)) & 
  theme(plot.margin = margin(10, 10, 10, 10)) 

print(final_plot)

ggsave("Fig4d_sankey_heatmap.pdf", final_plot, width = 18, height = 14)