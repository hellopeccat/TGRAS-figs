library(ggplot2)
library(dplyr)
library(ggview)
library(openxlsx)
library(sf)
library(ggnewscale)

data_acc <- read.delim("input.tsv", header = FALSE, sep = "\t")
data_acc <- data_acc[-1, -1]
data_acc <- type.convert(data_acc, as.is = TRUE)

group_acc <- read.delim("group.tsv", header = TRUE, check.names = FALSE, sep = "\t")

cls_geo <- as.character(group_acc[2, -1])
cls_tech <- as.character(group_acc[1, -1])

sample_info_geo <- data.frame(
  col_index = 1:ncol(data_acc),
  group = cls_geo,
  total_MAGs = colSums(data_acc)
)

sample_info_sorted_geo <- sample_info_geo %>%
  group_by(group) %>%
  arrange(desc(total_MAGs), .by_group = TRUE) %>%
  ungroup()

data_sorted_geo <- data_acc[, sample_info_sorted_geo$col_index, drop = FALSE]
cls_geo_sorted <- sample_info_sorted_geo$group

column_totals_geo <- colSums(data_sorted_geo)
cumulative_sum_geo <- cumsum(column_totals_geo)

df_geo <- data.frame(
  Sample = 1:length(cumulative_sum_geo),
  CumulativeSum = cumulative_sum_geo,
  Group = cls_geo_sorted
)

sample_info_tech <- data.frame(
  col_index = 1:ncol(data_acc),
  group = cls_tech,
  total_MAGs = colSums(data_acc)
)

sample_info_sorted_tech <- sample_info_tech %>%
  group_by(group) %>%
  arrange(desc(total_MAGs), .by_group = TRUE) %>%
  ungroup()

data_sorted_tech <- data_acc[, sample_info_sorted_tech$col_index, drop = FALSE]
cls_tech_sorted <- sample_info_sorted_tech$group

column_totals_tech <- colSums(data_sorted_tech)
cumulative_sum_tech <- cumsum(column_totals_tech)

df_tech <- data.frame(
  Sample = 1:length(cumulative_sum_tech),
  CumulativeSum = cumulative_sum_tech,
  Group = cls_tech_sorted
)

accumOrder_geo <- c("Dongguan", "Foshan", "Guangzhou", "Shenzhen", "Zhanjiang", "Zhongshan", "Zhuhai")
colors_geo <- c("#B9539F", "#66C7C2", "#DB7092", "#ACA935", "#7F1417", "#1A6532", "#F68C20")
names(colors_geo) <- accumOrder_geo

accumOrder_tech <- c("AAO", "AO", "MBR", "OD", "SBR")
colors_tech <- c("#807FAB", "#7FB3DF", "#CCE9EB", "#F0DDC4", "#FB827F")
names(colors_tech) <- accumOrder_tech

p_geo <- ggplot(df_geo, aes(x = Sample, y = CumulativeSum, fill = Group)) +
  geom_point(shape = 21, color = "black", size = 5, stroke = 1) +
  scale_fill_manual(values = colors_geo) +
  labs(x = "Samples", y = "Number of MAGs") +
  theme_classic()

view_plot <- p_geo + canvas(width = 7, height = 7)
print(view_plot)
ggsave("FigS1_geo_collector.pdf", plot = p_geo, width = 7, height = 7)

p_tech <- ggplot(df_tech, aes(x = Sample, y = CumulativeSum, fill = Group)) +
  geom_point(shape = 21, color = "black", size = 5, stroke = 1) +
  scale_fill_manual(values = colors_tech) +
  labs(x = "Samples", y = "Number of MAGs") +
  theme_classic()

view_plot <- p_tech + canvas(width = 7, height = 7)
print(view_plot)
ggsave("FigS1_tech_collector.pdf", plot = p_tech, width = 7, height = 7)

guangdong_map <- read.xlsx("guangdong_bound.xlsx")

data_loc <- read.xlsx("DWQ_locations.xlsx")
str(data_loc)
data_loc$long <- as.numeric(as.character(data_loc$long))
data_loc$lat <- as.numeric(as.character(data_loc$lat))

colors_loc <- data.frame(
  region = c("Dongguan", "Foshan", "Guangzhou", "Shenzhen", "Zhanjiang", "Zhongshan", "Zhuhai"),
  bound_color = c("#B9539F", "#66C7C2", "#DB7092", "#ACA935", "#7F1417", "#1A6532", "#F68C20"),
  stringsAsFactors = FALSE
)

region_data <- guangdong_map %>%
  filter(region %in% colors_loc$region) %>%
  left_join(colors_loc, by = "region")

g <- ggplot()

g <- g + geom_polygon(
  data = guangdong_map,
  aes(x = long, y = lat, group = group),
  fill = "white"
)

g <- g + geom_path(
  data = guangdong_map,
  aes(x = long, y = lat, group = group),
  color = "black", linewidth = 0.2
)

g <- g +
  geom_polygon(data = region_data, aes(x = long, y = lat, group = group, fill = "white", color = bound_color),
               alpha = 0.5, linewidth = 0.6, inherit.aes = FALSE) +
  scale_fill_identity() +
  scale_color_identity() +
  new_scale("fill")

g <- g + geom_jitter(
  data = data_loc,
  aes(x = long, y = lat, fill = tech_group),
  alpha = 0.5,
  shape = 21,
  color = "#000000",
  stroke = 0.5,
  size = 1,
  width = 0.02,
  height = 0.02
)

g <- g + scale_fill_manual(
  values = c("#010058", "#0067C0", "#99D4D7", "#E1BB8A", "#F70600"),
  name = NULL,
  guide = "none"
) +
  theme(legend.position = "none")

g <- g + theme_test() + coord_map()
g <- g + theme_bw()
g <- g + scale_y_continuous(expand = expansion(mult = c(0, 0)))
g <- g + scale_x_continuous(expand = expansion(add = c(0, 0)))
g <- g + scale_size_area(max_size = 0.25)
g <- g + guides(fill = guide_legend(keywidth = 0.1, keyheight = 0.1, override.aes = list(size = 2)))

print(g)

view_plot <- g + canvas(width = 140/25.4, height = 120/25.4)
print(view_plot)

ggsave("FigS1_sampling_updated.pdf", plot = g, width = 140/25.4, height = 120/25.4)
