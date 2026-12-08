library(tidyverse)
library(ggsankey)
library(ggview)

data_taxa <- read_tsv("wanted_list.tsv") %>%
  select(domain, phylum, class, order, family) %>%
  mutate(across(everything(), ~ replace_na(as.character(.), "unclassified"))) %>%
  mutate(across(everything(), ~ str_squish(.))) %>%
  mutate(full_path = paste(domain, phylum, class, order, family, sep = ";"),
         .before = 1) %>%
  add_count(domain, phylum, class, order, family, name = "count") %>%
  distinct()

level_names <- c("Domain", "Phylum", "Class", "Order", "Family")
level_cols  <- c("domain", "phylum", "class", "order", "family")

phylum_palette <- c(
  "Patescibacteria"  = "#944D55",
  "Planctomycetota"  = "#D05C5F",
  "Bdellovibrionota" = "#FDC5B2"
)


nodes <- data_taxa %>%
  mutate(original_phylum = phylum) %>%
  pivot_longer(
    cols = all_of(level_cols),
    names_to = "level_col",
    values_to = "name"
  ) %>%
  mutate(
    level_str = str_to_title(level_col),
    node = if_else(
      name == "unclassified",
      paste(level_str, name, full_path, sep = "||"),
      paste(level_str, name, sep = ":")
    )
  ) %>%
  select(node, level_str, name, phylum = original_phylum, full_path) %>%
  distinct(node, .keep_all = TRUE) %>%
  arrange(match(level_str, level_names))

nodes <- nodes %>%
  mutate(
    fill_color = case_when(
      name == "unclassified" ~ "grey70",
      level_str == "Phylum" & name %in% names(phylum_palette) ~ phylum_palette[name],     
      level_str == "Phylum" ~ "grey70",
      !is.na(phylum) & phylum %in% names(phylum_palette) ~ phylum_palette[phylum],
      TRUE ~ "grey70"
    )
  )

edges_temp <- data_taxa %>%
  mutate(row_id = row_number(), original_phylum = phylum) %>%
  pivot_longer(cols = all_of(level_cols), names_to = "level_col", values_to = "name") %>%
  mutate(
    level_str = str_to_title(level_col),
    node = if_else(
      name == "unclassified",
      paste(level_str, name, full_path, sep = "||"),
      paste(level_str, name, sep = ":")
    )
  ) %>%
  group_by(row_id) %>%
  arrange(match(level_str, level_names)) %>%
  mutate(
    next_node = lead(node),
    x = level_str,
    next_x = lead(level_str)
  ) %>%
  ungroup() %>%
  select(node, next_node, x, next_x, phylum = original_phylum, weight = count, row_id)

edges_main <- edges_temp %>% filter(!is.na(next_node))
nodes_terminal <- edges_temp %>%
  filter(is.na(next_node)) %>%
  select(node, x, phylum) %>%
  mutate(next_node = NA, next_x = NA, weight = 0)

edges_aggregated <- edges_main %>%
  group_by(node, next_node, x, next_x, phylum) %>%
  summarise(weight = sum(weight), .groups = "drop")

edges_combined <- bind_rows(
  edges_aggregated,
  nodes_terminal
)

node_importance <- edges_combined %>%
  select(node, next_node, weight) %>%
  pivot_longer(c(node, next_node), values_to = "node") %>%
  group_by(node) %>%
  summarise(total_weight = sum(weight), .groups = "drop") %>%
  arrange(desc(total_weight))

node_levels <- nodes %>%
  select(node, level_str) %>%
  distinct()

retained_nodes <- character()
current_candidates <- unique(edges_combined$node[edges_combined$x == "Domain"])

for (level in level_names) {
  level_candidates <- node_importance %>%
    inner_join(node_levels, by = "node") %>%
    filter(level_str == level, node %in% current_candidates)
  
  top_n <- level_candidates %>%
    slice_max(order_by = total_weight, n = 10, with_ties = FALSE) %>%
    pull(node)
  
  retained_nodes <- c(retained_nodes, top_n)
  
  if (level != "Family") {  
    current_candidates <- edges_combined %>%
      filter(node %in% top_n) %>%
      pull(next_node) %>%
      na.omit()
  }
}

retained_nodes <- unique(retained_nodes)

edges_filtered <- edges_combined %>%
  filter(
    node %in% retained_nodes &
      (is.na(next_node) | next_node %in% retained_nodes)
  )

all_nodes_in_plot <- edges_filtered %>%
  select(node, next_node) %>%
  pivot_longer(everything(), values_to = "node") %>%
  pull(node) %>%
  na.omit() %>%
  unique()

nodes_plot <- nodes %>%
  filter(node %in% all_nodes_in_plot)

phylum_order_map <- tibble(
  phylum = c("Patescibacteria", "Planctomycetota", "Bdellovibrionota"),
  phylum_base = c(1000, 2000, 3000)
)

node_hierarchy <- nodes_plot %>%
  separate(full_path, into = c("domain", "phylum", "class", "order", "family"), 
           sep = ";", fill = "right", remove = FALSE) %>%
  replace_na(list(class = "unclassified", order = "unclassified", family = "unclassified"))

y_order_data <- node_hierarchy %>%
  left_join(phylum_order_map, by = "phylum") %>%
  replace_na(list(phylum_base = 999)) %>%
  group_by(phylum) %>%
  mutate(
    class_rank = match(class, sort(unique(class)))
  ) %>%
  ungroup() %>%
  group_by(class) %>%
  mutate(
    order_rank = match(order, sort(unique(order)))
  ) %>%
  ungroup() %>%
  group_by(order) %>%
  mutate(
    family_rank = match(family, sort(unique(family)))
  ) %>%
  ungroup() %>%
  mutate(
    y_order = phylum_base + 
      class_rank * 1 + 
      order_rank * 0.01 + 
      family_rank * 0.0001
  ) %>%
  arrange(level_str, y_order)

nodes_final <- y_order_data %>%
  select(node, level_str, fill_color, y_order) %>%
  arrange(level_str, y_order) %>%
  mutate(node = factor(node, levels = unique(node)))

ordered_node_levels <- levels(nodes_final$node)

sankey_data_taxo <- edges_filtered %>%
  left_join(nodes_final %>% select(node, fill_color), by = "node") %>%
  mutate(
    node = factor(node, levels = ordered_node_levels),
    next_node = factor(next_node, levels = ordered_node_levels),
    x = factor(x, levels = level_names, ordered = TRUE),
    next_x = factor(next_x, levels = c(level_names, NA), ordered = TRUE)
  )

sankey_data_taxo <- sankey_data_taxo %>%
  arrange(node) %>%
  mutate(
    name_label = case_when(
      str_detect(node, "\\|\\|") ~ "unclassified",
      TRUE ~ str_extract(node, "(?<=:).*$")
    )
  )

p <- ggplot(
  sankey_data_taxo,
  aes(
    x = x,
    next_x = next_x,
    node = node,
    next_node = next_node,
    fill = fill_color,
    value = weight,
    label = name_label
  )
) +
  geom_sankey(flow.alpha = 0.6, node.color = "black") +
  
  geom_sankey_text(width = 0.2, 
                   size = 3, 
                   color = "black",
                   hjust = -0.3
                   ) +
  scale_fill_identity() +
  theme_sankey(base_size = 14) +
  labs(x = "Taxonomic Rank", title = "Microbial Taxonomy Sankey Diagram")

ggsave("FigS3_sankey.pdf", plot = p, width = 12, height = 8)