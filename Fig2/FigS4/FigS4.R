library(tidyverse)
library(ggrepel)
library(stringr)
library(ggview)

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

# replace GAOs with other three input files for PAOs, F-SOHDs, and HN-AD 
expr_df <- read.delim("GAOs.expression_ratio.top50.tsv", stringsAsFactors = FALSE, check.names = FALSE)
tax_df <- read.delim("TGRAS_taxonomy.txt", stringsAsFactors = FALSE, check.names = FALSE)

get_deepest_label <- function(genus, family, order, class, phylum, domain) {
  clean_val <- function(x) {
    if (is.na(x) || x == "" || tolower(x) == "unclassified") return("unclassified")
    return(x)
  }
  
  genus <- clean_val(genus)
  family <- clean_val(family)
  order <- clean_val(order)
  class <- clean_val(class)
  phylum <- clean_val(phylum)
  domain <- clean_val(domain)
  
  if (genus != "unclassified") return(genus)
  if (family != "unclassified") return(paste0("Unclassified_", family))
  if (order != "unclassified") return(paste0("Unclassified_", order))
  if (class != "unclassified") return(paste0("Unclassified_", class))
  if (phylum != "unclassified") return(paste0("Unclassified_", phylum))
  if (domain != "unclassified") return(paste0("Unclassified_", domain))
  return("Unclassified")
}

tax_processed <- tax_df %>%
  rowwise() %>%
  mutate(Label = get_deepest_label(Genus, Family, Order, Class, Phylum, Domain)) %>%
  ungroup()

mag_counts <- tax_processed %>%
  group_by(Label) %>%
  summarise(MAG_count = n(), .groups = "drop")

genus_phylum_map <- tax_processed %>%
  filter(!is.na(Genus) & Genus != "unclassified" & Genus != "") %>%
  select(Genus, Phylum) %>%
  distinct() %>%
  deframe()

expr_processed <- expr_df %>%
  rowwise() %>%
  mutate(
    Label = {
      if (!grepl(";", genus)) {
        genus
      } else {
        parts <- strsplit(genus, ";")[[1]]
        extract_part <- function(prefix) {
          val <- parts[grepl(prefix, parts)]
          if (length(val) == 0) return("unclassified")
          val <- sub(prefix, "", val)
          if (val == "" || is.na(val)) return("unclassified")
          return(val)
        }
        get_deepest_label(
          genus = extract_part("g__"),
          family = extract_part("f__"),
          order = extract_part("o__"),
          class = extract_part("c__"),
          phylum = extract_part("p__"),
          domain = extract_part("d__")
        )
      }
    },
    
    log_expression = log10(median_expression_ratio),
    
    Raw_Phylum = ifelse(grepl(";", genus), 
                        str_extract(genus, "(?<=p__)[^;]+"), 
                        genus_phylum_map[genus]),
    Phylum = ifelse(is.na(Raw_Phylum) | !(Raw_Phylum %in% names(colors)), "Others", Raw_Phylum)
  ) %>%
  ungroup()

plot_data <- expr_processed %>%
  left_join(mag_counts, by = "Label") %>%
  mutate(MAG_count = replace_na(MAG_count, 0))


p <- ggplot(plot_data, aes(x = log_expression, y = n_samples_present_in_metaT)) +
  geom_point(aes(size = MAG_count, color = Phylum), 
             alpha = 0.8) +

  geom_text_repel(
    aes(label = Label, 
        point.size = MAG_count),
    size = 4,                 
    box.padding = 0.6,          
    point.padding = 0.25,       
    max.overlaps = Inf,         
    force = 2,                  
    force_pull = 0.5,           
    segment.color = alpha("grey50", 0.6), 
    segment.size = 0.4,                   
    segment.curvature = 0,             
    segment.ncp = 3,                      
    min.segment.length = 0.5,             
    color = "black"
  ) +

  scale_color_manual(values = colors) +

  scale_size_continuous(range = c(3, 12), breaks = c(5, 10, 20, 50)) +

  scale_x_continuous(
    limits = c(-1, NA), 
    breaks = seq(-1, 4, 1)
  ) +
  
  scale_y_continuous(
    limits = c(0, 200),  
    breaks = seq(0, 100, 20),
    expand = c(0, 0) 
  ) +

  labs(x = NULL, y = NULL, size = NULL, color = NULL) +

  theme_test() +
  theme(
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(), 
    legend.position = "none",
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10, color = "black"),
    panel.border = element_rect(color = "gray80", fill = NA, size = 1)
  )

view_plot <- p + canvas(width = 12, height = 6)
print(view_plot)

ggsave("GAOs.pdf", p, width = 12, height = 6)
