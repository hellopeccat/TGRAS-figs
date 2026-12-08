library(clusterProfiler)
library(ggplot2)
library(KEGGREST)
library(dplyr)
library(readxl)
library(ggview)
library(mgcv)

df <- read.csv("direction_consistent_genes_100cutoff.csv", stringsAsFactors = FALSE)
df$ko_id <- NA
df$ko_id <- gsub("^.*:?(K[0-9]{5})$", "\\1", df$Geneid)
df$ko_id[!grepl("^K[0-9]{5}$", df$ko_id)] <- 
  gsub("^.*(K[0-9]{5}).*$", "\\1", df$Geneid[!grepl("^K[0-9]{5}$", df$ko_id)])
ko_df <- df[grepl("^K[0-9]{5}$", df$ko_id), ]

up_ko <- ko_df[ko_df$direction == "up", "ko_id"]
down_ko <- ko_df[ko_df$direction == "down", "ko_id"]

kk_up <- NULL
kk_down <- NULL
up_result <- NULL
down_result <- NULL
up_result_with_hierarchy <- NULL
down_result_with_hierarchy <- NULL

if(length(up_ko) > 0) {
  kk_up <- enrichKEGG(
    gene = up_ko,
    organism = "ko",
    keyType = "kegg",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500
  )
  
  if(!is.null(kk_up) && nrow(kk_up) > 0) {
    up_result <- as.data.frame(kk_up)
    write.csv(up_result, "KO_up_genes_KEGG_enrichment.csv", row.names = FALSE)
    print(head(up_result[, c("ID", "Description", "pvalue", "GeneRatio", "Count")], 10))
  } else {
    up_result <- NULL
  }
} else {
  up_result <- NULL
}

if(length(down_ko) > 0) {
  kk_down <- enrichKEGG(
    gene = down_ko,
    organism = "ko",
    keyType = "kegg",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500
  )
  
  if(!is.null(kk_down) && nrow(kk_down) > 0) {
    down_result <- as.data.frame(kk_down)
    write.csv(down_result, "KO_down_genes_KEGG_enrichment.csv", row.names = FALSE)
    print(head(down_result[, c("ID", "Description", "pvalue", "GeneRatio", "Count")], 10))
  } else {
    down_result <- NULL
  }
} else {
  down_result <- NULL
}

if(length(up_ko) > 0) {
  mk_up <- enrichMKEGG(
    gene = up_ko,
    organism = "ko",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2
  )
  
  if(!is.null(mk_up) && nrow(mk_up) > 0) {
    mk_up_result <- as.data.frame(mk_up)
    write.csv(mk_up_result, "KO_up_genes_modules.csv", row.names = FALSE)
  }
}

if(length(down_ko) > 0) {
  mk_down <- enrichMKEGG(
    gene = down_ko,
    organism = "ko",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2
  )
  
  if(!is.null(mk_down) && nrow(mk_down) > 0) {
    mk_down_result <- as.data.frame(mk_down)
    write.csv(mk_down_result, "KO_down_genes_modules.csv", row.names = FALSE)
  }
}

get_ko_pathway_info <- function(pathway_id) {
  tryCatch({
    pid <- gsub("^ko", "map", pathway_id)
    info <- keggGet(pid)
    if(length(info) > 0 && !is.null(info[[1]]$CLASS)) {
      return(info[[1]]$CLASS)
    } else {
      return(NA)
    }
  }, error = function(e) {
    return(NA)
  })
}

add_pathway_hierarchy <- function(result_df) {
  if(is.null(result_df) || nrow(result_df) == 0) return(NULL)
  
  result_df$Class <- sapply(result_df$ID, function(x) {
    get_ko_pathway_info(x)
  })
  
  result_df$Level1 <- sapply(result_df$Class, function(x) {
    if(!is.na(x)) strsplit(x, "; ")[[1]][1] else NA
  })
  
  result_df$Level2 <- sapply(result_df$Class, function(x) {
    if(!is.na(x) && length(strsplit(x, "; ")[[1]]) > 1) {
      strsplit(x, "; ")[[1]][2]
    } else NA
  })
  
  return(result_df)
}

if(!is.null(up_result)) {
  up_result_with_hierarchy <- add_pathway_hierarchy(up_result)
  write.csv(up_result_with_hierarchy, "KO_up_genes_with_hierarchy.csv", row.names = FALSE)
  print(head(up_result_with_hierarchy[, c("ID", "Description", "Level1", "Level2", "pvalue")]))
}

if(!is.null(down_result)) {
  down_result_with_hierarchy <- add_pathway_hierarchy(down_result)
  write.csv(down_result_with_hierarchy, "KO_down_genes_with_hierarchy.csv", row.names = FALSE)
  print(head(down_result_with_hierarchy[, c("ID", "Description", "Level1", "Level2", "pvalue")]))
}

custom_dotplot <- function(enrich_result, title = "", showCategory = 20,
                           sig_color = "#0066C0", low_color = "lightgray") {
  df <- as.data.frame(enrich_result)
  if (nrow(df) == 0) return(NULL)
  
  df <- df[order(df$pvalue), ]
  if (nrow(df) > showCategory) df <- df[1:showCategory, ]
  
  df$GeneRatio_numeric <- sapply(df$GeneRatio, function(x) {
    parts <- strsplit(x, "/")[[1]]
    as.numeric(parts[1]) / as.numeric(parts[2])
  })
  
  df$Description <- factor(df$Description, 
                           levels = rev(df$Description[order(df$GeneRatio_numeric)]))
  
  p <- ggplot(df, aes(x = Description, y = GeneRatio_numeric)) +
    geom_point(aes(size = Count, color = pvalue)) +
    scale_color_gradient(low = sig_color, high = low_color, name = "p-value") +
    scale_size_continuous(range = c(3, 8), name = "Gene Count") +
    labs(x = "Pathway", y = "Gene Ratio", title = title) +
    theme_minimal(base_size = 12) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          plot.title = element_text(hjust = 0.5))
  return(p)
}

custom_barplot <- function(enrich_result, title = "", showCategory = 20,
                           bar_color = "#CF4D42", bar_width = 0.7) {
  df <- as.data.frame(enrich_result)
  if (nrow(df) == 0) return(NULL)
  
  df <- df[order(df$pvalue), ]
  if (nrow(df) > showCategory) df <- df[1:showCategory, ]
  
  df$GeneRatio_numeric <- sapply(df$GeneRatio, function(x) {
    parts <- strsplit(x, "/")[[1]]
    as.numeric(parts[1]) / as.numeric(parts[2])
  })
  
  df$Description <- factor(df$Description, levels = df$Description[order(df$GeneRatio_numeric)])
  
  p <- ggplot(df, aes(x = GeneRatio_numeric, y = Description)) +
    geom_col(width = bar_width, fill = bar_color) +
    labs(x = "Gene Ratio", y = "", title = title) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(hjust = 0.5),
          axis.text.y = element_text(size = 10))
  return(p)
}

if (!is.null(kk_up) && nrow(kk_up) > 0) {
  p_bar_up <- custom_barplot(kk_up, title = "Up-regulated KEGG Enrichment",
                             showCategory = 20, bar_color = "#CF4D42", bar_width = 0.7)
  if (!is.null(p_bar_up)) {
    ggsave("Fig4b_KO_up_barplot.pdf", p_bar_up, width = 10, height = 8)
  }
}

if (!is.null(kk_down) && nrow(kk_down) > 0) {
  p_bar_down <- custom_barplot(kk_down, title = "Down-regulated KEGG Enrichment",
                               showCategory = 20, bar_color = "#0066C0", bar_width = 0.7)
  if (!is.null(p_bar_down)) {
    ggsave("Fig4b_KO_down_barplot.pdf", p_bar_down, width = 10, height = 8)
  }
}

if(!is.null(up_result_with_hierarchy)) {
  level1_summary <- up_result_with_hierarchy %>%
    group_by(Level1) %>%
    summarise(
      Count = n(),
      Pathways = paste(ID[1:min(5, n())], collapse = ", "),
      .groups = 'drop'
    )
  write.csv(level1_summary, "KO_up_Level1_summary.csv", row.names = FALSE)
  print(level1_summary)
}

if(!is.null(down_result_with_hierarchy)) {
  level1_summary <- down_result_with_hierarchy %>%
    group_by(Level1) %>%
    summarise(
      Count = n(),
      Pathways = paste(ID[1:min(5, n())], collapse = ", "),
      .groups = 'drop'
    )
  write.csv(level1_summary, "KO_down_Level1_summary.csv", row.names = FALSE)
  print(level1_summary)
}

fmt_pval <- function(p, digits = 2) {
  if (is.na(p)) return("p = NA")
  if (p <= 0) return("p = 0")
  sprintf("p = %.*e", digits, p)
}

plot_complementary_vs_drg <- function(data, drg_var, drg_name, color, file_name) {
  x <- data[[drg_var]]
  y <- data$`Mean of complementary index`
  
  gam_fit <- gam(y ~ s(x, bs = "cs"), data = data)
  gam_sum <- summary(gam_fit)
  
  r_sq <- round(gam_sum$r.sq, 3)
  p_val <- gam_sum$s.pv
  p_label <- fmt_pval(p_val)
  label_text <- paste0("GAM R² = ", r_sq, "\n", p_label)
  
  x_min <- min(x, na.rm = TRUE)
  x_max <- max(x, na.rm = TRUE)
  y_min <- min(y, na.rm = TRUE)
  y_max <- max(y, na.rm = TRUE)
  x_pos <- x_max - 0.05 * (x_max - x_min)
  y_pos <- y_max - 0.05 * (y_max - y_min)
  
  p <- ggplot(data, aes(x = .data[[drg_var]], y = `Mean of complementary index`)) +
    geom_point(shape = 21, size = 4, alpha = 0.8, fill = color, color = "black") +
    geom_smooth(method = "gam", 
                formula = y ~ s(x, bs = "cs"),
                se = TRUE, 
                color = color, 
                fill = "#EEEEEE", 
                lwd = 1.2) +
    annotate("text", x = x_pos, y = y_pos, label = label_text, 
             hjust = 1, vjust = 1, size = 4, family = "serif") +
    labs(x = drg_name, y = "Mean of complementary index") +
    theme_bw(base_size = 12) +
    theme(
      axis.title.x = element_text(),
      axis.title.y = element_text()
    )
  
  view_plot <- p + canvas(width = 7, height = 5)
  print(view_plot)
  ggsave(file_name, plot = p, width = 7, height = 5)
}

rel_df <- read_excel("relationship.xlsx")

data_up <- rel_df %>%
  select(sampleID, upregulated_in_sample, `Mean of complementary index`) %>%
  na.omit()
plot_complementary_vs_drg(data_up, "upregulated_in_sample", 
                          "Upregulated DRGs in community", 
                          color = "#587899", 
                          file_name = "Fig4c_upregulated.pdf")

data_down <- rel_df %>%
  select(sampleID, downregulated_in_sample, `Mean of complementary index`) %>%
  na.omit()
plot_complementary_vs_drg(data_down, "downregulated_in_sample", 
                          "Downregulated DRGs in community", 
                          color = "#CA8284", 
                          file_name = "Fig4c_downregulated.pdf")
