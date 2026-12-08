library(vegan)
library(dplyr)
library(psych)
library(ggplot2)
library(corrplot)
library(ComplexHeatmap)
library(circlize)
library(ggview)

metaT <- read.csv("vsd_metaT.csv")
metaG <- read.csv("vsd_metaG.csv")
taxo <- read.csv("vsd_taxo_new.csv")
meta_ex <- read.delim("metadata_sup_temperature.tsv", header = TRUE, sep = "\t")

rownames(meta_ex) <- meta_ex$sampleID
meta_ex$sampleID <- NULL

numeric_vars <- sapply(meta_ex, is.numeric)
vars_to_use <- names(numeric_vars)[numeric_vars]
complete_samples <- rownames(meta_ex)[complete.cases(meta_ex[, vars_to_use])]

common_samples <- Reduce(intersect, list(
  colnames(metaT),
  colnames(metaG),
  colnames(taxo),
  complete_samples
))

metaT <- metaT[, common_samples, drop = FALSE]
metaG <- metaG[, common_samples, drop = FALSE]
taxo <- taxo[, common_samples, drop = FALSE]
meta_ex <- meta_ex[common_samples, , drop = FALSE]
env_vars <- names(meta_ex)[sapply(meta_ex, is.numeric)]
env_vars <- env_vars[env_vars != "SampleID"]

numeric_meta <- meta_ex[, env_vars]

pearson_results <- corr.test(numeric_meta, method = "pearson", adjust = "none")
pearson_corr_matrix <- pearson_results$r
pearson_p_matrix <- pearson_results$p


run_mantel_per_dataset <- function(data_matrix, data_name) {
  bio_dist <- vegdist(t(data_matrix), method = "bray")
  
  results <- list()
  
  for (var in env_vars) {
    env_dist <- dist(meta_ex[[var]], method = "euclidean")
    test_result <- mantel(bio_dist, env_dist, permutations = 999)
    
    results[[var]] <- data.frame(
      EnvFactor = var,
      r = test_result$statistic,
      p = test_result$signif,
      Data_Type = data_name
    )
  }
  
  return(do.call(rbind, results))
}

mantel_df_metaT <- run_mantel_per_dataset(metaT, "Transcript")
mantel_df_metaG <- run_mantel_per_dataset(metaG, "Gene")
mantel_df_taxo <- run_mantel_per_dataset(taxo, "OTU")

r_matrix <- data.frame(stringsAsFactors = FALSE)
p_matrix <- data.frame(stringsAsFactors = FALSE)

env_factors <- unique(mantel_df_taxo$EnvFactor)

for (env_factor in env_factors) {
  r_row <- data.frame(
    OTU = mantel_df_taxo$r[mantel_df_taxo$EnvFactor == env_factor],
    Gene = mantel_df_metaG$r[mantel_df_metaG$EnvFactor == env_factor],
    Transcript = mantel_df_metaT$r[mantel_df_metaT$EnvFactor == env_factor]
  )
  
  p_row <- data.frame(
    OTU = mantel_df_taxo$p[mantel_df_taxo$EnvFactor == env_factor],
    Gene = mantel_df_metaG$p[mantel_df_metaG$EnvFactor == env_factor],
    Transcript = mantel_df_metaT$p[mantel_df_metaT$EnvFactor == env_factor]
  )
  
  r_matrix <- bind_rows(r_matrix, r_row)
  p_matrix <- bind_rows(p_matrix, p_row)
}

r_matrix <- t(r_matrix)
p_matrix <- t(p_matrix)

rownames(r_matrix) <- c("OTU", "Gene", "Transcript")
rownames(p_matrix) <- c("OTU", "Gene", "Transcript")
colnames(r_matrix) <- env_factors
colnames(p_matrix) <- env_factors

pdf(file = "FigS10B_mantel_correlation.pdf", width = 7, height = 6)
corrplot(r_matrix, 
         p.mat = p_matrix, 
         sig.level = 0.05, 
         insig = "blank",
         method = "square",      
         tl.col = "black",
         tl.pos = "l",
         title = "Distance correlation between microbiome compositions and environment factors")
dev.off()

pdf(file = "FigS10B_pearson_correlation_plot.pdf", width = 7, height = 6)
corrplot(pearson_corr_matrix, 
         p.mat = pearson_p_matrix, 
         sig.level = 0.05, 
         insig = "blank",
         method = "square",
         tl.col = "black",
         tl.pos = "t",
         type = "upper",
         diag = FALSE)
dev.off()

metaT_full <- read.csv("vsd_metaT.csv")
metaG_full <- read.csv("vsd_metaG.csv")
taxo_full <- read.csv("vsd_taxo_new.csv")

common_samples_analysis2 <- Reduce(intersect, list(
  colnames(metaT_full),
  colnames(metaG_full),
  colnames(taxo_full)
))

metaT_full <- metaT_full[, common_samples_analysis2, drop = FALSE]
metaG_full <- metaG_full[, common_samples_analysis2, drop = FALSE]
taxo_full <- taxo_full[, common_samples_analysis2, drop = FALSE]

dist_taxo <- vegdist(t(taxo_full), method = "bray")
dist_metaG <- vegdist(t(metaG_full), method = "bray")
dist_metaT <- vegdist(t(metaT_full), method = "bray")

mantel_taxo_metaT <- mantel(dist_taxo, dist_metaT, method = "pearson", permutations = 999)
mantel_taxo_metaG <- mantel(dist_taxo, dist_metaG, method = "pearson", permutations = 999)
mantel_metaG_metaT <- mantel(dist_metaG, dist_metaT, method = "pearson", permutations = 999)

r_taxo_metaG <- round(mantel_taxo_metaG$statistic, 3)
p_taxo_metaG <- round(mantel_taxo_metaG$signif, 3)
r_taxo_metaT <- round(mantel_taxo_metaT$statistic, 3)
p_taxo_metaT <- round(mantel_taxo_metaT$signif, 3)
r_metaG_metaT <- round(mantel_metaG_metaT$statistic, 3)
p_metaG_metaT <- round(mantel_metaG_metaT$signif, 3)

dist_taxo_vec <- as.dist(dist_taxo)
dist_metaG_vec <- as.dist(dist_metaG)
dist_metaT_vec <- as.dist(dist_metaT)

# replace the pair of distance vectors for any pariwise relationship 
scatter_data <- data.frame(
  Taxonomic_Distance = dist_metaG_vec,
  Functional_Distance = dist_metaT_vec
)

p <- ggplot(scatter_data, aes(x = Taxonomic_Distance, y = Functional_Distance)) +
  geom_point(alpha = 0.5, size = 3, color = "#7D7D7D") +
  labs(
    x = "Bray-Curtis distance (taxo)",
    y = "Bray-Curtis distance (metaT)"
  ) +
  theme_test() +
  annotate("text", x = Inf, y = -Inf,
           label = paste("Mantel r =", r_metaG_metaT, "\n p =", p_metaG_metaT),
           hjust = 1, vjust = 0, size = 4, color = "black",
           family = "serif")

view_plot <- p + canvas(width =3, height =4.5)
print(view_plot)
ggsave("Fig10C_mantel_metaG_metaT_function.pdf", plot = p, width = 3, height = 4.5)

data_community <- t(metaT)
dist_bray <- vegdist(data_community, method = "bray", binary = FALSE)

pcoa_full <- cmdscale(dist_bray, k = 7, eig = TRUE)
pcoa_coords <- pcoa_full$points  # 7 列：PCoA1 到 PCoA7
rownames(pcoa_coords) <- rownames(data_community)

for (i in 1:7) {
  pc_name <- paste0("PCoA", i)
  pc_vector <- pcoa_coords[, i]
  meta_ex[[pc_name]] <- pc_vector[match(rownames(meta_ex), names(pc_vector))]
}

eig <- pcoa_full$eig
total_var <- sum(eig)
expl_prop <- round(eig / total_var * 100, 2)

env_vars <- c(
  "COD_inf", "TP_inf", "TN_inf", "ammonium_inf",
  "conductivity_inf", "treatment_capacity",
  "COD_TN_inf", "COD_TP_inf", "TN_TP_inf", "Temperature"
)

meta_env <- meta_ex[, env_vars, drop = FALSE]

n_vars <- length(env_vars)
n_axes <- 7

cor_r <- matrix(NA, nrow = n_vars, ncol = n_axes)
cor_p <- matrix(NA, nrow = n_vars, ncol = n_axes)

rownames(cor_r) <- rownames(cor_p) <- env_vars
colnames(cor_r) <- colnames(cor_p) <- paste0("PCoA", 1:n_axes)

for (i in 1:n_axes) {
  pc_col <- paste0("PCoA", i)
  
  for (var in env_vars) {
    x <- meta_ex[[var]]
    y <- meta_ex[[pc_col]]
    
    valid <- !is.na(x) & !is.na(y)
    x_clean <- x[valid]
    y_clean <- y[valid]
    
    if (length(x_clean) < 3) {
      cor_r[var, pc_col] <- cor_p[var, pc_col] <- NA
      next
    }
    
    if (sd(x_clean) == 0 || sd(y_clean) == 0) {
      cor_r[var, pc_col] <- cor_p[var, pc_col] <- NA
    } else {
      test <- cor.test(x_clean, y_clean, method = "pearson")
      cor_r[var, pc_col] <- test$estimate   # r
      cor_p[var, pc_col] <- test$p.value    # p
    }
  }
}

cor_r_df <- as.data.frame(cor_r)
cor_p_df <- as.data.frame(cor_p)

pco1_3_r_df <- abs(cor_r_df[ ,1:3])
my_color <- colorRamp2(c(0, 0.1025, 0.205, 0.3075, 0.41), c("#F5F6E6", "#93D4B9", "#44B3C2","#2178B4","#1C3387"))

ht_pco1_3 <- Heatmap(
  as.matrix(pco1_3_r_df),
  name = "|Pearson r|",
  col = my_color,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  row_title = "Environmental Variables",
  column_title = "PCoA Axis",
  column_title_rot = 0,
  row_names_side = "left",
  show_row_names = TRUE,
  show_column_names = TRUE,
  border = TRUE,
  border_gp = gpar(col = "black")
    }
  }
)

pdf("FigS10D_PCoA_corr_function_metaT.pdf", width = 7.5, height = 7.5)
draw(ht_pco1_3)
dev.off()