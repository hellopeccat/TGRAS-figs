library(readr)
library(tidyr)
library(dplyr)
library(circlize)

colors_phylum <- c(
  "Pseudomonadota"    = "#FF4F4C",
  "Patescibacteria"   = "#548FD1",
  "Chloroflexota"     = "#73C5BE",
  "Bacteroidota"      = "#E8EFA7",
  "Actinomycetota"    = "#EF905C",
  "Acidobacteriota"   = "#98C8F3",
  "Planctomycetota"   = "#2EA99D",
  "Bdellovibrionota"  = "#BADCBC",
  "Armatimonadota"    = "#FA721E",
  "Myxococcota"       = "#AFB28E",
  "Gemmatimonadota"   = "#BAAB00",
  "Others"            = "#233D40"
)

chord_plot <- function(input_file, output_file, group_color, gene_order) {
  df <- read_tsv(input_file)
  df_wide <- df %>%
    spread(key = phylum, value = mean_relative_abundance, fill = 0)
  df_wide <- as.data.frame(df_wide)
  rownames(df_wide) <- df_wide$group
  df_wide <- df_wide[, -1]
  mat <- as.matrix(df_wide)
  mat_log <- 100000 * mat
  mat_log <- mat_log[, colSums(mat_log != 0) > 0]
  
  grid_col <- setNames(
    c(rep(group_color, nrow(mat_log)), colors_phylum),
    c(rownames(mat_log), names(colors_phylum))
  )
  
  color_mat <- matrix(nrow = nrow(mat_log), ncol = ncol(mat_log))
  rownames(color_mat) <- rownames(mat_log)
  colnames(color_mat) <- colnames(mat_log)
  for (i in 1:nrow(mat_log)) {
    for (j in 1:ncol(mat_log)) {
      color_mat[i, j] <- colors_phylum[colnames(mat_log)[j]]
    }
  }
  
  circos.clear()
  pdf(output_file, width = 7.5, height = 7.5)
  par(cex = 0.6, mar = c(0, 0, 0, 0))
  chordDiagram(
    mat_log,
    grid.col = grid_col,
    transparency = 0.4,
    col = color_mat,
    link.border = NA,
    annotationTrackHeight = c(0.2, 0.1),
    order = c(gene_order, colnames(mat_log))
  )
  dev.off()
}

chord_plot(
  input_file = "focus_phylum_Phosphorus.tsv",
  output_file = "chord_phlym_Phosphorus.pdf",
  group_color = "#CD4A01",
  gene_order = c("ppk1", "ppk2", "ppx-gppA")
)

chord_plot(
  input_file = "focus_phylum_Sulfur.tsv",
  output_file = "chord_phlym_Sulfur.pdf",
  group_color = "#4570A0",
  gene_order = c("sat-cysC", "cysNC-cysD", "cysN-cysC-cysD", "cysJI", "sir",
                 "sat", "aprAB", "dsrABL", "dsrMKJOP",
                 "sqr", "fccAB", "tusA", "dsrEFH", "dsrC", "sorAB", "soeABC",
                 "SOX", "sor", "phsABC")
)

chord_plot(
  input_file = "focus_phylum_Carbon.tsv",
  output_file = "chord_phlym_Carbon.pdf",
  group_color = "#E7AA00",
  gene_order = c("UGP2", "glgC", "GYS-GYG", "K16150", "K16153", "glgA(K00703)", "K16149",
                 "glgB", "ascA", "ascE", "fdhAB", "fhs", "folD-fchA", "metFV-rnfC2",
                 "acsBCD", "K15024", "pta(K00625)", "pta(K13788)", "ackA", "MCR")
)

chord_plot(
  input_file = "focus_phylum_Nitrogen.tsv",
  output_file = "chord_phlym_Nitrogen.pdf",
  group_color = "#1A9F77",
  gene_order = c("narGHI", "napAB", "nirK", "nirS", "norBC", "norVW", "nosZ",
                 "nirBD", "nrfAH", "narB", "nasAB", "nirA", "nasDE",
                 "anfHGDK", "vnfHGDK", "amoABC", "hao", "nxrAB")
)
