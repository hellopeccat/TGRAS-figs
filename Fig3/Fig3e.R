library(openxlsx)
library(ComplexHeatmap)
library(circlize)
library(grid)

standard_column_names_traits_top10 <- c(
  "Cluster", "glgC", "K16150", "glgA(K00703)", "K16149", "glgB", "fhs", "folD-fchA", "metFV-rnfC2", "pta(K00625)", "pta(K13788)", "ackA",
  "nirK", "norBC", "nosZ", "nrfAH", "nasAB", "nirA", "nasDE",
  "ppk1", "ppk2", "ppx-gppA",
  "sat-cysC", "cysNC-cysD", "cysN-cysC-cysD", "dsrABL", "sqr", "fccAB", "tusA", "dsrEFH", "SOX"
)

standard_column_names_traits_trait <- c(
  "metaT_mean", "phylum", "class", "order", "family", "genus",
  "Poly-P accumulation", "Poly-P degradation",
  "Methanogenesis", "Acetogenesis", "Glycogen biosynthesis", "Glycogen biosynthesis (partial)",
  "Thiosulfate disproportionation", "Sulfur disproportionation",
  "Assimilatory sulfate reduction", "Dissimilatory sulfate reduction", "Dissimilatory sulfate reduction (partial)", "Sulfide oxidation", "Thiosulfate oxidation",
  "Denitrification", "Nitrifier denitrification", "Nitrification", "Anammox", "Nitrogen fixation",
  "DNRA", "Nitrate/nitrite assimilation", "Potential non-dentrifying N2O reduction",
  "Partial_denitrification missing NOR and NOS"
)

Carbon_colors <- colorRamp2(c(FALSE, TRUE), c("white", "#E7AA00"))
Nitrogen_colors <- colorRamp2(c(FALSE, TRUE), c("white", "#1A9F77"))
Phosphorus_colors <- colorRamp2(c(FALSE, TRUE), c("white", "#CD4A01"))
Sulfur_colors <- colorRamp2(c(FALSE, TRUE), c("white", "#4570A0"))

make_heatmap <- function(df, colors, title, cell_shape = c("circle", "rect")) {
  cell_shape <- match.arg(cell_shape)
  mat <- as.matrix(df[, -1])
  Heatmap(
    mat,
    name = "Presence",
    col = colors,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    show_row_names = FALSE,
    show_column_dend = FALSE,
    column_title = title,
    column_title_side = "top",
    gap = unit(1, "mm"),
    row_gap = unit(1, "mm"),
    column_gap = unit(1, "mm"),
    border = TRUE,
    border_gp = gpar(col = "black"),
    rect_gp = gpar(type = "none"),
    cell_fun = function(j, i, x, y, w, h, fill) {
      grid.segments(x0 = x - 0 * w, x1 = x - 0 * w, y0 = y - 0.5 * h, y1 = y + 0.5 * h, gp = gpar(col = "grey", lwd = 1))
      grid.segments(x0 = x - 0.5 * w, x1 = x + 0.5 * w, y0 = y - 0 * h, y1 = y - 0 * h, gp = gpar(col = "grey", lwd = 1))
      value <- mat[i, j]
      if (isTRUE(value)) {
        if (cell_shape == "circle") {
          grid.circle(x, y, r = min(w, h) * 0.45, gp = gpar(col = "black", fill = fill, lwd = 1))
        } else {
          grid.rect(x, y, width = w, height = h, gp = gpar(col = "black", fill = fill, lwd = 1))
        }
      } else {
        if (cell_shape == "rect") {
          grid.rect(x, y, width = w, height = h, gp = gpar(col = NA, fill = NA))
        }
      }
    },
    row_title = character(0),
    row_title_side = "right",
    row_title_rot = 0
  )
}

build_group_dfs <- function(df_traits, func_group_traits, id_col, col_order, cell_shape, output_pdf) {
  func_group_traits <- func_group_traits[func_group_traits$function_name %in% intersect(colnames(df_traits), func_group_traits$function_name), ]
  function_to_group_traits <- setNames(func_group_traits$group, func_group_traits$function_name)
  trait_columns <- colnames(df_traits)[!colnames(df_traits) %in% c("metaT_mean", "phylum", "class", "order", "family", "genus", id_col)]
  column_groups <- function_to_group_traits[trait_columns]
  groups <- unique(column_groups)
  dfs <- list()
  for (group in groups) {
    cols_in_group <- names(which(column_groups == group))
    dfs[[group]] <- df_traits[, c(id_col, cols_in_group), drop = FALSE]
  }
  row_ids <- df_traits[[id_col]]
  dfs <- lapply(dfs, function(x) x[order(factor(row_ids, levels = col_order)), ])
  ht_Carbon <- make_heatmap(dfs[["Carbon"]], Carbon_colors, "Carbon", cell_shape)
  ht_Nitrogen <- make_heatmap(dfs[["Nitrogen"]], Nitrogen_colors, "Nitrogen", cell_shape)
  ht_Phosphorus <- make_heatmap(dfs[["Phosphorus"]], Phosphorus_colors, "Phosphorus", cell_shape)
  ht_Sulfur <- make_heatmap(dfs[["Sulfur"]], Sulfur_colors, "Sulfur", cell_shape)
  ht_combined <- ht_Carbon + ht_Nitrogen + ht_Phosphorus + ht_Sulfur
  pdf(output_pdf, width = 7.5, height = 7.5)
  draw(ht_combined)
  dev.off()
}

df_traits_top10 <- read.xlsx("active_genera_in_top10.xlsx", colNames = TRUE)
colnames(df_traits_top10) <- standard_column_names_traits_top10
func_group_traits <- read.xlsx("function_group_for_traits.xlsx")
colnames(func_group_traits) <- c("function_name", "group")

desired_order_top10 <- c(
  "JAHEIA01", "Competibacter_A", "JAEUKA01", "M3007",
  "JADJTE01", "Vicinibacter", "OLB17",
  "Promineifilum", "JADJYJ01", "Defluviilinea",
  "Nitrospira_D", "Nitrospira_A"
)

build_group_dfs(df_traits_top10, func_group_traits, "Cluster", desired_order_top10, "circle", "Top10_distribution.pdf")

df_traits_trait <- read.xlsx("genus_trait.xlsx", colNames = TRUE)
colnames(df_traits_trait) <- standard_column_names_traits_trait

desired_order_trait <- c(
  "JAHCIE01", "Promineifilum", "JADJYJ01", "DSNU01", "OLB17",
  "Defluviilinea", "Nitrospira_D", "Nitrospira_A",
  "Vicinibacter", "M3007", "JAEUKA01",
  "JADJTE01", "Competibacter_A", "JAHEIA01"
)

build_group_dfs(df_traits_trait, func_group_traits, "genus", desired_order_trait, "rect", "heatmap_trait.pdf")
