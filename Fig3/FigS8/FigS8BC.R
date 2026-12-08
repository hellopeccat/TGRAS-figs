library(openxlsx)
library(ComplexHeatmap)
library(circlize)

standard_column_names_completeness <- c(
  "genome",
  "Glycogen biosynthesis",
  "Methanogenesis, CO2 => methane",
  "Methanogenesis, acetate => methane",
  "Methanogenesis, methanol => methane",
  "Methanogenesis, methylamine/dimethylamine/trimethylamine => methane",
  "Reductive acetyl-CoA pathway",
  "Anammox",
  "DNRA",
  "Denitrification",
  "Nitrate assimilation",
  "Nitrification",
  "Nitrifier denitrification",
  "Partial denitrification missing NOR and NOS",
  "Assimilatory sulfate reduction",
  "Dissimilatory sulfate reduction",
  "Sulfide oxidation",
  "Complex I: NAD(P)H:quinone oxidoreductase, chloroplasts and cyanobacteria",
  "Complex I: NADH dehydrogenase (ubiquinone) 1 alpha subcomplex",
  "Complex I: NADH:quinone oxidoreductase, prokaryotes",
  "Complex II: Fumarate reductase, prokaryotes",
  "Complex II: Succinate dehydrogenase (ubiquinone)",
  "Complex II: Succinate dehydrogenase, prokaryotes",
  "Complex III: Cytochrome bc1 complex",
  "Complex III: Cytochrome bc1 complex respiratory unit",
  "Complex III: Cytochrome bd ubiquinol oxidase",
  "Complex IV High affinity: Cytochrome bd ubiquinol oxidase",
  "Complex IV High affinity: Cytochrome c oxidase, cbb3-type",
  "Complex IV Low affinity: Cytochrome aa3-600 menaquinol oxidase",
  "Complex IV Low affinity: Cytochrome c oxidase",
  "Complex IV Low affinity: Cytochrome c oxidase, prokaryotes",
  "Complex IV Low affinity: Cytochrome o ubiquinol oxidase",
  "Complex V: F-type ATPase, eukaryotes",
  "Complex V: F-type ATPase, prokaryotes and chloroplasts",
  "Complex V: V-type ATPase, eukaryotes",
  "Complex V: V/A-type ATPase, prokaryotes"
)

standard_column_names_genes <- c(
  "genome",
  "Nitrogen: amoABC", "Nitrogen: hao", "Nitrogen: napAB", "Nitrogen: narGHI",
  "Nitrogen: nirK", "Nitrogen: nirS", "Nitrogen: norBC", "Nitrogen: norVW", "Nitrogen: nosZ",
  "Sulfur: sat", "Sulfur: aprAB", "Sulfur: dsrABL", "Sulfur: dsrMKJOP"
)

df_completeness <- read.xlsx("completeness.xlsx", colNames = TRUE)
colnames(df_completeness) <- standard_column_names_completeness

func_group <- read.xlsx("function_group.xlsx")
colnames(func_group) <- c("function_name", "group")
func_group <- func_group[func_group$function_name %in% colnames(df_completeness), ]
function_to_group <- setNames(func_group$group, func_group$function_name)
column_split_vector <- function_to_group[colnames(df_completeness)[2:ncol(df_completeness)]]
column_split_factor <- factor(column_split_vector,
                              levels = c(
                                "Carbon", "Nitrogen", "Sulfur",
                                "Complex I", "Complex II", "Complex III",
                                "Complex IV High affinity", "Complex IV Low affinity",
                                "Complex V"
                              ))

genus_df <- read.xlsx("genus_group.xlsx")
rownames(genus_df) <- genus_df$genome
row_genus <- genus_df[match(df_completeness$genome, genus_df$genome), "genus"]
row_split_factor <- factor(row_genus, levels = unique(row_genus))

my_color <- colorRamp2(c(0, 0.25, 0.5, 0.75, 1), c("#F5F6E6", "#93D4B9", "#44B3C2", "#2178B4", "#1C3387"))

ht_completeness <- Heatmap(
  as.matrix(df_completeness[, -1]),
  name = "Completeness Score",
  col = my_color,
  cluster_columns = FALSE,
  row_title = character(0),
  row_title_side = "right",
  row_title_rot = 0,
  cluster_rows = TRUE,
  cluster_row_slices = TRUE,
  clustering_distance_rows = "euclidean",
  clustering_method_rows = "complete",
  show_row_dend = TRUE,
  row_dend_side = "left",
  show_row_names = FALSE,
  show_column_dend = FALSE,
  row_split = row_split_factor,
  column_split = column_split_factor,
  gap = unit(1, "mm"),
  row_gap = unit(1, "mm"),
  column_gap = unit(1, "mm"),
  border = TRUE,
  border_gp = gpar(col = "black")
)

pdf("final_heatmap.pdf", width = 7.5, height = 7.5)
draw(ht_completeness)
dev.off()

df_genes <- read.xlsx("gene_presence.xlsx", colNames = TRUE)
colnames(df_genes) <- standard_column_names_genes
df_genes <- df_genes[-1, , drop = FALSE]

func_group_genes <- read.xlsx("function_group_for_genes.xlsx")
colnames(func_group_genes) <- c("function_name", "group")
func_group_genes <- func_group_genes[func_group_genes$function_name %in% colnames(df_genes), ]

function_to_group_genes <- setNames(func_group_genes$group, func_group_genes$function_name)
column_split_vector_genes <- function_to_group_genes[colnames(df_genes)[2:ncol(df_genes)]]
column_split_factor_genes <- factor(column_split_vector_genes, levels = c("Nitrogen", "Sulfur"))

genus_df_genes <- read.xlsx("genus_group.xlsx")
rownames(genus_df_genes) <- genus_df_genes$genome

desired_order <- c(
  "JAHEIA01", "Competibacter_A", "JAEUKA01", "M3007",
  "JADJTE01", "Vicinibacter", "OLB17",
  "Promineifilum", "JADJYJ01", "Defluviilinea",
  "Nitrospira_D", "Nitrospira_A"
)

df_genes$genus <- genus_df_genes[match(df_genes$genome, genus_df_genes$genome), "genus"]
df_genes$genus <- factor(df_genes$genus, levels = desired_order)
df_genes <- df_genes[order(df_genes$genus), ]

row_split_factor_genes <- df_genes$genus

mat_genes <- as.matrix(df_genes[, !(colnames(df_genes) %in% c("genome", "genus"))])

my_color_genes <- colorRamp2(c(FALSE, TRUE), c("white", "#FF962A"))

ht_genes <- Heatmap(
  mat_genes,
  name = "Gene Presence",
  col = my_color_genes,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_row_names = FALSE,
  show_column_dend = FALSE,
  row_split = row_split_factor_genes,
  column_split = column_split_factor_genes,
  gap = unit(1, "mm"),
  row_gap = unit(1, "mm"),
  column_gap = unit(1, "mm"),
  border = TRUE,
  border_gp = gpar(col = "black"),
  row_title = character(0),
  row_title_side = "right",
  row_title_rot = 0
)

pdf("gene_presence_heatmap.pdf", width = 7.5, height = 7.5)
draw(ht_genes)
dev.off()
