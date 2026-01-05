# install.packages("vegan")  # run once
# install.packages("ggplot2")
# install.packages(c("jsonlite", "rlang"))
install.packages("pheatmap")


library(vegan)

# setwd("path/to/your/cleaned data")  # uncomment and set your path if needed

# helper to read a labeled distance matrix from CSV in this folder
read_dist_matrix <- function(filename) {
  df <- read.csv(filename, check.names = FALSE)
  rownames(df) <- df$label      # use label column as row names
  as.matrix(df[ , -1, drop = FALSE]) # nolint
}

# === 1) GIGEO: 18 x 18 ===
geo_gigeo <- read_dist_matrix("gigeo_geo_matrix.csv")
gen_gigeo <- read_dist_matrix("gigeo_genetic_matrix.csv")

mantel_gigeo <- mantel(geo_gigeo, gen_gigeo,
                       method = "pearson",
                       permutations = 9999)
cat("GIGEO Mantel:\n")
print(mantel_gigeo)
cat("\n\n")

# === 2) Regiones: 6 x 6 GEO vs 7 x 7 GEN ===
geo_regiones <- read_dist_matrix("regiones_geo_matrix.csv")
gen_regiones <- read_dist_matrix("regiones_genetic_matrix.csv")

# only compare overlapping labels (if any match)
common_reg <- intersect(rownames(geo_regiones), rownames(gen_regiones))
geo_regiones_sub <- geo_regiones[common_reg, common_reg]
gen_regiones_sub <- gen_regiones[common_reg, common_reg]

cat("Common labels in REGIONES:", common_reg, "\n")

if (length(common_reg) > 1) {
  mantel_regiones <- mantel(geo_regiones_sub, gen_regiones_sub,
                            method = "pearson",
                            permutations = 9999)
  cat("REGIONES Mantel:\n")
  print(mantel_regiones)
  cat("\n\n")
} else {
  cat("Not enough overlapping labels to run Mantel for REGIONES.\n\n")
}

# === 3) ACGEO: 7 x 7 GEO vs 8 x 8 GEN ===
geo_acgeo <- read_dist_matrix("acgeo_geo_matrix.csv")
gen_acgeo <- read_dist_matrix("acgeo_genetic_matrix.csv")

common_ac <- intersect(rownames(geo_acgeo), rownames(gen_acgeo))
geo_acgeo_sub <- geo_acgeo[common_ac, common_ac]
gen_acgeo_sub <- gen_acgeo[common_ac, common_ac]

cat("Common labels in ACGEO:", common_ac, "\n")

if (length(common_ac) > 1) {
  mantel_acgeo <- mantel(geo_acgeo_sub, gen_acgeo_sub,
                         method = "pearson",
                         permutations = 9999)
  cat("ACGEO Mantel:\n")
  print(mantel_acgeo)
  cat("\n\n")
} else {
  cat("Not enough overlapping labels to run Mantel for ACGEO.\n\n")
}

# install.packages("ggplot2")  # run once
library(ggplot2)

# 1. Extract upper triangle (no duplicates, no zeros on diagonal)
geo_vec <- geo_gigeo[upper.tri(geo_gigeo)]
gen_vec <- gen_gigeo[upper.tri(gen_gigeo)]

mantel_df <- data.frame(
  geo = as.numeric(geo_vec),
  gen = as.numeric(gen_vec)
)

# 2. Basic scatter + regression line
ggplot(mantel_df, aes(x = geo, y = gen)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
  labs(
    title = "Isolation by Distance (GIGEO)",
    subtitle = "Mantel r = 0.415, p = 0.0004",
    x = "Geographic distance",
    y = "Genetic distance"
  ) +
  theme_minimal()

# install.packages("pheatmap")  # run once
library(pheatmap)

# Geo distance heatmap
pheatmap(
  geo_gigeo,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  main = "Geographic distance (GIGEO)",
  silent = TRUE  # avoids printing extra text
)

# Genetic distance heatmap
pheatmap(
  gen_gigeo,
  clustering_distance_rows = "euclidean",
  clustering_distance_cols = "euclidean",
  main = "Genetic distance (GIGEO)",
  silent = TRUE
)
