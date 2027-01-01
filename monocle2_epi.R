#!/usr/bin/env Rscript
# Usage: Rscript monocle2_epi.R INPUT.rds OUTPUT_DIR
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !file.exists(args[1])) stop("Expected an input Seurat RDS and an output directory.")
OUT <- args[2]
if (dir.exists(OUT) && length(list.files(OUT))) stop("Choose a new or empty output directory.")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(OUT))
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(monocle)
  library(Biobase)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
epithelium <- readRDS(args[1])
stopifnot(inherits(epithelium, "Seurat"), "RNA" %in% SeuratObject::Assays(epithelium))

# 1. Analysis parameters

set.seed(123)

sample_col <- "Sample_ID"
group_col <- "EOcancer"
malignant_col <- "Malignancy"

max_cells_per_sample <- 100L
n_hvg <- 2000L

DefaultAssay(epithelium) <- "RNA"

# 2. Select normal and malignant epithelial cells

meta <- as.data.frame(epithelium@meta.data)

stopifnot(
  all(c(
    sample_col,
    group_col,
    malignant_col
  ) %in% colnames(meta))
)

meta_use <- meta[
  meta[[group_col]] %in% c("EO", "LO") &
    meta[[malignant_col]] %in% c(
      "malignant",
      "normal epithelium"
    ) &
    !is.na(meta[[sample_col]]) &
    meta[[sample_col]] != "",
  ,
  drop = FALSE
]

stopifnot(
  nrow(meta_use) > 0,
  !anyDuplicated(rownames(meta_use))
)

cat("Available epithelial cells:", nrow(meta_use), "\n")

print(table(
  meta_use[[group_col]],
  meta_use[[malignant_col]]
))

cat(
  "Available samples:",
  length(unique(meta_use[[sample_col]])),
  "\n"
)

# 3. Verify sample-level age-of-onset information

sample_check <- data.table(
  Sample = as.character(meta_use[[sample_col]]),
  EO_LO = as.character(meta_use[[group_col]])
)

sample_group_check <- sample_check[, .(
  N_group = uniqueN(EO_LO)
), by = Sample]

if (any(sample_group_check$N_group > 1L)) {

  print(sample_group_check[N_group > 1L])

  stop("Inconsistent EO/LO annotation within samples.")
}

rm(sample_check, sample_group_check)

gc()

# 4. Randomly sample up to 100 cells per sample

cells_by_sample <- split(
  rownames(meta_use),
  meta_use[[sample_col]]
)

set.seed(123)

selected_cells <- unlist(
  lapply(cells_by_sample, function(x) {

    if (length(x) <= max_cells_per_sample) {

      return(x)

    } else {

      return(sample(
        x,
        size = max_cells_per_sample,
        replace = FALSE
      ))
    }
  }),
  use.names = FALSE
)

stopifnot(
  length(selected_cells) > 0,
  !anyDuplicated(selected_cells)
)

meta_selected <- meta_use[
  selected_cells,
  ,
  drop = FALSE
]

sample_audit <- data.table(
  Sample = meta_selected[[sample_col]],
  EO_LO = meta_selected[[group_col]],
  Malignancy = meta_selected[[malignant_col]]
)

sample_audit <- sample_audit[, .(
  N_cells = .N,
  Normal = sum(Malignancy == "normal epithelium"),
  Malignant = sum(Malignancy == "malignant")
), by = .(Sample, EO_LO)]

stopifnot(
  all(sample_audit$N_cells <= max_cells_per_sample)
)

cat("\nSelected cells:", length(selected_cells), "\n")

cat(
  "Selected samples:",
  uniqueN(sample_audit$Sample),
  "\n"
)

print(table(
  meta_selected[[group_col]],
  meta_selected[[malignant_col]]
))

print(sample_audit[, .(
  Samples = .N,
  Cells = sum(N_cells),
  Normal = sum(Normal),
  Malignant = sum(Malignant)
), by = EO_LO])

rm(meta, meta_use, cells_by_sample)

gc()

# 5. Identify RNA count layers

rna <- epithelium[["RNA"]]

counts_layers <- Layers(
  rna,
  search = "^counts($|\\.)"
)

stopifnot(length(counts_layers) > 0)

cat(
  "\nNumber of RNA count layers:",
  length(counts_layers),
  "\n"
)

layer_cells <- setNames(
  lapply(counts_layers, function(ly) {

    Cells(
      rna,
      layer = ly
    )

  }),
  counts_layers
)

layer_genes <- setNames(
  lapply(counts_layers, function(ly) {

    Features(
      rna,
      layer = ly
    )

  }),
  counts_layers
)

# 6. Identify genes shared across all RNA count layers

common_genes <- Reduce(
  intersect,
  layer_genes
)

stopifnot(
  length(common_genes) >= n_hvg,
  !anyDuplicated(common_genes)
)

cat(
  "Common genes:",
  length(common_genes),
  "\n"
)

# 7. Identify selected cells within each layer

selected_by_layer <- lapply(
  layer_cells,
  function(x) intersect(
    x,
    selected_cells
  )
)

selected_by_layer <- selected_by_layer[
  lengths(selected_by_layer) > 0
]

all_selected <- unlist(
  selected_by_layer,
  use.names = FALSE
)

stopifnot(
  !anyDuplicated(all_selected),
  setequal(all_selected, selected_cells)
)

cat(
  "Layers containing selected cells:",
  length(selected_by_layer),
  "\n"
)

# 8. Extract selected cells directly from individual layers

count_list <- vector(
  "list",
  length(selected_by_layer)
)

names(count_list) <- names(selected_by_layer)

for (i in seq_along(selected_by_layer)) {

  ly <- names(selected_by_layer)[i]

  cc <- selected_by_layer[[i]]

  cat(sprintf(
    "[%d/%d] %s | %d cells\n",
    i,
    length(selected_by_layer),
    ly,
    length(cc)
  ))

  # Obtain raw layer matrix without subsetting through LayerData
  # to avoid dimension dropping in single-cell layers.

  raw_mat <- if (inherits(rna, "Assay5")) rna@layers[[ly]] else LayerData(rna, layer = ly)

  genes_ly <- layer_genes[[ly]]

  cells_ly <- layer_cells[[ly]]

  # Repair one-dimensional singleton layers if necessary

  if (is.null(dim(raw_mat))) {

    stopifnot(
      length(raw_mat) ==
        length(genes_ly) * length(cells_ly)
    )

    raw_mat <- Matrix(
      raw_mat,
      nrow = length(genes_ly),
      ncol = length(cells_ly),
      sparse = TRUE
    )
  }

  stopifnot(
    nrow(raw_mat) == length(genes_ly),
    ncol(raw_mat) == length(cells_ly)
  )

  gene_index <- match(
    common_genes,
    genes_ly
  )

  cell_index <- match(
    cc,
    cells_ly
  )

  stopifnot(
    !anyNA(gene_index),
    !anyNA(cell_index)
  )

  mat <- raw_mat[
    gene_index,
    cell_index,
    drop = FALSE
  ]

  mat <- as(mat, "dgCMatrix")

  dimnames(mat) <- list(
    common_genes,
    cc
  )

  stopifnot(
    identical(rownames(mat), common_genes),
    identical(colnames(mat), cc),
    ncol(mat) == length(cc)
  )

  count_list[[i]] <- mat

  rm(
    raw_mat,
    mat,
    gene_index,
    cell_index
  )

  if (i %% 50L == 0L) gc()
}

# 9. Combine sparse count matrices

counts <- do.call(
  cbind,
  count_list
)

rm(count_list)

gc()

counts <- counts[
  common_genes,
  selected_cells,
  drop = FALSE
]

counts <- as(counts, "dgCMatrix")

stopifnot(
  identical(
    colnames(counts),
    rownames(meta_selected)
  ),
  !anyDuplicated(colnames(counts)),
  !anyDuplicated(rownames(counts)),
  all(is.finite(counts@x)),
  all(counts@x >= 0),
  all(abs(counts@x - round(counts@x)) < 1e-6)
)

# Remove genes and cells with zero expression

keep_cells <- Matrix::colSums(counts) > 0

counts <- counts[
  ,
  keep_cells,
  drop = FALSE
]

counts <- counts[
  Matrix::rowSums(counts) > 0,
  ,
  drop = FALSE
]

meta_selected <- meta_selected[
  colnames(counts),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    colnames(counts),
    rownames(meta_selected)
  )
)

cat("\nCombined count matrix:\n")

print(dim(counts))

print(table(
  meta_selected[[group_col]],
  meta_selected[[malignant_col]]
))

rm(
  rna,
  layer_cells,
  layer_genes,
  selected_by_layer,
  all_selected
)

gc()

# 10. Identify highly variable genes using Seurat

epi_sampled <- CreateSeuratObject(
  counts = counts,
  meta.data = meta_selected,
  assay = "RNA",
  min.cells = 0,
  min.features = 0
)

epi_sampled <- NormalizeData(
  epi_sampled,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

epi_sampled <- FindVariableFeatures(
  epi_sampled,
  selection.method = "vst",
  nfeatures = n_hvg,
  verbose = FALSE
)

ordering_genes <- VariableFeatures(
  epi_sampled
)

ordering_genes <- intersect(
  ordering_genes,
  rownames(counts)
)

cat(
  "Ordering genes:",
  length(ordering_genes),
  "\n"
)

stopifnot(
  length(ordering_genes) > 100L
)

rm(epi_sampled)

gc()

# 11. Construct Monocle2 CellDataSet

pd <- new(
  "AnnotatedDataFrame",
  data = meta_selected
)

gene_annotation <- data.frame(
  gene_short_name = rownames(counts),
  row.names = rownames(counts),
  stringsAsFactors = FALSE
)

fd <- new(
  "AnnotatedDataFrame",
  data = gene_annotation
)

cds <- monocle::newCellDataSet(
  counts,
  phenoData = pd,
  featureData = fd,
  lowerDetectionLimit = 0.5,
  expressionFamily = VGAM::negbinomial.size()
)

stopifnot(
  ncol(cds) == nrow(meta_selected),
  identical(
    colnames(cds),
    rownames(pData(cds))
  )
)

rm(
  counts,
  pd,
  fd,
  gene_annotation,
  meta_selected
)

gc()

# 12. Estimate size factors and set ordering genes

cds <- estimateSizeFactors(cds)

cds <- detectGenes(
  cds,
  min_expr = 0.1
)

ordering_genes <- intersect(
  ordering_genes,
  rownames(cds)
)

cds <- setOrderingFilter(
  cds,
  ordering_genes
)

cat("\nCells used for trajectory analysis:", ncol(cds), "\n")

cat("Total genes:", nrow(cds), "\n")

cat(
  "Ordering genes:",
  sum(fData(cds)$use_for_ordering, na.rm = TRUE),
  "\n"
)

gc()

# 13. DDRTree dimensionality reduction

set.seed(123)

cds <- reduceDimension(
  cds,
  max_components = 2,
  reduction_method = "DDRTree",
  norm_method = "log",
  pseudo_expr = 1,
  scaling = TRUE,
  verbose = TRUE
)

cat("\nDDRTree cell embedding:\n")

print(dim(cds@reducedDimS))

cat("\nDDRTree principal nodes:\n")

print(dim(cds@reducedDimK))

gc()

# 14. Initial trajectory ordering

cds <- orderCells(cds)

gc()

# 15. Inspect initial trajectory

cat("\n========================================\n")
cat("Monocle2 trajectory construction completed\n")
cat("========================================\n")

cat("Total cells:", ncol(cds), "\n")

cat("Total genes:", nrow(cds), "\n")

cat(
  "Ordering genes:",
  sum(fData(cds)$use_for_ordering, na.rm = TRUE),
  "\n"
)

cat(
  "Number of states:",
  length(unique(pData(cds)$State)),
  "\n"
)

print(table(
  pData(cds)$State,
  pData(cds)$Malignancy
))

print(table(
  pData(cds)$State,
  pData(cds)$EOcancer
))

print(summary(
  pData(cds)$Pseudotime
))

# 16. Save initial Monocle2 results

saveRDS(
  cds,
  file.path(
    OUT,
    "cds_initial_ordering.rds"
  )
)

saveRDS(
  list(
    Selected_cells = colnames(cds),
    Common_genes = common_genes,
    Ordering_genes = ordering_genes,
    Sample_audit = sample_audit,
    Parameters = list(
      Max_cells_per_sample = max_cells_per_sample,
      N_HVG = n_hvg,
      Seed = 123,
      Reduction_method = "DDRTree"
    )
  ),
  file.path(
    OUT,
    "Monocle2_input_information.rds"
  )
)

cat(
  "\nResults saved in:",
  normalizePath(OUT),
  "\n"
)

gc()

# Root selection parameters

min_state_cells <- 500
min_normal_cells <- 100

sample_col <- "Sample_ID"

group_col <- "EOcancer"

malignant_col <- "Malignancy"

group_colors <- c(
  "EO" = "#E64B35",
  "LO" = "#4DBBD5"
)

malignant_colors <- c(
  "normal epithelium" = "#4DBBD5",
  "malignant" = "#E64B35"
)

set.seed(123)

# Check initial cell annotations

md <- as.data.frame(pData(cds))

stopifnot(
  all(c(
    "State",
    "Pseudotime",
    group_col,
    malignant_col,
    sample_col
  ) %in% colnames(md)),
  nrow(md) == ncol(cds),
  identical(rownames(md), colnames(cds))
)

meta <- data.table(
  Cell = rownames(md),
  State = as.character(md$State),
  Pseudotime = as.numeric(md$Pseudotime),
  EO_LO = as.character(md[[group_col]]),
  Malignancy = as.character(md[[malignant_col]]),
  Sample = as.character(md[[sample_col]])
)

print(table(meta$EO_LO, meta$Malignancy, useNA = "always"))

cat("Total cells:", ncol(cds), "\n")
cat("Total genes:", nrow(cds), "\n")
cat("Total states:", uniqueN(meta$State), "\n")

# Summarise initial states

root_summary <- meta[
  !is.na(State) &
    Malignancy %in% c("normal epithelium", "malignant"),
  .(
    Total = .N,
    Normal = sum(Malignancy == "normal epithelium"),
    Malignant = sum(Malignancy == "malignant")
  ),
  by = State
]

root_summary[, `:=`(
  Normal_fraction = Normal / Total,
  Malignant_fraction = Malignant / Total,
  Eligible_root = Total >= min_state_cells &
    Normal >= min_normal_cells
)]

setorder(root_summary, -Normal_fraction)

print(root_summary)

# Select the eligible state with the highest normal fraction

root_candidates <- root_summary[
  Eligible_root == TRUE
]

if (nrow(root_candidates) == 0) {
  stop(
    "No state meets the root criteria. Inspect the state counts."
  )
}

setorder(
  root_candidates,
  -Normal_fraction,
  -Normal,
  -Total
)

root_state <- as.integer(root_candidates$State[1])

stopifnot(!is.na(root_state))

cat("\n====================================\n")
cat("Selected root state:", root_state, "\n")
cat("Total cells:", root_candidates$Total[1], "\n")
cat("Normal cells:", root_candidates$Normal[1], "\n")
cat(
  "Normal proportion:",
  round(root_candidates$Normal_fraction[1] * 100, 2),
  "%\n"
)
cat("====================================\n")

# Display root selection

p_root <- ggplot(
  root_summary,
  aes(
    x = reorder(State, Normal_fraction),
    y = Normal_fraction,
    fill = State == as.character(root_state)
  )
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = paste0("n = ", Normal, "/", Total)),
    hjust = -0.05,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c(
      "TRUE" = "#E64B35",
      "FALSE" = "#A8B8C8"
    ),
    guide = "none"
  ) +
  scale_y_continuous(
    labels = percent,
    limits = c(0, 1.30)
  ) +
  coord_flip() +
  theme_classic(base_size = 12) +
  labs(
    x = "Initial trajectory state",
    y = "Normal epithelial fraction",
    title = paste0("Selected root: State ", root_state)
  )

# Reorder without refitting DDRTree

gc()

cds <- orderCells(
  cds,
  root_state = root_state
)
saveRDS(cds, file.path(OUT, "epi_rooted.rds"))

gc()

# Extract reordered metadata

md <- as.data.frame(pData(cds))

meta <- data.table(
  Cell = rownames(md),
  State = as.character(md$State),
  Pseudotime = as.numeric(md$Pseudotime),
  EO_LO = as.character(md[[group_col]]),
  Malignancy = as.character(md[[malignant_col]]),
  Sample = as.character(md[[sample_col]])
)

stopifnot(
  all(is.finite(meta$Pseudotime)),
  !anyNA(meta$State)
)

print(table(meta$State, meta$Malignancy))
print(table(meta$State, meta$EO_LO))

root_cells <- meta[
  Pseudotime == min(Pseudotime)
]

print(root_cells)

cat(
  "Root cell state after ordering:",
  unique(root_cells$State),
  "\n"
)

print(
  meta[, .(
    N = .N,
    Median_pseudotime = median(Pseudotime),
    Mean_pseudotime = mean(Pseudotime)
  ), by = Malignancy]
)

# Align cell and principal graph coordinates

S <- cds@reducedDimS

K <- cds@reducedDimK

stopifnot(
  nrow(S) == 2,
  ncol(S) == nrow(meta),
  nrow(K) == 2
)

if (is.null(colnames(S))) {
  colnames(S) <- colnames(cds)
}

stopifnot(setequal(colnames(S), meta$Cell))

coords <- data.table(
  Cell = colnames(S),
  DDRTree1 = as.numeric(S[1, ]),
  DDRTree2 = as.numeric(S[2, ])
)

plot_data <- merge(
  coords,
  meta,
  by = "Cell",
  sort = FALSE
)

stopifnot(nrow(plot_data) == ncol(cds))

mst <- cds@minSpanningTree

node_names <- colnames(K)

if (is.null(node_names)) {

  stopifnot(
    igraph::vcount(mst) == ncol(K)
  )

  node_names <- igraph::V(mst)$name
}

stopifnot(
  length(node_names) == ncol(K),
  setequal(node_names, igraph::V(mst)$name)
)

nodes <- data.table(
  Node = node_names,
  x = as.numeric(K[1, ]),
  y = as.numeric(K[2, ])
)

edges <- as.data.table(
  igraph::as_edgelist(mst, names = TRUE)
)

setnames(edges, c("From", "To"))

edges[, `:=`(
  x = nodes$x[match(From, nodes$Node)],
  y = nodes$y[match(From, nodes$Node)],
  xend = nodes$x[match(To, nodes$Node)],
  yend = nodes$y[match(To, nodes$Node)]
)]

stopifnot(
  all(complete.cases(edges))
)

cat("Trajectory cells:", nrow(plot_data), "\n")
cat("Principal nodes:", nrow(nodes), "\n")
cat("Principal edges:", nrow(edges), "\n")

# Plot settings

state_levels <- as.character(
  sort(unique(as.integer(plot_data$State)))
)

plot_data[, State := factor(
  State,
  levels = state_levels
)]

plot_data[, EO_LO := factor(
  EO_LO,
  levels = c("EO", "LO")
)]

state_colors <- setNames(
  hue_pal()(length(state_levels)),
  state_levels
)

trajectory_theme <- theme_void(base_size = 12) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    strip.text = element_text(
      face = "bold",
      size = 12
    )
  )

xr <- range(plot_data$DDRTree1)
yr <- range(plot_data$DDRTree2)

root_plot <- plot_data[
  Pseudotime == min(Pseudotime)
][1]

# Trajectory plotting helper

trajectory_plot <- function(
    data,
    color_by,
    title,
    show_root = FALSE
) {

  p <- ggplot(
    data,
    aes(
      x = DDRTree1,
      y = DDRTree2
    )
  ) +
    geom_point(
      aes(color = .data[[color_by]]),
      size = 0.35,
      alpha = 0.8
    ) +
    geom_segment(
      data = edges,
      aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend
      ),
      inherit.aes = FALSE,
      linewidth = 0.65,
      color = "black",
      lineend = "round"
    ) +
    coord_fixed(
      xlim = xr,
      ylim = yr
    ) +
    trajectory_theme +
    labs(
      color = color_by,
      title = title
    )

  if (show_root) {

    p <- p +
      geom_point(
        data = root_plot,
        aes(
          x = DDRTree1,
          y = DDRTree2
        ),
        inherit.aes = FALSE,
        shape = 21,
        fill = "#FFD700",
        color = "black",
        size = 4,
        stroke = 0.9
      )
  }

  p
}

# Trajectory overview

setorder(plot_data, Pseudotime)

# Pseudotime

p1 <- trajectory_plot(
  plot_data,
  "Pseudotime",
  "Pseudotime",
  show_root = TRUE
) +
  scale_color_viridis_c(
    option = "plasma",
    direction = 1
  )

# State

p2 <- trajectory_plot(
  plot_data,
  "State",
  "Trajectory states"
) +
  scale_color_manual(
    values = state_colors
  )

# Normal vs malignant

p3 <- trajectory_plot(
  plot_data,
  "Malignancy",
  "Normal and malignant epithelium"
) +
  scale_color_manual(
    values = malignant_colors
  )

# EO vs LO

p4 <- trajectory_plot(
  plot_data[!is.na(EO_LO)],
  "EO_LO",
  "Early- and late-onset cancers"
) +
  scale_color_manual(
    values = group_colors
  )

p_main <- (p1 | p2) / (p3 | p4)

ggsave(
  file.path(OUT, "01_Trajectory_overview.pdf"),
  p_main,
  width = 12,
  height = 10
)

# Pseudotime by onset group

p_eo <- trajectory_plot(
  plot_data[EO_LO == "EO"],
  "Pseudotime",
  "Early-onset cancer"
) +
  scale_color_viridis_c(
    option = "plasma",
    limits = range(plot_data$Pseudotime)
  )

p_lo <- trajectory_plot(
  plot_data[EO_LO == "LO"],
  "Pseudotime",
  "Late-onset cancer"
) +
  scale_color_viridis_c(
    option = "plasma",
    limits = range(plot_data$Pseudotime)
  )

p_split_time <- p_eo | p_lo

p_split_time <- p_split_time +
  plot_layout(guides = "collect")

ggsave(
  file.path(OUT, "02_EO_LO_pseudotime_trajectory.pdf"),
  p_split_time,
  width = 11,
  height = 5
)

p_eo_state <- trajectory_plot(
  plot_data[EO_LO == "EO"],
  "State",
  "Early-onset cancer"
) +
  scale_color_manual(
    values = state_colors,
    limits = state_levels,
    drop = FALSE
  )

p_lo_state <- trajectory_plot(
  plot_data[EO_LO == "LO"],
  "State",
  "Late-onset cancer"
) +
  scale_color_manual(
    values = state_colors,
    limits = state_levels,
    drop = FALSE
  )

p_split_state <- (p_eo_state | p_lo_state) +
  plot_layout(guides = "collect")

ggsave(
  file.path(OUT, "03_EO_LO_state_trajectory.pdf"),
  p_split_state,
  width = 11,
  height = 5
)

# States by onset group

p_density <- ggplot(
  plot_data[!is.na(EO_LO)],
  aes(
    x = Pseudotime,
    color = EO_LO,
    fill = EO_LO
  )
) +
  geom_density(
    alpha = 0.25,
    linewidth = 0.9,
    adjust = 1
  ) +
  scale_color_manual(values = group_colors) +
  scale_fill_manual(values = group_colors) +
  theme_classic(base_size = 12) +
  labs(
    x = "Pseudotime",
    y = "Density",
    color = NULL,
    fill = NULL,
    title = "Pseudotime distribution"
  )

p_density_split <- p_density +
  facet_wrap(
    ~Malignancy,
    nrow = 1
  )

ggsave(
  file.path(OUT, "04_EO_LO_pseudotime_density.pdf"),
  p_density_split,
  width = 9,
  height = 4
)

# Pseudotime density

state_malignancy <- plot_data[
  Malignancy %in% c("normal epithelium", "malignant"),
  .(N = .N),
  by = .(State, Malignancy)
]

state_malignancy[, Proportion :=
                   N / sum(N),
                 by = State
]

print(state_malignancy)

p_state_malignancy <- ggplot(
  state_malignancy,
  aes(
    x = State,
    y = Proportion,
    fill = Malignancy
  )
) +
  geom_col(
    width = 0.7,
    color = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(values = malignant_colors) +
  scale_y_continuous(labels = percent) +
  theme_classic(base_size = 12) +
  labs(
    x = "Trajectory state",
    y = "Cell proportion",
    fill = NULL,
    title = "Normal and malignant composition"
  )

ggsave(
  file.path(OUT, "05_State_malignancy_composition.pdf"),
  p_state_malignancy,
  width = 7,
  height = 4
)

# Overall state composition by onset group

state_prop <- plot_data[
  !is.na(EO_LO),
  .(N = .N),
  by = .(EO_LO, State)
]

state_prop[, Proportion :=
             N / sum(N),
           by = EO_LO
]

print(state_prop)

p_state_bar <- ggplot(
  state_prop,
  aes(
    x = EO_LO,
    y = Proportion,
    fill = State
  )
) +
  geom_col(
    width = 0.6,
    color = "white",
    linewidth = 0.25
  ) +
  scale_fill_manual(values = state_colors) +
  scale_y_continuous(labels = percent) +
  theme_classic(base_size = 12) +
  labs(
    x = NULL,
    y = "Cell proportion",
    fill = "State",
    title = "Trajectory state composition"
  )

p_state_dodge <- ggplot(
  state_prop,
  aes(
    x = State,
    y = Proportion,
    fill = EO_LO
  )
) +
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(labels = percent) +
  theme_classic(base_size = 12) +
  labs(
    x = "Trajectory state",
    y = "Cell proportion",
    fill = NULL
  )

ggsave(
  file.path(OUT, "06_EO_LO_state_composition.pdf"),
  p_state_bar | p_state_dodge,
  width = 10,
  height = 4
)

# Sample-level state proportions including zero counts

stat_data <- plot_data[
  !is.na(EO_LO) &
    !is.na(Sample) &
    Sample != "" &
    Malignancy %in% c("normal epithelium", "malignant")
]

sample_check <- stat_data[, .(
  N_group = uniqueN(EO_LO)
), by = Sample]

stopifnot(
  all(sample_check$N_group == 1)
)

get_sample_prop <- function(d) {

  sample_info <- unique(
    d[, .(Sample, EO_LO)]
  )

  all_combinations <- sample_info[
    ,
    .(State = state_levels),
    by = .(Sample, EO_LO)
  ]

  counts <- d[, .(
    N = .N
  ), by = .(Sample, EO_LO, State)]

  counts[, State := as.character(State)]

  ans <- merge(
    all_combinations,
    counts,
    by = c("Sample", "EO_LO", "State"),
    all.x = TRUE
  )

  ans[is.na(N), N := 0L]

  ans[, Total := sum(N), by = .(Sample, EO_LO)]

  ans[, Proportion := N / Total]

  ans[, State := factor(
    State,
    levels = state_levels
  )]

  ans
}

sample_prop <- get_sample_prop(stat_data)

cat("\nNumber of samples per group:\n")

print(
  unique(sample_prop[, .(Sample, EO_LO)])[
    , .N, by = EO_LO
  ]
)

# Two-sided Wilcoxon rank-sum tests

safe_wilcox <- function(x, y) {

  if (
    length(x) < 2 ||
    length(y) < 2 ||
    length(unique(c(x, y))) < 2
  ) {
    return(NA_real_)
  }

  wilcox.test(
    x,
    y,
    exact = FALSE
  )$p.value
}

get_state_statistics <- function(d) {

  ans <- d[, {

    eo <- Proportion[EO_LO == "EO"]

    lo <- Proportion[EO_LO == "LO"]

    .(
      N_EO = length(eo),
      N_LO = length(lo),
      Mean_EO = mean(eo),
      Mean_LO = mean(lo),
      Median_EO = median(eo),
      Median_LO = median(lo),
      Difference = mean(eo) - mean(lo),
      P = safe_wilcox(eo, lo)
    )

  }, by = State]

  ans[, FDR := p.adjust(P, method = "BH")]

  ans[, Label := fifelse(
    is.na(FDR),
    "NA",
    fifelse(
      FDR < 0.001, "***",
      fifelse(
        FDR < 0.01, "**",
        fifelse(FDR < 0.05, "*", "ns")
      )
    )
  )]

  ans
}

state_statistics <- get_state_statistics(
  sample_prop
)

print(state_statistics[order(P)])

# State proportions across all epithelial cells

plot_state_box <- function(d, statistics, title) {

  annotation <- merge(
    statistics,
    d[, .(
      y = max(Proportion) + 0.06
    ), by = State],
    by = "State"
  )

  ggplot(
    d,
    aes(
      x = EO_LO,
      y = Proportion,
      fill = EO_LO
    )
  ) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA,
      alpha = 0.8,
      linewidth = 0.4
    ) +
    geom_jitter(
      aes(color = EO_LO),
      width = 0.13,
      size = 0.6,
      alpha = 0.35,
      show.legend = FALSE
    ) +
    geom_text(
      data = annotation,
      aes(
        x = 1.5,
        y = y,
        label = Label
      ),
      inherit.aes = FALSE,
      size = 4
    ) +
    facet_wrap(
      ~State,
      ncol = 4,
      labeller = label_both
    ) +
    scale_fill_manual(values = group_colors) +
    scale_color_manual(values = group_colors) +
    scale_y_continuous(labels = percent) +
    coord_cartesian(ylim = c(0, 1.10)) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      strip.background = element_rect(
        fill = "#F0F0F0",
        color = NA
      ),
      strip.text = element_text(face = "bold")
    ) +
    labs(
      x = NULL,
      y = "Fraction per sample",
      title = title
    )
}

p_sample_state <- plot_state_box(
  sample_prop,
  state_statistics,
  "State abundance across samples"
)

ggsave(
  file.path(OUT, "07_Sample_level_state_comparison.pdf"),
  p_sample_state,
  width = 12,
  height = max(
    5,
    ceiling(length(state_levels) / 4) * 3
  )
)

# State proportions among malignant cells

malignant_data <- stat_data[
  Malignancy == "malignant"
]

stopifnot(nrow(malignant_data) > 0)

malignant_sample_prop <- get_sample_prop(
  malignant_data
)

malignant_state_statistics <- get_state_statistics(
  malignant_sample_prop
)

print(
  malignant_state_statistics[order(P)]
)

p_malignant_state <- plot_state_box(
  malignant_sample_prop,
  malignant_state_statistics,
  "Malignant epithelial state abundance"
)

ggsave(
  file.path(OUT, "08_Malignant_state_comparison.pdf"),
  p_malignant_state,
  width = 12,
  height = max(
    5,
    ceiling(length(state_levels) / 4) * 3
  )
)

# Direction of state differences
# EO - LO

p_diff <- ggplot(
  malignant_state_statistics,
  aes(
    x = reorder(State, Difference),
    y = Difference,
    fill = Difference > 0
  )
) +
  geom_col(width = 0.7) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_text(
    aes(
      label = Label,
      hjust = ifelse(Difference > 0, -0.3, 1.3)
    ),
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "TRUE" = group_colors["EO"],
      "FALSE" = group_colors["LO"]
    ),
    guide = "none"
  ) +
  scale_y_continuous(
    labels = percent,
    expand = expansion(mult = c(0.2, 0.2))
  ) +
  coord_flip() +
  theme_classic(base_size = 12) +
  labs(
    x = "Trajectory state",
    y = "Mean proportion difference (EO - LO)",
    title = "Malignant epithelial state enrichment"
  )

ggsave(
  file.path(OUT, "09_Malignant_state_enrichment.pdf"),
  p_diff,
  width = 7,
  height = 5
)

# Sample median pseudotime by malignancy

sample_pseudotime <- stat_data[, .(
  N_cells = .N,
  Mean_pseudotime = mean(Pseudotime),
  Median_pseudotime = median(Pseudotime)
), by = .(Sample, EO_LO, Malignancy)]

pseudotime_statistics <- sample_pseudotime[, .(

  N_EO = sum(EO_LO == "EO"),

  N_LO = sum(EO_LO == "LO"),

  Median_EO = median(
    Median_pseudotime[EO_LO == "EO"]
  ),

  Median_LO = median(
    Median_pseudotime[EO_LO == "LO"]
  ),

  P = safe_wilcox(
    Median_pseudotime[EO_LO == "EO"],
    Median_pseudotime[EO_LO == "LO"]
  )

), by = Malignancy]

pseudotime_statistics[, FDR :=
                        p.adjust(P, method = "BH")
]

print(pseudotime_statistics)

pseudo_annotation <- merge(
  pseudotime_statistics,
  sample_pseudotime[, .(
    y = max(Median_pseudotime) +
      diff(range(plot_data$Pseudotime)) * 0.05
  ), by = Malignancy],
  by = "Malignancy"
)

pseudo_annotation[, Label :=
                    paste0("P = ", format.pval(P, digits = 2))
]

p_sample_time <- ggplot(
  sample_pseudotime,
  aes(
    x = EO_LO,
    y = Median_pseudotime,
    fill = EO_LO
  )
) +
  geom_boxplot(
    width = 0.55,
    outlier.shape = NA,
    alpha = 0.8
  ) +
  geom_jitter(
    aes(color = EO_LO),
    width = 0.13,
    size = 0.8,
    alpha = 0.45
  ) +
  geom_text(
    data = pseudo_annotation,
    aes(
      x = 1.5,
      y = y,
      label = Label
    ),
    inherit.aes = FALSE,
    size = 3.5
  ) +
  facet_wrap(~Malignancy) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none") +
  labs(
    x = NULL,
    y = "Median pseudotime per sample",
    title = "Sample-level pseudotime comparison"
  )

ggsave(
  file.path(OUT, "10_Sample_level_pseudotime.pdf"),
  p_sample_time,
  width = 8,
  height = 4.5
)

# Summary panels

p_final <- (p1 | p2 | p3) /
  (p_density | p_state_bar | p_diff)

ggsave(
  file.path(OUT, "11_Main_figure_summary.pdf"),
  p_final,
  width = 16,
  height = 10
)

ggsave(
  file.path(OUT, "00_Root_selection.pdf"),
  p_root,
  width = 7,
  height = 5
)

# Save results

monocle_results <- list(
  Root_state = root_state,
  Root_selection = root_summary,
  Cell_metadata = plot_data,
  Trajectory_nodes = nodes,
  Trajectory_edges = edges,
  State_proportion = state_prop,
  Sample_state_proportion = sample_prop,
  State_statistics = state_statistics,
  Malignant_state_proportion = malignant_sample_prop,
  Malignant_state_statistics = malignant_state_statistics,
  Sample_pseudotime = sample_pseudotime,
  Pseudotime_statistics = pseudotime_statistics
)

saveRDS(
  monocle_results,
  file.path(OUT, "Monocle2_analysis_results.rds")
)

cat("\nSelected initial root state:", root_state, "\n")

cat("\nAll epithelial cells:\n")
print(state_statistics[order(P)])

cat("\nMalignant epithelial cells only:\n")
print(malignant_state_statistics[order(P)])

cat("\nPseudotime statistics:\n")
print(pseudotime_statistics)

cat("\nResults saved in:", normalizePath(OUT), "\n")

gc()
