#!/usr/bin/env Rscript
# Usage: Rscript monocle2_CD8T.R INPUT.rds OUTPUT_DIR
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
CD8 <- readRDS(args[1])
stopifnot(inherits(CD8, "Seurat"), "RNA" %in% SeuratObject::Assays(CD8))

# Random subsampling across the full CD8 T-cell object.
set.seed(1234)
n_cells <- 40000L
root_label <- "IL7R+ naive/memory"
if (ncol(CD8) < n_cells) stop("The original design requires 40,000 CD8 T cells.")
stopifnot("celltype" %in% names(CD8[[]]))
cells <- sample(colnames(CD8), n_cells, replace = FALSE)
obj <- subset(CD8, cells = cells)
rm(CD8)
DefaultAssay(obj) <- "RNA"
obj <- FindVariableFeatures(obj, assay = "RNA", selection.method = "vst", nfeatures = 2000)
genes <- VariableFeatures(obj)
if (length(Layers(obj[["RNA"]], search = "^counts($|[.])")) > 1L) {
  obj <- JoinLayers(obj, assay = "RNA", layers = "counts", new = "counts")
}
x <- GetAssayData(obj, assay = "RNA", layer = "counts")
stopifnot(length(genes) == 2000L, all(genes %in% rownames(x)), setequal(colnames(x), cells))
x <- as(x[genes, , drop = FALSE], "dgCMatrix")
md <- obj[[]][colnames(x), , drop = FALSE]
stopifnot(identical(rownames(md), colnames(x)), all(is.finite(x@x)), all(x@x >= 0))
if (!any(md$celltype %in% root_label)) stop("Expected celltype label: ", root_label)
if (any(Matrix::colSums(x) == 0)) stop("Zero HVG library size detected. Check RNA counts.")
fd <- data.frame(gene_short_name = genes, row.names = genes)
cds <- newCellDataSet(x, phenoData = new("AnnotatedDataFrame", data = md),
                      featureData = new("AnnotatedDataFrame", data = fd),
                      expressionFamily = VGAM::negbinomial.size())
cds <- estimateSizeFactors(cds)
cds <- setOrderingFilter(cds, genes)
cds <- reduceDimension(cds, max_components = 2, reduction_method = "DDRTree")
cds <- orderCells(cds)

# Choose the state with the largest absolute number of labelled cells.
initial <- pData(cds)
tab <- table(initial$State[initial$celltype %in% root_label])
stopifnot(sum(tab) > 0)
root <- as.integer(names(tab)[which.max(tab)])
cds <- orderCells(cds, root_state = root)
saveRDS(cds, file.path(OUT, "CD8T_rooted.rds"))
saveRDS(list(initial_root = root, initial_counts = tab, genes = genes,
             sampled_cells = cells, seed = 1234L), file.path(OUT, "CD8T_inputs.rds"))

# Plot the embedding directly to avoid deprecated dplyr verbs in Monocle 2.
xy <- t(reducedDimS(cds))
if (is.null(rownames(xy))) rownames(xy) <- colnames(cds)
stopifnot(setequal(rownames(xy), colnames(cds)))
d <- data.frame(x = xy[,1], y = xy[,2],
                pData(cds)[rownames(xy), c("celltype", "Pseudotime", "State")])
d$State <- factor(d$State)
stopifnot(all(is.finite(d$Pseudotime)))
nodes <- t(reducedDimK(cds))
graph <- cds@minSpanningTree
if (is.null(rownames(nodes))) rownames(nodes) <- igraph::V(graph)$name
ed <- igraph::as_edgelist(graph, names = TRUE)
stopifnot(all(ed %in% rownames(nodes)))
lines_df <- data.frame(x = nodes[ed[,1],1], y = nodes[ed[,1],2],
                       xend = nodes[ed[,2],1], yend = nodes[ed[,2],2])
trajectory <- function(field, title) {
  ggplot(d, aes(x, y)) +
    geom_point(aes(colour = .data[[field]]), size = 0.3, alpha = 0.75) +
    geom_segment(data = lines_df, aes(xend = xend, yend = yend), linewidth = 0.35) +
    labs(title = title, x = "DDRTree 1", y = "DDRTree 2", colour = NULL) +
    coord_equal() + theme_classic(base_size = 12) + theme(legend.position = "bottom")
}
a <- trajectory("celltype", "CD8 T-cell subsets") +
  guides(colour = guide_legend(ncol = 2, override.aes = list(size = 2)))
b <- trajectory("Pseudotime", "Pseudotime") + scale_colour_viridis_c()
c_state <- trajectory("State", "State")
box <- ggplot(d, aes(celltype, Pseudotime, fill = celltype)) +
  geom_boxplot(outlier.size = 0.2, show.legend = FALSE) + coord_flip() +
  labs(x = NULL) + theme_classic()
pdf(file.path(OUT, "CD8T_trajectory.pdf"), width = 16, height = 10, useDingbats = FALSE)
print((a | b) / (c_state | box))
print(a + facet_wrap(~celltype) + theme(legend.position = "none"))
dev.off()
