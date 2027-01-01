#!/usr/bin/env Rscript
# Differential endothelial communication in pooled EO and LO networks.
# Rscript CellChat_endothelium_EO_LO.R [merged.rds] [output_directory]
# Optional replication from an annotated Seurat object:
# Rscript CellChat_endothelium_EO_LO.R annotated.rds results --infer
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else "cellchat_merged_EO_vs_LO_50k_very_specific.rds"
out <- if (length(args) >= 2L) args[2] else "CellChat_endothelium_results"
infer <- length(args) == 3L && args[3] == "--infer"
if (length(args) > 2L && !infer) stop("Unexpected arguments. See usage in the script header.")
suppressPackageStartupMessages(library(CellChat))
if (!file.exists(input)) stop("Input not found: ", input)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
groups <- c("EO", "LO")
min_cells <- 10L
write_table <- function(x, file) write.csv(x, file.path(out, file), row.names = FALSE, na = "NA")

# Estimate networks with all eligible subtypes before restricting the output.
infer_networks <- function(obj) {
  suppressPackageStartupMessages(library(Seurat))
  stopifnot(inherits(obj, "Seurat"), all(c("new_celltype", "EOcancer") %in% names(obj[[]])))
  DefaultAssay(obj) <- "RNA"
  md <- obj[[]]
  valid <- !is.na(md$new_celltype) & nzchar(trimws(as.character(md$new_celltype)))
  set.seed(123)
  chosen <- setNames(lapply(groups, function(g) {
    ids <- rownames(md)[valid & md$EOcancer %in% g]
    if (!length(ids)) stop("No eligible cells in ", g)
    sample(ids, min(length(ids), 50000L), replace = FALSE)
  }), groups)
  options(future.globals.maxSize = 10 * 1024^3)
  lapply(chosen, function(ids) {
    x <- subset(obj, cells = ids)
    if (inherits(x[["RNA"]], "Assay5") && any(grepl("^data[.]", Layers(x[["RNA"]]))))
      x <- JoinLayers(x, assay = "RNA")
    if (!"data" %in% Layers(x[["RNA"]])) stop("Supply log-normalised RNA data.")
    mat <- GetAssayData(x, assay = "RNA", layer = "data")
    stopifnot(setequal(colnames(mat), ids), !anyDuplicated(colnames(mat)))
    meta <- data.frame(new_celltype = factor(as.character(md[colnames(mat), "new_celltype"])),
                       row.names = colnames(mat))
    cc <- createCellChat(object = mat, meta = meta, group.by = "new_celltype")
    cc@DB <- CellChatDB.human
    cc <- subsetData(cc)
    cc <- identifyOverExpressedGenes(cc)
    cc <- identifyOverExpressedInteractions(cc)
    cc <- computeCommunProb(cc, raw.use = TRUE)
    cc <- filterCommunication(cc, min.cells = min_cells)
    cc <- computeCommunProbPathway(cc)
    cc <- aggregateNet(cc)
    list(net = cc@net, sizes = table(cc@idents))
  })
}

x <- readRDS(input)
if (infer) {
  networks <- infer_networks(x)
} else {
  if (!inherits(x, "CellChat") || !all(groups %in% names(x@net)) ||
      !all(groups %in% names(x@idents)))
    stop("Expected a merged CellChat object with named EO and LO networks and identities.")
  networks <- setNames(lapply(groups, function(g)
    list(net = x@net[[g]], sizes = table(x@idents[[g]]))), groups)
}
rm(x)
labels <- sort(unique(unlist(lapply(networks, function(z) names(z$sizes)))))
endo <- labels[endsWith(labels, "_endothelium")]
other <- setdiff(labels, endo)
if (!length(endo) || !length(other)) stop("Check endothelial labels ending in _endothelium.")
sizes <- data.frame(subtype = labels)
for (g in groups) {
  n <- networks[[g]]$sizes
  sizes[[g]] <- as.integer(n[match(labels, names(n))])
  sizes[[g]][is.na(sizes[[g]])] <- 0L
}
write_table(sizes, "subtype_cell_counts.csv")

# Keep only cross-lineage pairs, in both directions. No endothelial self-edges.
cross_pairs <- function(from, to, direction) {
  d <- expand.grid(source = from, target = to, stringsAsFactors = FALSE,
                   KEEP.OUT.ATTRS = FALSE)
  d$direction <- direction
  d
}
pairs <- rbind(cross_pairs(endo, other, "outgoing"), cross_pairs(other, endo, "incoming"))
index_pairs <- function(mat) {
  cbind(match(pairs$source, dimnames(mat)[[1]]), match(pairs$target, dimnames(mat)[[2]]))
}
for (g in groups) {
  z <- networks[[g]]$net
  n <- setNames(sizes[[g]], labels)
  if (!is.matrix(z$count) || !is.matrix(z$weight)) stop("Missing aggregate networks in ", g)
  eligible <- n[pairs$source] >= min_cells & n[pairs$target] >= min_cells
  for (metric in c("count", "weight")) {
    ij <- index_pairs(z[[metric]])
    if (anyNA(ij[eligible, , drop = FALSE])) stop("Network labels do not match cell identities.")
    values <- z[[metric]][ij]
    values[!eligible] <- NA_real_
    pairs[[paste0(metric, "_", g)]] <- values
  }
}
pairs$delta_count <- pairs$count_EO - pairs$count_LO
pairs$delta_weight <- pairs$weight_EO - pairs$weight_LO
pairs$comparable <- is.finite(pairs$delta_count) & is.finite(pairs$delta_weight)
write_table(pairs, "endothelial_interactions_EO_minus_LO.csv")
if (!any(pairs$comparable)) stop("No pairs with sufficient cells in both groups.")

# Resolve aggregate edges into ligand-receptor contributions. Probabilities for
# pairs absent from one group's inferred network are left missing in that group.
details <- function(g) {
  net <- networks[[g]]$net
  p <- net$prob
  q <- net$pval
  stopifnot(length(dim(p)) == 3L, identical(dim(p), dim(q)),
            identical(dimnames(p), dimnames(q)), !is.null(dimnames(p)[[3]]))
  ij <- index_pairs(p)
  n <- setNames(sizes[[g]], labels)
  keep <- which(n[pairs$source] >= min_cells & n[pairs$target] >= min_cells)
  if (anyNA(ij[keep, , drop = FALSE])) stop("Missing probability array labels.")
  rows <- lapply(keep, function(i) {
    prob <- p[ij[i,1], ij[i,2], ]
    pval <- q[ij[i,1], ij[i,2], ]
    use <- which(is.finite(prob) & is.finite(pval))
    if (!length(use)) return(NULL)
    data.frame(source = pairs$source[i], target = pairs$target[i],
               interaction = dimnames(p)[[3]][use], prob = unname(prob[use]),
               p_within = unname(pval[use]))
  })
  if (!length(rows) || all(vapply(rows, is.null, logical(1))))
    return(data.frame(source=character(), target=character(), interaction=character(),
                      prob=numeric(), p_within=numeric()))
  do.call(rbind, rows)
}
lr <- merge(details("EO"), details("LO"), by=c("source","target","interaction"),
            all=TRUE, suffixes=c("_EO","_LO"))
active <- function(p, q) is.finite(p) & p > 0 & is.finite(q) & q < 0.05
lr <- lr[active(lr$prob_EO, lr$p_within_EO) | active(lr$prob_LO, lr$p_within_LO), , drop=FALSE]
lr$direction <- ifelse(lr$source %in% endo, "outgoing", "incoming")
lr$delta_prob <- lr$prob_EO - lr$prob_LO
write_table(lr, "endothelial_ligand_receptor_EO_minus_LO.csv")
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
message("Comparable directional pairs: ", sum(pairs$comparable), " of ", nrow(pairs))
