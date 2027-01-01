#!/usr/bin/env Rscript
# Run from a directory containing the three RDS files, or edit these settings.
cell_file <- "20w cell subset.rds"
prior_dir <- "."
out <- "NicheNet_TAM_receivers"
broad_col <- "celltype"
fine_col <- "subtype"  # Fine myeloid annotations aligned by cell barcode.
receivers <- c(TREM2 = "TREM2+ TAM", C1QC = "C1QC+ TAM")
# Explicit allow-list. Check these labels against your atlas before running.
sender_types <- c("CD4+ T", "CD8+ T", "T/NK cell", "NK-T", "ydT",
                  "proliferating T", "B/plasma cells", "endothelium", "stromal", "mast")
pct <- 0.10
metric <- "aupr_corrected" # Set to "aupr" for uncorrected AUPR.
top_n <- 10L
suppressPackageStartupMessages({
  library(Seurat)
  library(nichenetr)
  library(ggplot2)
  library(patchwork)
})
set.seed(123)
markers <- list(
  TREM2 = c("A2M","SLCO2B1","GPNMB","PLTP","TREM2","DAB2","PLD3","LGMN","MSR1","LIPA",
            "NPL","AKR1B1","TSPAN4","C1QC","FUCA1","C3AR1","CPM","DNASE2","APOE","SLC40A1"),
  C1QC = c("C1QC","A2M","C1QB","C1QA","SLCO2B1","C3","SLC40A1","TREM2","APOE","DAB2",
           "MSR1","FCGR3A","AKR1B1","CSF1R","LTC4S","PLTP","C3AR1","LPAR6","APOC1","ADAP2")
)
stopifnot(metric %in% c("aupr_corrected","aupr"), !anyDuplicated(receivers),
          identical(names(markers), names(receivers)), all(lengths(markers)==20L))
obj <- readRDS(cell_file)
DefaultAssay(obj) <- "RNA"
md <- obj[[]]
if (!all(c(broad_col, fine_col) %in% names(md)))
  stop("Set broad_col and fine_col to existing columns. Available: ", paste(names(md), collapse=", "))
broad <- as.character(md[[broad_col]])
fine <- as.character(md[[fine_col]])
group <- rep("excluded", nrow(md))
group[broad %in% sender_types] <- "sender"
for (s in names(receivers)) {
  hit <- fine %in% receivers[[s]]
  if (!any(hit)) stop("Missing receiver label: ", receivers[[s]], ". Check fine_col and receivers.")
  if (any(group[hit] == "sender")) stop("Sender and receiver annotations overlap.")
  group[hit] <- s
}
if (!any(group=="sender")) stop("No eligible senders. Check sender_types.")
audit <- as.data.frame(table(broad = broad, group = group, useNA = "ifany"))
audit <- audit[audit$Freq > 0, ]
print(audit)
message("Check excluded broad labels: ", paste(unique(broad[group=="excluded"]), collapse=", "))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
save_csv <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names=FALSE)
save_csv(audit, "cell_groups")
writeLines(capture.output(sessionInfo()), file.path(out,"sessionInfo.txt"))
names(group) <- rownames(md)
obj <- subset(obj, cells=names(group)[group!="excluded"])
if (inherits(obj[["RNA"]], "Assay5") &&
    any(grepl("^(counts|data)[.]", SeuratObject::Layers(obj[["RNA"]]))))
  obj <- JoinLayers(obj, assay="RNA")
if (!"data" %in% SeuratObject::Layers(obj[["RNA"]]))
  obj <- NormalizeData(obj, assay="RNA", verbose=FALSE)
stopifnot(setequal(colnames(obj), colnames(SeuratObject::LayerData(obj, assay="RNA", layer="data"))))
Idents(obj) <- group[colnames(obj)]
lt <- readRDS(file.path(prior_dir, "ligand_target_matrix.rds"))
lr <- as.data.frame(readRDS(file.path(prior_dir, "lr_network.rds")))
stopifnot(all(c("from","to") %in% names(lr)), !is.null(rownames(lt)), !is.null(colnames(lt)))
lr <- unique(data.frame(ligand=as.character(lr$from), receptor=as.character(lr$to)))
expressed <- function(g) unique(as.character(nichenetr::get_expressed_genes(g, obj, pct=pct)))
sender_genes <- expressed("sender")
run_receiver <- function(s) {
  bg <- expressed(s)
  genes <- markers[[s]]
  target <- intersect(genes, intersect(bg, rownames(lt)))
  save_csv(data.frame(gene=genes, expressed=genes %in% bg, in_model=genes %in% rownames(lt),
                      used=genes %in% target), paste0(s,"_targets"))
  if (!length(target) || length(target)>=length(intersect(bg,rownames(lt))))
    stop("Insufficient target or background coverage for ", s)
  pairs <- lr[lr$ligand %in% intersect(sender_genes,colnames(lt)) & lr$receptor %in% bg, ,drop=FALSE]
  if (!nrow(pairs)) stop("No ligand-receptor pairs for ", s)
  save_csv(pairs, paste0(s,"_pairs"))
  scores <- as.data.frame(nichenetr::predict_ligand_activities(
    geneset=target, background_expressed_genes=bg, ligand_target_matrix=lt,
    potential_ligands=unique(pairs$ligand)))
  if (!metric %in% names(scores)) stop("Missing ligand activity metric: ",metric)
  scores <- scores[order(-scores[[metric]],scores$test_ligand,na.last=TRUE),,drop=FALSE]
  save_csv(scores, paste0(s,"_activities"))
  keep <- is.finite(scores[[metric]]) & scores$test_ligand %in% pairs$ligand & !duplicated(scores$test_ligand)
  top <- head(scores[keep,,drop=FALSE], top_n)
  if (!nrow(top)) stop("No valid scores for ",s)
  ids <- as.character(top$test_ligand)
  a <- data.frame(ligand=factor(ids,levels=ids),score=top[[metric]])
  d <- expand.grid(gene=target,ligand=ids,stringsAsFactors=FALSE)
  d$value <- as.vector(as.matrix(lt[target,ids,drop=FALSE]))
  d$gene <- factor(d$gene, levels=target)
  d$ligand <- factor(d$ligand, levels=ids)
  save_csv(d,paste0(s,"_regulatory_potential"))
  list(a=a,d=d)
}
res <- lapply(names(receivers), run_receiver)
names(res) <- names(receivers)
limits <- function(v) range(c(0,v),finite=TRUE)
al <- limits(unlist(lapply(res,function(z) z$a$score)))
dl <- limits(unlist(lapply(res,function(z) z$d$value)))
activity_title <- if (metric=="aupr_corrected") "Corrected AUPR" else "AUPR"
panel <- function(s) {
  z <- res[[s]]
  base <- theme_minimal(base_size=11) + theme(panel.grid=element_blank(),axis.title=element_blank(),
    axis.text=element_text(colour="#253547"),axis.text.x.top=element_text(angle=90,hjust=0,vjust=.5))
  a <- ggplot(z$a,aes(x="Activity",y=ligand,fill=score)) + geom_tile(colour="white") +
    scale_x_discrete(position="top") + scale_fill_gradient(low="#F5F7FA",high="#0072B5",
    limits=al,name=activity_title) + base
  b <- ggplot(z$d,aes(gene,ligand,fill=value)) + geom_tile(colour="white") +
    scale_x_discrete(position="top") + scale_fill_gradient(low="#F5F7FA",high="#0072B5",
    limits=dl,name="Regulatory potential") + ggtitle(receivers[[s]]) + base + theme(axis.text.y=element_blank())
  wrap_plots(a,b,widths=c(1.4,20))
}
fig <- wrap_plots(list(panel("TREM2"), panel("C1QC")), ncol=1, guides="collect")
fig <- fig & theme(legend.position="bottom")
ggsave(file.path(out,"NicheNet_TAM_receivers.pdf"),fig,width=10,height=9,useDingbats=FALSE)
