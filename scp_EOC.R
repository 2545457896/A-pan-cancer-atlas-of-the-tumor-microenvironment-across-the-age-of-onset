##scpagwas
library(scPagwas)
library(scCustomize)
library(scPagwas)
library(data.table)
library(scPagwas)
library(Seurat)
library(SeuratObject)
library(Matrix)
library(data.table)
library(dplyr)
library(irlba)
library(bigreadr)
library(ggplot2)
setwd("/mnt/DATA/home/zqy1234560915/泛癌早癌/MR")
GWAS2 <- fread("EOC_hg19.tsv")
setwd("/mnt/DATA/home/zqy1234560915/泛癌早癌")
sc_obj <- readRDS("1OWcells.rds")
sc_obj$EOC <- ifelse(is.na(sc_obj$EOC),"LO-methothelioma",sc_obj$EOC)
sc_obj$EOcancer <- substr(sc_obj$EOC, 1, 2)
sc_obj$cancertype <- gsub("^(EO|LO)|-", "", sc_obj$EOC)
sc_obj$age <- ifelse(is.na(sc_obj$age),69,sc_obj$age)


##重新修改scPagwas_main2函数，这个函数能跑，ident是什么，celltype就是什么

scPagwas_main2 <- function(Pagwas = NULL,
                           gwas_data = NULL,
                           output.prefix = "Test",
                           output.dirs = "scPagwastest_output",
                           block_annotation = NULL, # 【已修改】防止递归报错
                           Single_data = NULL,
                           assay = "RNA",
                           Pathway_list = Genes_by_pathway_kegg,
                           chrom_ld = chrom_ld,
                           run_split=FALSE,
                           n.cores=1,
                           marg = 10000,
                           maf_filter = 0.01,
                           min_clustercells = 10,
                           min.pathway.size = 5,
                           max.pathway.size = 300,
                           iters_celltype = 200,
                           iters_singlecell = 100,
                           n_topgenes = 1000,
                           singlecell = TRUE,
                           celltype = TRUE,
                           seurat_return = TRUE,
                           remove_outlier = TRUE) {
  
  # 1. 目录初始化
  if (!dir.exists(output.dirs)) dir.create(output.dirs)
  if (dir.exists(paste0("./", output.dirs, "/temp"))) {
    temp_folder_path <- paste0("./", output.dirs, "/temp")
    files_to_remove <- list.files(temp_folder_path)
    invisible(file.remove(file.path(temp_folder_path, files_to_remove)))
    cat("bk files has been deleted\n")
  }
  
  Sys.setenv(R_LOCAL_CACHE = paste0("./", output.dirs, "/scPagwas_cache"))
  
  # 2. 类型检查 (使用 inherits)
  if (is.null(Pagwas)) {
    Pagwas <- list()
  } else if (inherits(Pagwas, "Seurat") & is.null(Single_data)) {
    Single_data <- Pagwas
    Pagwas <- list()
    Pagwas <- Single_data@misc
    if ("scPagwasPaPca" %in% Seurat::Assays(Single_data)) {
      Pagwas$pca_scCell_mat <- Seurat::GetAssayData(Single_data, assay = "scPagwasPaPca")
    }
    if (assay %in% Seurat::Assays(Single_data)) {
      Pagwas$data_mat <- Seurat::GetAssayData(Single_data, assay = assay)
    } else {
      stop("Error: assay is not in Pagwas!")
    }
    # SOAR 已禁用
    Pagwas$rawPathway_list <- Pathway_list
  } else if (inherits(Pagwas, "list") & !is.null(Single_data)) {
    Pagwas$rawPathway_list <- Pathway_list
  }
  
  # 3. 运行流程 (核心步骤)
  # 第1步：输入单细胞
  if (inherits(Single_data, "character")) {
    Single_data <- readRDS(Single_data)
  }
  
  if(!("data_mat" %in% names(Pagwas))){
    message("** Start to filter single cell data!")
    Pagwas <- Single_data_input(
      Pagwas = Pagwas, assay = assay, Single_data = Single_data,
      Pathway_list = Pathway_list, min_clustercells = min_clustercells
    )
  }
  
  if(!run_split) {
    Single_data <- Single_data[, colnames(Pagwas$data_mat)]
    # 此处 SOAR 已禁用，保证 Single_data 永远是对象
  }
  
  # 第2步：PCA Score
  if (!("pca_cell_df" %in% names(Pagwas))) {
    Pagwas <- Pathway_pcascore_run(
      Pagwas = Pagwas, Pathway_list = Pathway_list,
      min.pathway.size = min.pathway.size, max.pathway.size = max.pathway.size
    )
  }
  
  # 第3步：GWAS Input
  if (!is.null(gwas_data)) {
    if (inherits(gwas_data, "character")) {
      gwas_data <- bigreadr::fread2(gwas_data)
    } else if (inherits(gwas_data, "data.frame")) {
      gwas_data$se <- as.numeric(gwas_data$se); gwas_data$beta <- as.numeric(gwas_data$beta)
    }
    Pagwas <- GWAS_summary_input(Pagwas = Pagwas, gwas_data = gwas_data, maf_filter = maf_filter)
  }
  
  # 第4步 & 第5步：SnpToGene & Annotation
  if (!is.null(block_annotation)) {
    Pagwas$snp_gene_df <- SnpToGene(gwas_data = Pagwas$gwas_data, block_annotation = block_annotation, marg = marg)
    Pagwas <- Pathway_annotation_input(Pagwas = Pagwas, block_annotation = block_annotation)
  } else {
    stop("Error: block_annotation must be provided!")
  }
  
  # 第6步 & 第8步：LD Link & Score
  Pagwas <- Link_pathway_blocks_gwas(Pagwas = Pagwas, chrom_ld = chrom_ld, singlecell = singlecell,
                                     celltype = celltype, backingpath=paste0("./", output.dirs, "/temp"), n.cores=n.cores)
  Pagwas <- scPagwas_perform_score(Pagwas = Pagwas, remove_outlier = remove_outlier)
  
  # 第9步：PCC & AddModuleScore (关键点)
  if(!run_split){
    Pagwas <- scGet_PCC2(Pagwas=Pagwas)
    
    # 此时 Single_data 依然是 Seurat 对象，AddModuleScore 不会报错
    Single_data <- Seurat::AddModuleScore(
      Single_data, 
      assay = assay, 
      features = list(rownames(Pagwas$PCC)[order(Pagwas$PCC$weight_pcc, decreasing = T)[1:n_topgenes]]), 
      name ="scPagwas.TRS.Score"
    )
    
    if (seurat_return) {
      scPagwas_pathway <- SeuratObject::CreateAssayObject(data = Pagwas$Pathway_single_results)
      Single_data[["scPagwasPaHeritability"]] <- scPagwas_pathway
      Single_data@misc <- Pagwas
      return(Single_data)
    } else {
      return(Pagwas)
    }
  }
}

library(Seurat)
library(SeuratObject)
library(scPagwas)

patch_slot <- function(expr) {
  
  if (!is.call(expr)) return(expr)
  
  fn <- paste(deparse(expr[[1]]), collapse = "")
  
  if (grepl(
    "(^|:{2,3})(GetAssayData|SetAssayData)$",
    fn
  )) {
    nm <- names(expr)
    
    if (!is.null(nm)) {
      nm[!is.na(nm) & nm == "slot"] <- "layer"
      names(expr) <- nm
    }
  }
  
  for (i in seq_along(expr)) {
    if (is.call(expr[[i]])) {
      expr[i] <- list(patch_slot(expr[[i]]))
    }
  }
  
  expr
}

ns <- asNamespace("scPagwas")
patched_functions <- character()

for (nm in ls(ns, all.names = TRUE)) {
  
  fn <- get(nm, envir = ns, inherits = FALSE)
  
  if (!is.function(fn) || is.primitive(fn)) next
  
  old_body <- body(fn)
  new_body <- patch_slot(old_body)
  
  if (!identical(old_body, new_body)) {
    
    body(fn) <- new_body
    
    assignInNamespace(
      nm,
      fn,
      ns = "scPagwas"
    )
    
    patched_functions <- c(patched_functions, nm)
    
    cat("Patched:", nm, "\n")
  }
}

# 更新全局环境中的函数引用
for (nm in patched_functions) {
  assign(
    nm,
    getFromNamespace(nm, "scPagwas"),
    envir = .GlobalEnv
  )
}

# 修复自定义主函数
body(scPagwas_main2) <- patch_slot(
  body(scPagwas_main2)
)

cat("\nPatched functions:\n")
print(patched_functions)

# 检查Single_data_input是否修复
print(Single_data_input)


sc_obj <- subset(sc_obj,sc_obj$EOcancer=="EO")
DefaultAssay(sc_obj) <- "RNA"
sc_obj[["sketch"]] <- NULL

# 提取所有 RNA layers 共有的基因
common_genes <- Reduce(intersect, lapply(
  Layers(sc_obj[["RNA"]]),
  function(x) rownames(LayerData(sc_obj[["RNA"]], layer = x))
))

sc_obj <- subset(sc_obj, features = common_genes)

# 随机抽取5万个细胞
set.seed(123)
sc_obj1 <- subset(sc_obj, cells = sample(
  colnames(sc_obj), min(40000, ncol(sc_obj))
))

gc()

sc_obj1 <- JoinLayers(sc_obj1)

sc_obj1 <- NormalizeData(sc_obj1, 
                         normalization.method = "LogNormalize")

sc_obj1 <- FindVariableFeatures(sc_obj1, 
                                selection.method = "vst", 
                                nfeatures = 2000)

sc_obj1 <- ScaleData(sc_obj1, features = rownames(sc_obj1))
sc_obj1 <- Convert_Assay(seurat_object = sc_obj1, convert_to = "V3")
Idents(sc_obj1) <- sc_obj1$celltype.full
GWAS2_pagwas <- as.data.frame(
  GWAS2[
    TEST == "ADD" &
      `#CHROM` %in% 1:22 &
      ERRCODE == "." &
      is.finite(OR) & OR > 0 &
      is.finite(`LOG(OR)_SE`) & `LOG(OR)_SE` > 0 &
      is.finite(A1_FREQ) &
      A1_FREQ > 0 & A1_FREQ < 1,
    .(
      chrom = paste0("chr", `#CHROM`),
      pos = as.numeric(POS),
      rsid = as.character(ID),
      beta = log(OR),
      se = `LOG(OR)_SE`,
      maf = pmin(A1_FREQ, 1 - A1_FREQ)
    )
  ]
)
data("block_annotation_hg37", package = "scPagwas")

Pagwas_data <- scPagwas_main2(
  Pagwas = NULL,
  gwas_data = GWAS2_pagwas,
  Single_data = sc_obj1,
  output.prefix = "test_hg19",
  output.dirs = "scPagwas_hg19_output",
  block_annotation = block_annotation_hg37,
  assay = "RNA",
  Pathway_list = Genes_by_pathway_kegg,
  n.cores = 1,
  iters_singlecell = 100,
  chrom_ld = chrom_ld,
  singlecell = TRUE,
  celltype = TRUE
)

saveRDS(Pagwas_data,"Pagwas_data_EOC.rds")
##画umap图
library(Seurat)
library(ggplot2)
# 如果没有安装 viridis 包，请先安装: install.packages("viridis")
library(viridis) 

# 假设你的得分列名是 "scPagwas_TRS_Score"
sc_obj1[["scPagwas_TRS_Score"]] <- Pagwas_data$scPagwas.TRS.Score1
umap_coords <- Embeddings(sc_obj1, reduction = "umap")
colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
sc_obj1 <- AddMetaData(sc_obj1, metadata = as.data.frame(umap_coords))
# 提取 UMAP 坐标和得分用于 ggplot2 绘图 (ggplot2 比 FeaturePlot 更灵活)
plot_data <- FetchData(EOC, vars = c("scPagwas.TRS.Score1","celltype.full"))

# 美化版 UMAP 绘制
library(ggplot2)
library(dplyr)
library(patchwork) # 用于拼图


# 3. 排序：让高分的细胞排在后面，这样绘图时它们会叠在最上面
plot_data <- plot_data %>% arrange(scPagwas.TRS.Score1)
p1 <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2, color = scPagwas_TRS_Score)) +
  geom_point(size = 0.4, alpha = 0.8) +
  # 使用 RdYlBu 渐变色 (direction=1 是蓝到红，-1 是红到蓝)
  scale_color_distiller(palette = "RdYlBu", direction = -1) +
  theme_void() + # 彻底清空背景
  labs(title = "scPagwas TRS Score", color = "scPagwas_TRS_Score") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    legend.position = "right"
  ) +
  # 手动添加左下角的 L 型坐标轴
  annotate("segment", x = min(plot_data$UMAP_1), xend = min(plot_data$UMAP_1) + 5, 
           y = min(plot_data$UMAP_2), yend = min(plot_data$UMAP_2), 
           arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  annotate("segment", x = min(plot_data$UMAP_1), xend = min(plot_data$UMAP_1), 
           y = min(plot_data$UMAP_2), yend = min(plot_data$UMAP_2) + 5, 
           arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  annotate("text", x = min(plot_data$UMAP_1) + 2.5, y = min(plot_data$UMAP_2) - 1, 
           label = "UMAP 1", size = 3) +
  annotate("text", x = min(plot_data$UMAP_1) - 1, y = min(plot_data$UMAP_2) + 2.5, 
           label = "UMAP 2", angle = 90, size = 3)

pdf("TRS score LOC.pdf",width=6,height=4)
print(p1)
dev.off()

type_order <- plot_data %>%
  group_by(celltype.full) %>%
  summarise(m = median(scPagwas.TRS.Score1)) %>%
  arrange(desc(m)) %>%
  pull(celltype.full)

plot_data$celltype.full <- factor(plot_data$celltype.full, levels = type_order)

p2 <- ggplot(plot_data, aes(x = celltype.full, y = scPagwas.TRS.Score1, fill = scPagwas.TRS.Score1)) +
  # 用每一个 cell 的分数映射颜色，或者直接用固定的渐变
  geom_boxplot(aes(fill = after_stat(middle)), outlier.size = 0.1, alpha = 0.8) +
  scale_fill_distiller(palette = "RdYlBu", direction = -1, guide = "none") +
  theme_classic() +
  labs(title = "Score Distribution", x = "") +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
pdf("score celltype distribution.pdf",width=6,height=4)
print(p2)
dev.off()