##ecotype分类代码
## ============================================================
## Ecotype analysis by orig.ident
## k = 2:15
##
## 输入：metatotal_clean
## 必需列：orig.ident、celltype.full、age
## 注释列：EOcancer、cancertype_new
## 注释可从 metatotal_updated 补充
##
## 输出：
## 01_Ecotype_QC_k2_to_k15.pdf
## 02_Celltype_correlation_heatmaps_k2_to_k15.pdf
## 03_Sample_heatmaps_k2_to_k15.pdf
## 04_Age_bin_abundance_k2_to_k15.pdf
## Celltype_heatmap_wide_plus_individual_age_lines_k02-k15.pdf
## Ecotype_by_orig.ident_k2_to_k15.rds
## ============================================================

## ---------- 0. 加载包 ----------
pkgs <- c(
  "data.table", "psych", "cluster",
  "ComplexHeatmap", "circlize", "ggplot2"
)

missing_pkgs <- pkgs[
  !vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs)) {
  stop("请先安装：", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ComplexHeatmap)
  library(ggplot2)
})

stopifnot(
  exists("metatotal_clean"),
  all(
    c("orig.ident", "celltype.full", "age") %in%
      names(metatotal_clean)
  )
)

out_dir <- getOption("ecotype.out", "Ecotype_by_orig.ident")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

k_values <- 2:15
min_cells_per_sample <- 150L
min_samples_per_subset <- 25L

## ---------- 1. module 配色 ----------
## 按参考图从上到下的顺序近似取色
reference_colors <- c(
  "#CD3F3F",  # 1 红
  "#E96B70",  # 2 珊瑚红
  "#FFDA86",  # 3 浅黄
  "#A42F34",  # 4 深红
  "#7D76B3",  # 5 灰紫
  "#007DB5",  # 6 蓝
  "#4B8CBD",  # 7 中蓝
  "#9270DF",  # 8 紫
  "#EFBEB2",  # 9 浅桃
  "#D96894",  # 10 粉
  "#709EAE",  # 11 蓝灰
  "#AAAAAA",  # 12 灰
  "#E5A000",  # 13 金黄
  "#748594",  # 14 深蓝灰
  "#5D91AD",  # 15 灰蓝
  "#D1D1D1",  # 16 浅灰
  "#E68A24",  # 17 橙
  "#FAA15C"   # 18 浅橙
)

module_colors <- setNames(
  reference_colors[1:15],
  paste0("E", 1:15)
)

## 同一编号在所有图中使用同一个颜色
print(module_colors)

cor_colors <- circlize::colorRamp2(
  c(-1, 0, 1),
  c("#4477AA", "#FFFFFF", "#B2182B")
)

z_colors <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#4477AA", "#FFFFFF", "#B2182B")
)

eo_colors <- c(
  EO = "#E96B70",
  LO = "#4B8CBD"
)

cancer_colors <- c(
  BLCA = "#CD3F3F",
  BRCA = "#E96B70",
  CESC = "#A42F34",
  CRC = "#7D76B3",
  ESCA = "#007DB5",
  GBM = "#9270DF",
  HCC = "#EFBEB2",
  HNSCC = "#D96894",
  MESO = "#AAAAAA",
  NSCLC = "#748594",
  PAAD = "#5D91AD",
  PRAD = "#D1D1D1",
  RCC = "#E5A000",
  SKCM = "#709EAE",
  STAD = "#4B8CBD",
  TGCT = "#E68A24",
  THCA = "#FAA15C"
)

## ---------- 2. 清理细胞并按 orig.ident 筛选 ----------
drop_celltypes <- c(
  "duplicated/undefined",
  "endothelium", "epithelium", "myeloid",
  "schwann cell _stromal", "stromal",
  "T/NK cell", "undefined_stromal",
  "CD4+ T", "CD4+T",
  "CD8+ T", "CD8+T", "CD8 T",
  "astrocyte_stromal",
  "mesothelial_stromal"
)

x <- data.table(
  sample = trimws(as.character(metatotal_clean$orig.ident)),
  celltype = trimws(as.character(metatotal_clean$celltype.full))
)

n_raw_samples <- uniqueN(
  x$sample[!is.na(x$sample) & nzchar(x$sample)]
)

x <- x[
  !is.na(sample) & nzchar(sample) &
    !is.na(celltype) & nzchar(celltype) &
    !celltype %in% drop_celltypes
]

n_after_cleanup <- uniqueN(x$sample)

sample_cell_counts <- x[
  , .(n_TME_cells = .N), by = sample
]

eligible_samples <- sample_cell_counts[
  n_TME_cells >= min_cells_per_sample,
  sample
]

x <- x[sample %in% eligible_samples]
n_after_150 <- uniqueN(x$sample)

if (n_after_150 < 3L) {
  stop("符合条件的 orig.ident 样本不足。")
}

subset_sample_counts <- unique(
  x[, .(sample, celltype)]
)[
  , .(n_samples = .N), by = celltype
]

kept_subsets <- subset_sample_counts[
  n_samples >= min_samples_per_subset,
  celltype
]

## ---------- 3. 样本 × celltype 比例矩阵 ----------
counts <- x[
  celltype %in% kept_subsets,
  .(n_cells = .N),
  by = .(sample, celltype)
]

wide <- data.table::dcast(
  counts,
  sample ~ celltype,
  value.var = "n_cells",
  fill = 0
)

wide <- merge(
  data.table(sample = eligible_samples),
  wide,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

celltype_columns <- setdiff(names(wide), "sample")

for (nm in celltype_columns) {
  idx <- which(is.na(wide[[nm]]))

  if (length(idx)) {
    data.table::set(wide, i = idx, j = nm, value = 0L)
  }
}

count_matrix <- as.matrix(wide[, ..celltype_columns])
rownames(count_matrix) <- wide$sample
storage.mode(count_matrix) <- "numeric"

denominator <- sample_cell_counts$n_TME_cells[
  match(rownames(count_matrix), sample_cell_counts$sample)
]

stopifnot(
  !anyNA(denominator),
  !anyDuplicated(rownames(count_matrix))
)

## 分母：该样本全部清理后的 TME 细胞
proportions <- sweep(count_matrix, 1, denominator, "/")

subset_sd <- apply(proportions, 2, stats::sd)
keep_variable <- is.finite(subset_sd) & subset_sd > 0

proportions <- proportions[
  , keep_variable, drop = FALSE
]

if (ncol(proportions) <= max(k_values)) {
  stop("保留亚群数需大于15，才能完整评估k=2–15的silhouette。")
}

stopifnot(
  all(is.finite(proportions)),
  !anyDuplicated(colnames(proportions))
)

cat(
  "\n原始样本数：", n_raw_samples,
  "\n清理后样本数：", n_after_cleanup,
  "\n至少150个TME细胞的样本数：", n_after_150,
  "\n最终样本数：", nrow(proportions),
  "\n最终celltype数：", ncol(proportions), "\n"
)

## ---------- 4. 标准化、相关性和层次聚类 ----------
scaled_proportions <- base::scale(proportions)

cor_result <- psych::corr.test(
  scaled_proportions,
  method = "pearson",
  adjust = "none"
)

cor_matrix <- cor_result$r

stopifnot(
  all(is.finite(cor_matrix)),
  identical(rownames(cor_matrix), colnames(cor_matrix))
)

celltype_distance <- stats::dist(cor_matrix)

hc <- stats::hclust(
  celltype_distance,
  method = "ward.D"
)

stopifnot(
  identical(hc$labels, colnames(proportions))
)

## ---------- 5. orig.ident 样本元数据 ----------
one_value <- function(v) {
  v <- unique(trimws(as.character(v)))
  v <- v[!is.na(v) & nzchar(v)]

  if (length(v) == 1L) v else NA_character_
}

age_meta <- data.table(
  sample = trimws(as.character(metatotal_clean$orig.ident)),
  age = metatotal_clean$age
)[
  !is.na(sample) & nzchar(sample),
  .(age = one_value(age)),
  by = sample
]

annotation_columns <- c(
  "orig.ident", "EOcancer", "cancertype_new"
)

if (all(annotation_columns %in% names(metatotal_clean))) {
  annotation_source <- metatotal_clean
} else if (
  exists("metatotal_updated") &&
  all(annotation_columns %in% names(metatotal_updated))
) {
  annotation_source <- metatotal_updated
} else {
  stop(
    "metatotal_clean 或 metatotal_updated 需包含：",
    "orig.ident、EOcancer、cancertype_new。"
  )
}

annotation_meta <- data.table(
  sample = trimws(as.character(annotation_source$orig.ident)),
  EOcancer = annotation_source$EOcancer,
  cancertype_new = annotation_source$cancertype_new
)[
  !is.na(sample) & nzchar(sample),
  .(
    EOcancer = one_value(EOcancer),
    cancertype_new = one_value(cancertype_new)
  ),
  by = sample
]

sample_meta <- merge(
  data.table(sample = rownames(proportions)),
  age_meta,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

sample_meta <- merge(
  sample_meta,
  annotation_meta,
  by = "sample",
  all.x = TRUE,
  sort = FALSE
)

sample_meta <- sample_meta[
  match(rownames(proportions), sample)
]

stopifnot(
  identical(sample_meta$sample, rownames(proportions)),
  !anyDuplicated(sample_meta$sample)
)

other_cancers <- setdiff(
  unique(na.omit(sample_meta$cancertype_new)),
  names(cancer_colors)
)

if (length(other_cancers)) {
  cancer_colors <- c(
    cancer_colors,
    setNames(
      grDevices::hcl.colors(length(other_cancers), "Dark 3"),
      other_cancers
    )
  )
}

## ---------- 6. 10岁年龄分箱 ----------
## 区间必须完全落在同一个10岁分箱中
## 30-39可以使用；41-50跨箱，因此不进入年龄图
parse_age <- function(v) {
  v <- trimws(as.character(v))
  lower <- upper <- rep(NA_real_, length(v))

  exact <- !is.na(v) &
    grepl("^[0-9]+(\\.[0-9]+)?$", v)

  lower[exact] <- as.numeric(v[exact])
  upper[exact] <- as.numeric(v[exact])

  idx <- which(
    !is.na(v) &
      grepl("^[0-9]+\\s*[-–—]\\s*[0-9]+$", v)
  )

  if (length(idx)) {
    pieces <- strsplit(
      gsub("\\s", "", v[idx]),
      "[-–—]"
    )

    lower[idx] <- vapply(
      pieces, function(z) as.numeric(z[1]), numeric(1)
    )

    upper[idx] <- vapply(
      pieces, function(z) as.numeric(z[2]), numeric(1)
    )
  }

  valid <- !is.na(lower) & !is.na(upper) &
    lower >= 0 & lower <= upper &
    floor(lower / 10) == floor(upper / 10)

  start <- rep(NA_real_, length(v))
  start[valid] <- floor(lower[valid] / 10) * 10

  bin <- rep(NA_character_, length(v))
  bin[valid] <- paste0(start[valid], "-", start[valid] + 9)

  data.table(
    age_lower = lower,
    age_upper = upper,
    age_bin_start = start,
    age_bin = bin
  )
}

sample_meta <- cbind(
  sample_meta,
  parse_age(sample_meta$age)
)

bin_starts <- sort(unique(na.omit(sample_meta$age_bin_start)))

if (!length(bin_starts)) {
  stop("没有可明确归入10岁分箱的样本。")
}

bin_levels <- paste0(bin_starts, "-", bin_starts + 9)

sample_meta[, age_bin := factor(age_bin, levels = bin_levels)]

cat(
  "可用于年龄图的样本数：",
  sum(!is.na(sample_meta$age_bin)), "\n"
)

## ---------- 7. k=2–15分析 ----------
results_by_k <- list()
qc_list <- list()

for (k in k_values) {
  eco_levels <- paste0("E", seq_len(k))

  cut <- stats::cutree(hc, k = k)

  ecosystem <- setNames(
    paste0("E", unname(cut)),
    names(cut)
  )

  ecosystem <- ecosystem[colnames(proportions)]
  eco_colors <- module_colors[eco_levels]

  abundance <- vapply(
    eco_levels,
    function(e) {
      members <- names(ecosystem)[ecosystem == e]
      rowSums(proportions[, members, drop = FALSE])
    },
    numeric(nrow(proportions))
  )

  dimnames(abundance) <- list(
    rownames(proportions),
    eco_levels
  )

  maximum <- apply(abundance, 1, max)

  tied <- rowSums(
    sweep(abundance, 1, maximum, "==")
  )

  dominant <- eco_levels[
    max.col(abundance, ties.method = "first")
  ]

  dominant[maximum == 0] <- "None"
  dominant[maximum > 0 & tied > 1L] <- "Tie"
  names(dominant) <- rownames(abundance)

  age_long <- data.table(
    sample = rownames(abundance),
    as.data.table(abundance)
  )

  age_long <- data.table::melt(
    age_long,
    id.vars = "sample",
    variable.name = "ecosystem",
    value.name = "proportion"
  )

  age_long <- merge(
    age_long,
    sample_meta[, .(sample, age_bin)],
    by = "sample",
    all.x = TRUE,
    sort = FALSE
  )

  age_summary <- age_long[
    !is.na(age_bin),
    .(
      n_samples = .N,
      mean_proportion = mean(proportion),
      se = if (.N > 1L) {
        sd(proportion) / sqrt(.N)
      } else {
        NA_real_
      }
    ),
    by = .(age_bin, ecosystem)
  ]

  age_summary[, `:=`(
    ci_lower = pmax(0, mean_proportion - 1.96 * se),
    ci_upper = pmin(1, mean_proportion + 1.96 * se),
    ecosystem = factor(ecosystem, levels = eco_levels)
  )]

  grouping <- ecosystem[rownames(cor_matrix)]
  same_group <- outer(grouping, grouping, "==")
  upper <- upper.tri(cor_matrix)

  within_r <- cor_matrix[upper & same_group]
  between_r <- cor_matrix[upper & !same_group]

  sizes <- table(
    factor(grouping, levels = eco_levels)
  )

  wss <- sum(vapply(
    eco_levels,
    function(e) {
      block <- cor_matrix[
        grouping == e, , drop = FALSE
      ]

      residuals <- sweep(
        block, 2, colMeans(block), "-"
      )

      sum(residuals^2)
    },
    numeric(1)
  ))

  sil <- cluster::silhouette(
    as.integer(factor(grouping, levels = eco_levels)),
    celltype_distance
  )

  qc_list[[paste0("k", k)]] <- data.table(
    k = k,
    within_coherence = mean(within_r),
    between_correlation = mean(between_r),
    coherence_contrast = mean(within_r) - mean(between_r),
    average_silhouette = mean(sil[, "sil_width"]),
    within_cluster_dispersion = wss,
    singleton_ecosystems = sum(sizes == 1L),
    smallest_ecosystem = min(sizes)
  )

  results_by_k[[paste0("k", k)]] <- list(
    k = k,
    celltype_ecosystem = ecosystem,
    ecosystem_colors = eco_colors,
    sample_ecosystem_abundance = abundance,
    dominant_ecosystem = dominant,
    ecosystem_sizes = sizes,
    age_bin_summary = age_summary
  )
}

qc <- rbindlist(qc_list)

## ---------- 8. PDF输出辅助函数 ----------
write_pdf <- function(file, width, height, draw_function) {
  grDevices::pdf(
    file,
    width = width,
    height = height,
    onefile = TRUE,
    useDingbats = FALSE
  )

  device_id <- grDevices::dev.cur()

  on.exit({
    devices <- grDevices::dev.list()

    if (!is.null(devices) && device_id %in% devices) {
      grDevices::dev.off(which = device_id)
    }
  }, add = TRUE)

  draw_function()
}

## ---------- 9. celltype热图共用函数 ----------
## 单独热图和合并图都调用这个函数
## 保证相关矩阵、顺序、树状图、分块和颜色一致
make_celltype_heatmap <- function(k) {
  res <- results_by_k[[paste0("k", k)]]
  eco <- res$celltype_ecosystem
  cols <- res$ecosystem_colors

  row_anno <- ComplexHeatmap::rowAnnotation(
    Ecotype = factor(
      eco[rownames(cor_matrix)],
      levels = names(cols)
    ),
    col = list(Ecotype = cols),
    show_legend = FALSE
  )

  top_anno <- ComplexHeatmap::HeatmapAnnotation(
    Ecotype = factor(
      eco[colnames(cor_matrix)],
      levels = names(cols)
    ),
    col = list(Ecotype = cols)
  )

  ComplexHeatmap::Heatmap(
    cor_matrix,
    name = "Pearson r",
    col = cor_colors,

    cluster_rows = as.dendrogram(hc),
    cluster_columns = as.dendrogram(hc),

    row_split = k,
    column_split = k,

    left_annotation = row_anno,
    top_annotation = top_anno,

    show_row_names = TRUE,
    show_column_names = TRUE,

    row_names_gp = grid::gpar(fontsize = 7),
    column_names_gp = grid::gpar(fontsize = 5),
    column_names_rot = 90,

    column_title = paste0(
      "Celltype correlation | orig.ident | k = ", k
    ),

    heatmap_legend_param = list(
      at = c(-1, -0.5, 0, 0.5, 1)
    ),

    use_raster = ncol(cor_matrix) > 100
  )
}

## ---------- 10. 单个module的年龄折线图共用函数 ----------
make_age_line <- function(k, ecosystem_name) {
  res <- results_by_k[[paste0("k", k)]]
  d <- as.data.frame(res$age_bin_summary)

  d <- d[
    as.character(d$ecosystem) == ecosystem_name,
    ,
    drop = FALSE
  ]

  if (!nrow(d)) {
    stop("k=", k, " 缺少 ", ecosystem_name, " 的年龄结果。")
  }

  d$age_bin <- factor(
    as.character(d$age_bin),
    levels = bin_levels
  )

  d <- d[order(d$age_bin), , drop = FALSE]

  if (
    anyNA(d$age_bin) ||
    anyDuplicated(as.character(d$age_bin)) ||
    !all(is.finite(d$mean_proportion))
  ) {
    stop("k=", k, "，", ecosystem_name, " 的年龄数据异常。")
  }

  color <- unname(
    res$ecosystem_colors[ecosystem_name]
  )

  y_top <- max(
    0.02,
    max(d$mean_proportion) * 1.15
  )

  ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = age_bin,
      y = mean_proportion,
      group = 1
    )
  ) +
    ggplot2::geom_line(
      color = color,
      linewidth = 0.9
    ) +
    ggplot2::geom_point(
      color = color,
      size = 2
    ) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(
      labels = function(v) paste0(round(v * 100, 1), "%"),
      expand = ggplot2::expansion(mult = c(0, 0.05))
    ) +
    ggplot2::coord_cartesian(ylim = c(0, y_top)) +
    ggplot2::labs(
      title = ecosystem_name,
      x = NULL,
      y = "Mean proportion"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        color = color,
        size = 13,
        face = "bold",
        hjust = 0.5
      ),
      axis.title.y = ggplot2::element_text(size = 9),
      axis.text.y = ggplot2::element_text(size = 8),
      axis.text.x = ggplot2::element_text(
        size = 8, angle = 45, hjust = 1
      ),
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = grid::unit(c(5, 5, 5, 5), "pt")
    )
}

## ---------- 11. 质控图 ----------
write_pdf(
  file.path(out_dir, "01_Ecotype_QC_k2_to_k15.pdf"),
  width = 16,
  height = 9,
  draw_function = function() {
    old_par <- par(
      mfrow = c(2, 4),
      mar = c(4, 4, 3, 1)
    )
    on.exit(par(old_par), add = TRUE)

    fields <- c(
      "within_coherence",
      "between_correlation",
      "coherence_contrast",
      "average_silhouette",
      "within_cluster_dispersion",
      "singleton_ecosystems",
      "smallest_ecosystem"
    )

    titles <- c(
      "Within-group coherence",
      "Between-group correlation",
      "Coherence contrast",
      "Average silhouette",
      "Within-cluster dispersion",
      "Singleton ecosystems",
      "Smallest ecosystem"
    )

    for (i in seq_along(fields)) {
      plot(
        qc$k, qc[[fields[i]]],
        type = "b",
        pch = 19,
        col = reference_colors[i],
        xlab = "Number of ecosystems (k)",
        ylab = "",
        main = titles[i],
        xaxt = "n"
      )

      axis(1, at = k_values)
      grid(col = "#E8E8E8")
    }

    plot.new()
    text(0.5, 0.65, "Sample unit: orig.ident")
    text(
      0.5, 0.4,
      paste(
        nrow(proportions), "samples;",
        ncol(proportions), "cell subsets"
      )
    )
  }
)

## ---------- 12. 单独celltype热图：14页 ----------
write_pdf(
  file.path(
    out_dir,
    "02_Celltype_correlation_heatmaps_k2_to_k15.pdf"
  ),
  width = 17,
  height = 15,
  draw_function = function() {
    for (k in k_values) {
      ComplexHeatmap::draw(
        make_celltype_heatmap(k),
        newpage = TRUE
      )
    }
  }
)

## ---------- 13. 样本热图：14页 ----------
sample_z_display <- t(scaled_proportions)

## 用索引赋值保留维度和行列名称
sample_z_display[sample_z_display < -2] <- -2
sample_z_display[sample_z_display >  2] <-  2

stopifnot(
  is.matrix(sample_z_display),
  identical(colnames(sample_z_display), sample_meta$sample),
  identical(rownames(sample_z_display), hc$labels)
)

write_pdf(
  file.path(
    out_dir,
    "03_Sample_heatmaps_k2_to_k15.pdf"
  ),
  width = 20,
  height = 15,
  draw_function = function() {
    for (k in k_values) {
      res <- results_by_k[[paste0("k", k)]]

      dominant <- as.character(
        res$dominant_ecosystem[sample_meta$sample]
      )

      if (anyNA(dominant)) {
        stop("主导ecotype缺少样本：k=", k)
      }

      cols <- c(
        res$ecosystem_colors,
        None = "#BBBBBB",
        Tie = "#333333"
      )

      sample_order <- order(
        match(dominant, names(cols)),
        sample_meta$cancertype_new,
        sample_meta$EOcancer,
        sample_meta$sample,
        na.last = TRUE
      )

      annotation <- ComplexHeatmap::HeatmapAnnotation(
        `Dominant ecotype` = factor(
          dominant,
          levels = names(cols)
        ),
        `Cancer type` = sample_meta$cancertype_new,
        `EO/LO` = sample_meta$EOcancer,
        col = list(
          `Dominant ecotype` = cols,
          `Cancer type` = cancer_colors,
          `EO/LO` = eo_colors
        ),
        na_col = "#EEEEEE"
      )

      ht <- ComplexHeatmap::Heatmap(
        sample_z_display,
        name = "Proportion z",
        col = z_colors,

        cluster_rows = as.dendrogram(hc),
        row_split = k,

        cluster_columns = FALSE,
        column_order = sample_order,
        top_annotation = annotation,

        show_row_names = TRUE,
        show_column_names = FALSE,
        row_names_gp = grid::gpar(fontsize = 7),

        column_title = paste0(
          "Sample-by-celltype | ",
          nrow(proportions),
          " orig.ident samples | k = ", k
        ),

        use_raster = TRUE
      )

      ComplexHeatmap::draw(ht, newpage = TRUE)
    }
  }
)

## ---------- 14. 独立年龄图：14页 ----------
## 每页固定3列×5行，小图大小保持一致
draw_age_panels <- function(k) {
  eco_levels <- paste0("E", seq_len(k))

  for (j in seq_along(eco_levels)) {
    panel_row <- (j - 1L) %/% 3L + 1L
    panel_col <- (j - 1L) %% 3L + 1L

    grid::pushViewport(
      grid::viewport(
        layout.pos.row = panel_row,
        layout.pos.col = panel_col
      )
    )

    grid::grid.draw(
      ggplot2::ggplotGrob(
        make_age_line(k, eco_levels[j])
      )
    )

    grid::popViewport()
  }
}

write_pdf(
  file.path(
    out_dir,
    "04_Age_bin_abundance_k2_to_k15.pdf"
  ),
  width = 12,
  height = 16,
  draw_function = function() {
    for (k in k_values) {
      grid::grid.newpage()

      grid::grid.text(
        paste0("Age-bin abundance | k = ", k),
        x = 0.5,
        y = grid::unit(15.7, "in"),
        gp = grid::gpar(
          fontsize = 16,
          fontface = "bold"
        )
      )

      grid::pushViewport(
        grid::viewport(
          x = 0.5,
          y = grid::unit(0.3, "in"),
          width = grid::unit(11.25, "in"),
          height = grid::unit(14.5, "in"),
          just = c("center", "bottom"),
          layout = grid::grid.layout(
            nrow = 5,
            ncol = 3,
            widths = grid::unit(rep(3.75, 3), "in"),
            heights = grid::unit(rep(2.90, 5), "in")
          )
        )
      )

      draw_age_panels(k)
      grid::popViewport()
    }
  }
)

## ---------- 15. 合并图：左侧热图+右侧独立年龄折线图 ----------
combined_pdf <- file.path(
  out_dir,
  paste0(
    "Celltype_heatmap_wide_plus_",
    "individual_age_lines_k02-k15.pdf"
  )
)

write_pdf(
  combined_pdf,
  width = 28,
  height = 16,
  draw_function = function() {
    for (k in k_values) {

      ## 与单独热图调用同一函数
      heatmap_grob <- grid::grid.grabExpr(
        ComplexHeatmap::draw(
          make_celltype_heatmap(k),
          newpage = TRUE
        ),
        width = 17,
        height = 15
      )

      grid::grid.newpage()

      grid::grid.text(
        paste0(
          "Ecotype structure and age-bin abundance | k = ",
          k
        ),
        x = 0.5,
        y = grid::unit(15.72, "in"),
        gp = grid::gpar(
          fontsize = 18,
          fontface = "bold"
        )
      )

      grid::pushViewport(
        grid::viewport(
          x = grid::unit(0.2, "in"),
          y = grid::unit(0.2, "in"),
          width = grid::unit(27.6, "in"),
          height = grid::unit(15.2, "in"),
          just = c("left", "bottom"),
          layout = grid::grid.layout(
            nrow = 1,
            ncol = 2,
            widths = grid::unit(c(16, 11.6), "in")
          )
        )
      )

      ## 左侧：保留原聚类树、分块和细胞顺序
      grid::pushViewport(
        grid::viewport(
          layout.pos.row = 1,
          layout.pos.col = 1
        )
      )

      grid::grid.draw(heatmap_grob)
      grid::popViewport()

      ## 右侧：固定尺寸，每个module独立折线图
      grid::pushViewport(
        grid::viewport(
          layout.pos.row = 1,
          layout.pos.col = 2,
          layout = grid::grid.layout(
            nrow = 5,
            ncol = 3,
            widths = grid::unit(rep(3.75, 3), "in"),
            heights = grid::unit(rep(2.90, 5), "in")
          )
        )
      )

      draw_age_panels(k)

      grid::popViewport()
      grid::popViewport()

      cat(
        "合并图完成：",
        k - 1L, "/14页；k=", k, "\n",
        sep = ""
      )
    }
  }
)

## ---------- 16. 保存RDS ----------
ecotype_result <- list(
  sample_id_column = "orig.ident",

  analysis_method = list(
    correlation = "Pearson",
    distance = "Euclidean distance of correlation profiles",
    hierarchical_linkage = "ward.D"
  ),

  filters = list(
    min_TME_cells_per_sample = min_cells_per_sample,
    min_samples_per_celltype = min_samples_per_subset,
    excluded_celltypes = drop_celltypes,
    n_raw_samples = n_raw_samples,
    n_after_celltype_cleanup = n_after_cleanup,
    n_after_150_cell_filter = n_after_150,
    n_final_samples = nrow(proportions)
  ),

  module_colors = module_colors,
  sample_metadata = sample_meta,

  proportions = proportions,
  sample_celltype_proportions = proportions,
  scaled_proportions = scaled_proportions,

  celltype_correlations = cor_matrix,
  celltype_correlation_p = cor_result$p,
  hierarchical_clustering = hc,

  qc = qc,
  by_k = results_by_k
)

rds_file <- file.path(
  out_dir,
  "Ecotype_by_orig.ident_k2_to_k15.rds"
)

saveRDS(ecotype_result, rds_file)

cat(
  "\n========== 完成 ==========\n",
  "样本单位：orig.ident\n",
  "样本数：", nrow(proportions), "\n",
  "celltype数：", ncol(proportions), "\n",
  "输出：5个PDF + 1个RDS\n",
  "目录：", normalizePath(out_dir), "\n",
  "合并图：", normalizePath(combined_pdf), "\n",
  sep = ""
)

