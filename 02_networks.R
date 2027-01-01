## ============================================================
## Jaccard co-occurrence networks within cellular ecosystems
##
## 基于之前的 ecotype 结果
## 样本单位：orig.ident
## 高相对丰度定义：scale(proportions) > 0.5
##
## 输出：
## Jaccard_networks/
##   Ecotype_Jaccard_networks_k02-k15.pdf
##   Ecotype_Jaccard_results_k02-k15.rds
##
## 不需要重新运行相关性聚类
## ============================================================

## ---------- 0. 加载包 ----------
packages <- c(
  "igraph",
  "ggplot2",
  "ggrepel",
  "patchwork"
)

missing_packages <- packages[
  !vapply(
    packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages)) {
  stop(
    "请先安装这些包：",
    paste(missing_packages, collapse = ", "),
    "\n例如：install.packages(c(",
    paste(
      sprintf('"%s"', missing_packages),
      collapse = ", "
    ),
    "))"
  )
}


rds_file <- file.path(getOption("ecotype.out", "Ecotype_by_orig.ident"), "Ecotype_by_orig.ident_k2_to_k15.rds")
if (!file.exists(rds_file)) stop("Run 01_identify.R first")
eco_result <- readRDS(rds_file)
base_dir <- dirname(rds_file)
if (
  !is.null(eco_result$sample_id_column) &&
  eco_result$sample_id_column != "orig.ident"
) {
  stop(
    "此结果记录的样本列为：",
    eco_result$sample_id_column,
    "，请确认使用的是 orig.ident 分析结果。"
  )
}

proportions <- eco_result$sample_celltype_proportions

if (is.null(proportions)) {
  proportions <- eco_result$proportions
}

if (is.null(proportions)) {
  stop("RDS 中找不到样本 × celltype 比例矩阵。")
}

proportions <- as.matrix(proportions)

if (
  is.null(rownames(proportions)) ||
  is.null(colnames(proportions)) ||
  anyNA(rownames(proportions)) ||
  anyNA(colnames(proportions)) ||
  any(!nzchar(rownames(proportions))) ||
  any(!nzchar(colnames(proportions))) ||
  anyDuplicated(rownames(proportions)) ||
  anyDuplicated(colnames(proportions))
) {
  stop("比例矩阵的样本名或 celltype 名称缺失或重复。")
}

if (!all(is.finite(proportions))) {
  stop("比例矩阵存在 NA/Inf。")
}

if (any(proportions < 0 | proportions > 1)) {
  stop("proportions 应为 0–1 范围内的原始细胞比例。")
}

by_k <- eco_result$by_k
k_values <- 2:15

if (!all(paste0("k", k_values) %in% names(by_k))) {
  stop("RDS 中没有完整的 k=2–15 分组结果。")
}

network_dir <- file.path(
  base_dir,
  "Jaccard_networks"
)

dir.create(
  network_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

## ---------- 2. 参数 ----------
high_abundance_cutoff <- 0.5

## 默认保留所有 Jaccard > 0 的边
## 如果以后调整，需在图注中注明展示阈值
edge_display_cutoff <- 0

random_seed <- 2026L

## 统一线宽映射：
## linewidth = edge_width_max × Jaccard
edge_width_max <- 2.2

## 每页固定3列×5行，所有网络面板尺寸一致
network_ncol <- 3L
network_nrow <- 5L

pdf_width <- 22.5
pdf_height <- 31

## ---------- 3. module 配色 ----------
## 沿用之前参考图的配色顺序
module_colors <- c(
  E1  = "#CD3F3F",
  E2  = "#E96B70",
  E3  = "#FFDA86",
  E4  = "#A42F34",
  E5  = "#7D76B3",
  E6  = "#007DB5",
  E7  = "#4B8CBD",
  E8  = "#9270DF",
  E9  = "#EFBEB2",
  E10 = "#D96894",
  E11 = "#709EAE",
  E12 = "#AAAAAA",
  E13 = "#E5A000",
  E14 = "#748594",
  E15 = "#5D91AD"
)

## ---------- 4. 按 celltype 跨样本标准化 ----------
## 行：orig.ident；列：celltype
subset_sd <- apply(
  proportions,
  2,
  stats::sd
)

if (any(!is.finite(subset_sd) | subset_sd <= 0)) {
  stop(
    "发现零方差或异常亚群，请回查前面的 ecotype 输入矩阵。"
  )
}

scaled_proportions <- base::scale(
  proportions
)

stopifnot(
  identical(
    rownames(scaled_proportions),
    rownames(proportions)
  ),
  identical(
    colnames(scaled_proportions),
    colnames(proportions)
  ),
  all(is.finite(scaled_proportions))
)

## 如保存过标准化结果，核对是否使用相同的转换
saved_scaled <- eco_result$scaled_proportions

if (!is.null(saved_scaled)) {
  saved_scaled <- as.matrix(saved_scaled)

  if (
    !setequal(
      rownames(saved_scaled),
      rownames(proportions)
    ) ||
    !setequal(
      colnames(saved_scaled),
      colnames(proportions)
    )
  ) {
    stop(
      "保存的 scaled_proportions 与 proportions ",
      "所包含的样本或 celltype 不一致。"
    )
  }

  saved_scaled <- saved_scaled[
    rownames(proportions),
    colnames(proportions),
    drop = FALSE
  ]

  if (!isTRUE(all.equal(
    as.numeric(saved_scaled),
    as.numeric(scaled_proportions),
    tolerance = 1e-8
  ))) {
    stop(
      "保存的标准化丰度与 scale(proportions) 不一致。",
      "请确认之前的 scaling 公式。"
    )
  }
}

## ---------- 5. 将标准化丰度转为富集/未富集 ----------
high_abundance <- scaled_proportions >
  high_abundance_cutoff

## high_abundance：
## 行 = orig.ident
## 列 = celltype
## TRUE = 该样本中该亚群 z-score > 0.5

high_numeric <- high_abundance * 1L

## 每个 celltype 在多少个样本中超过阈值
n_high <- colSums(high_numeric)

## A、B 同时超过阈值的样本数
intersection_matrix <- crossprod(
  high_numeric
)

## A 或 B 超过阈值的样本数
union_matrix <- outer(
  n_high,
  n_high,
  "+"
) - intersection_matrix

## ---------- 6. Jaccard 矩阵 ----------
jaccard_matrix <- matrix(
  NA_real_,
  nrow = ncol(proportions),
  ncol = ncol(proportions),
  dimnames = list(
    colnames(proportions),
    colnames(proportions)
  )
)

valid_pairs <- union_matrix > 0

jaccard_matrix[valid_pairs] <-
  intersection_matrix[valid_pairs] /
  union_matrix[valid_pairs]

stopifnot(
  isTRUE(all.equal(
    jaccard_matrix,
    t(jaccard_matrix)
  )),
  all(
    jaccard_matrix[is.finite(jaccard_matrix)] >= 0
  ),
  all(
    jaccard_matrix[is.finite(jaccard_matrix)] <= 1
  )
)

cat(
  "\nJaccard 分析输入：\n",
  "样本单位：orig.ident\n",
  "样本数：", nrow(proportions), "\n",
  "celltype 数：", ncol(proportions), "\n",
  "富集阈值：z-score > ", high_abundance_cutoff, "\n",
  "从未超过阈值的 celltype 数：",
  sum(n_high == 0), "\n",
  sep = ""
)

## 所有 celltype 对的数值结果
pair_index <- which(
  upper.tri(jaccard_matrix),
  arr.ind = TRUE
)

pairwise_results <- data.frame(
  celltype_A = rownames(jaccard_matrix)[
    pair_index[, 1]
  ],
  celltype_B = colnames(jaccard_matrix)[
    pair_index[, 2]
  ],
  n_high_A = n_high[
    pair_index[, 1]
  ],
  n_high_B = n_high[
    pair_index[, 2]
  ],
  n_both_high = intersection_matrix[
    pair_index
  ],
  n_either_high = union_matrix[
    pair_index
  ],
  Jaccard = jaccard_matrix[
    pair_index
  ],
  row.names = NULL
)

## ---------- 7. 网络绘图辅助函数 ----------
wrap_label <- function(x, width = 25L) {
  vapply(
    x,
    function(label) {
      paste(
        strwrap(label, width = width),
        collapse = "\n"
      )
    },
    character(1)
  )
}

make_network_plot <- function(
    members,
    ecosystem_name,
    k
) {
  J <- jaccard_matrix[
    members,
    members,
    drop = FALSE
  ]

  ## NA表示并集为0；作图时不添加该边
  adjacency <- J
  adjacency[!is.finite(adjacency)] <- 0
  adjacency[
    adjacency <= edge_display_cutoff
  ] <- 0
  diag(adjacency) <- 0

  ## 所有成员均保留，包括孤立节点
  graph <- igraph::graph_from_adjacency_matrix(
    adjacency,
    mode = "undirected",
    weighted = TRUE,
    diag = FALSE
  )

  node_names <- igraph::V(graph)$name
  n_nodes <- igraph::vcount(graph)
  n_edges <- igraph::ecount(graph)

  ## 布局仅用于显示，不参与 ecotype 分组
  set.seed(
    random_seed +
      k * 100L +
      match(ecosystem_name, names(module_colors))
  )

  if (n_nodes == 1L) {
    coordinates <- matrix(
      c(0, 0),
      nrow = 1
    )

  } else if (
    n_nodes == 2L ||
    n_edges == 0L
  ) {
    coordinates <- igraph::layout_in_circle(
      graph
    )

  } else {
    coordinates <- igraph::layout_with_fr(
      graph,
      weights = igraph::E(graph)$weight,
      niter = 2000
    )
  }

  ## 保持 x/y 同尺度，不把布局单独横向或纵向拉伸
  coordinates <- sweep(
    coordinates,
    2,
    colMeans(coordinates),
    "-"
  )

  coordinate_scale <- max(
    abs(coordinates)
  )

  if (
    is.finite(coordinate_scale) &&
    coordinate_scale > 0
  ) {
    coordinates <- coordinates /
      coordinate_scale
  }

  nodes <- data.frame(
    name = node_names,
    x = coordinates[, 1],
    y = coordinates[, 2],
    label = wrap_label(node_names),
    n_high_samples = unname(
      n_high[node_names]
    ),
    stringsAsFactors = FALSE
  )

  ## 提取实际显示的边
  edge_index <- which(
    upper.tri(adjacency) &
      adjacency > 0,
    arr.ind = TRUE
  )

  if (nrow(edge_index)) {
    edges <- data.frame(
      from = rownames(adjacency)[
        edge_index[, 1]
      ],
      to = colnames(adjacency)[
        edge_index[, 2]
      ],
      Jaccard = adjacency[
        edge_index
      ],
      stringsAsFactors = FALSE
    )

    from_index <- match(
      edges$from,
      nodes$name
    )

    to_index <- match(
      edges$to,
      nodes$name
    )

    edges$x <- nodes$x[from_index]
    edges$y <- nodes$y[from_index]
    edges$xend <- nodes$x[to_index]
    edges$yend <- nodes$y[to_index]

  } else {
    edges <- data.frame(
      from = character(),
      to = character(),
      Jaccard = numeric(),
      x = numeric(),
      y = numeric(),
      xend = numeric(),
      yend = numeric()
    )
  }

  node_color <- unname(
    module_colors[ecosystem_name]
  )

  plot <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        linewidth = Jaccard
      ),
      color = "#A6A6A6",
      alpha = 0.75,
      lineend = "round"
    ) +
    ggplot2::scale_linewidth_continuous(
      name = "Jaccard similarity",
      limits = c(0, 1),
      range = c(0, edge_width_max),
      breaks = c(0.1, 0.3, 0.5, 0.8)
    ) +
    ggplot2::geom_point(
      data = nodes,
      ggplot2::aes(x = x, y = y),
      shape = 21,
      fill = node_color,
      color = "#555555",
      stroke = 0.25,
      size = 4.5
    ) +
    ggrepel::geom_text_repel(
      data = nodes,
      ggplot2::aes(
        x = x,
        y = y,
        label = label
      ),
      color = "#202020",
      size = 2.8,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.25,
      min.segment.length = 0,
      segment.color = "#D0D0D0",
      segment.size = 0.2,
      seed = random_seed + k,
      max.time = 3
    ) +
    ggplot2::coord_equal(
      xlim = c(-1.65, 1.65),
      ylim = c(-1.65, 1.65),
      clip = "off"
    ) +
    ggplot2::labs(
      title = ecosystem_name,
      subtitle = paste0(
        n_nodes, " cell subsets; ",
        n_edges, " displayed edges"
      )
    ) +
    ggplot2::theme_void(
      base_size = 11
    ) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(
        color = node_color,
        face = "bold",
        size = 15,
        hjust = 0.5
      ),
      plot.subtitle = ggplot2::element_text(
        color = "#555555",
        size = 9,
        hjust = 0.5
      ),
      plot.margin = grid::unit(
        c(8, 12, 8, 12),
        "pt"
      ),
      legend.position = "bottom"
    )

  list(
    plot = plot,
    graph = graph,
    nodes = nodes,
    edges = edges
  )
}

## ---------- 8. 按 k 生成网络及汇总 ----------
networks_by_k <- list()
summary_by_k <- list()

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}

for (k in k_values) {
  res <- by_k[[paste0("k", k)]]

  grouping <- res$celltype_ecosystem

  if (
    is.null(names(grouping)) ||
    !setequal(
      names(grouping),
      colnames(proportions)
    )
  ) {
    stop(
      "k=", k,
      " 的 celltype 分组与比例矩阵不一致。"
    )
  }

  grouping <- grouping[
    colnames(proportions)
  ]

  eco_levels <- paste0(
    "E",
    seq_len(k)
  )

  if (
    anyNA(grouping) ||
    !all(grouping %in% eco_levels)
  ) {
    stop("k=", k, " 的 ecotype 标签异常。")
  }

  module_networks <- list()

  for (e in eco_levels) {
    members <- names(grouping)[
      grouping == e
    ]

    if (!length(members)) {
      stop("k=", k, "，", e, " 没有成员。")
    }

    network <- make_network_plot(
      members = members,
      ecosystem_name = e,
      k = k
    )

    module_networks[[e]] <- network

    ## 组内所有celltype对的Jaccard
    within_J <- jaccard_matrix[
      members,
      members,
      drop = FALSE
    ]

    within_values <- within_J[
      upper.tri(within_J)
    ]

    ## 该组成员与组外celltype的Jaccard
    other_members <- setdiff(
      colnames(proportions),
      members
    )

    between_values <- jaccard_matrix[
      members,
      other_members,
      drop = FALSE
    ]

    summary_by_k[[
      paste0("k", k, "_", e)
    ]] <- data.frame(
      k = k,
      ecosystem = e,
      n_celltypes = length(members),
      n_possible_within_pairs = choose(
        length(members),
        2
      ),
      n_defined_within_pairs = sum(
        is.finite(within_values)
      ),
      n_displayed_edges = nrow(
        network$edges
      ),
      n_isolated_nodes = sum(
        igraph::degree(
          network$graph
        ) == 0
      ),
      mean_within_Jaccard = safe_mean(
        within_values
      ),
      mean_between_Jaccard = safe_mean(
        between_values
      ),
      stringsAsFactors = FALSE
    )
  }

  networks_by_k[[
    paste0("k", k)
  ]] <- module_networks
}

network_summary <- do.call(
  rbind,
  summary_by_k
)

rownames(network_summary) <- NULL

## ---------- 9. 输出14页网络PDF ----------
network_pdf <- file.path(
  network_dir,
  "Ecotype_Jaccard_networks_k02-k15.pdf"
)

save_network_pdf <- function() {
  grDevices::pdf(
    network_pdf,
    width = pdf_width,
    height = pdf_height,
    onefile = TRUE,
    useDingbats = FALSE
  )

  device_id <- grDevices::dev.cur()

  on.exit({
    devices <- grDevices::dev.list()

    if (
      !is.null(devices) &&
      device_id %in% devices
    ) {
      grDevices::dev.off(
        which = device_id
      )
    }
  }, add = TRUE)

  for (k in k_values) {
    network_list <- networks_by_k[[
      paste0("k", k)
    ]]

    plots <- lapply(
      network_list,
      function(x) x$plot
    )

    ## 空位留白，保持所有网络面板的尺寸一致
    n_empty <- network_ncol *
      network_nrow -
      length(plots)

    if (n_empty > 0L) {
      for (i in seq_len(n_empty)) {
        plots[[length(plots) + 1L]] <-
          patchwork::plot_spacer()
      }
    }

    page <- patchwork::wrap_plots(
      plots,
      ncol = network_ncol,
      nrow = network_nrow,
      guides = "collect"
    ) +
      patchwork::plot_annotation(
        title = paste0(
          "TME cell-subset co-occurrence networks | k = ",
          k
        ),
        subtitle = paste0(
          nrow(proportions),
          " orig.ident samples; ",
          "high relative abundance: z-score > ",
          high_abundance_cutoff,
          "; edge width proportional to Jaccard"
        ),
        theme = ggplot2::theme(
          plot.title = ggplot2::element_text(
            size = 20,
            face = "bold"
          ),
          plot.subtitle = ggplot2::element_text(
            size = 12
          )
        )
      )

    page <- page &
      ggplot2::theme(
        legend.position = "bottom"
      )

    print(page)

    cat(
      "网络图完成：",
      k - 1L,
      "/14页；k=",
      k,
      "\n",
      sep = ""
    )
  }
}

save_network_pdf()

## ---------- 10. 保存结果RDS ----------
## 保留Jaccard、交集/并集、网络对象、节点及边表
jaccard_result <- list(
  sample_id_column = "orig.ident",

  parameters = list(
    high_abundance_definition =
      "column-wise z-score of sample-celltype proportions > cutoff",
    high_abundance_cutoff =
      high_abundance_cutoff,
    edge_display_cutoff =
      edge_display_cutoff,
    n_samples =
      nrow(proportions),
    n_celltypes =
      ncol(proportions),
    undefined_Jaccard =
      "NA when neither celltype exceeds the threshold in any sample"
  ),

  sample_ids = rownames(proportions),
  module_colors = module_colors,

  scaled_proportions =
    scaled_proportions,

  high_abundance =
    high_abundance,

  n_high_samples_per_celltype =
    n_high,

  intersection_counts =
    intersection_matrix,

  union_counts =
    union_matrix,

  Jaccard =
    jaccard_matrix,

  pairwise_results =
    pairwise_results,

  network_summary =
    network_summary,

  networks_by_k =
    networks_by_k
)

result_rds <- file.path(
  network_dir,
  "Ecotype_Jaccard_results_k02-k15.rds"
)

saveRDS(
  jaccard_result,
  result_rds
)

## ---------- 11. 查看结果 ----------
cat(
  "\n========== 完成 ==========\n",
  "网络图：",
  normalizePath(network_pdf),
  "\n结果RDS：",
  normalizePath(result_rds),
  "\n",
  sep = ""
)

## 例如查看 k=6 的网络汇总
print(
  network_summary[
    network_summary$k == 6,
    ,
    drop = FALSE
  ],
  row.names = FALSE
)

## 例如查看某两个celltype的Jaccard：
## jaccard_result$Jaccard["celltype_A", "celltype_B"]
