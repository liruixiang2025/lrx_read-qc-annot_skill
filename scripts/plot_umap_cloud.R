#!/usr/bin/env Rscript

parse_cli <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[[i]]
    if (!startsWith(key, "--")) {
      stop(paste("Invalid argument:", key))
    }
    key <- sub("^--", "", key)
    if (i == length(args)) {
      stop(paste("Missing value for --", key, sep = ""))
    }
    out[[key]] <- args[[i + 1]]
    i <- i + 2
  }
  out
}

read_params <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  cfg <- list()
  for (line in lines) {
    line <- trimws(line)
    if (line == "" || startsWith(line, "#") || !grepl("=", line, fixed = TRUE)) {
      next
    }
    kv <- strsplit(line, "=", fixed = TRUE)[[1]]
    key <- trimws(kv[[1]])
    val <- trimws(paste(kv[-1], collapse = "="))
    if (val == "") {
      val <- ""
    } else {
      parts <- strsplit(val, "#", fixed = TRUE)[[1]]
      if (length(parts) > 0) {
        val <- trimws(parts[[1]])
      } else {
        val <- ""
      }
    }
    cfg[[key]] <- val
  }
  cfg
}

cfg_get <- function(cfg, key, default = "") {
  if (!is.null(cfg[[key]]) && cfg[[key]] != "") {
    return(cfg[[key]])
  }
  default
}

to_bool <- function(x, default = FALSE) {
  if (is.null(x) || x == "") {
    return(default)
  }
  tolower(trimws(x)) %in% c("1", "true", "yes", "y", "on")
}

to_num <- function(x, default) {
  if (is.null(x) || x == "") {
    return(default)
  }
  suppressWarnings(as.numeric(x))
}

clamp_num <- function(x, low, high) {
  max(low, min(high, x))
}

is_abs_path <- function(path_str) {
  grepl("^(/|[A-Za-z]:[/\\\\])", path_str)
}

resolve_cfg_path <- function(path_str, base_dir) {
  if (is.null(path_str) || trimws(path_str) == "") {
    return("")
  }
  p <- trimws(path_str)
  if (is_abs_path(p)) {
    return(p)
  }
  normalizePath(file.path(base_dir, p), winslash = "/", mustWork = FALSE)
}

normalize_cell_id <- function(df) {
  if ("cell_id" %in% colnames(df)) {
    return(df)
  }
  colnames(df)[1] <- "cell_id"
  df
}

normalize_umap_cols <- function(df) {
  cands <- list(
    c("UMAP1", "UMAP2"),
    c("UMAP_1", "UMAP_2"),
    c("umap_1", "umap_2"),
    c("umap1", "umap2")
  )
  for (pair in cands) {
    if (all(pair %in% colnames(df))) {
      colnames(df)[colnames(df) == pair[1]] <- "UMAP_1"
      colnames(df)[colnames(df) == pair[2]] <- "UMAP_2"
      return(df)
    }
  }
  stop("UMAP columns not found. Expect one of: UMAP1/UMAP2, UMAP_1/UMAP_2, umap_1/umap_2.")
}

load_python_csv <- function(metadata_csv, umap_csv, cluster_col) {
  metadata <- read.csv(metadata_csv, check.names = FALSE, stringsAsFactors = FALSE)
  umap <- read.csv(umap_csv, check.names = FALSE, stringsAsFactors = FALSE)
  metadata <- normalize_cell_id(metadata)
  umap <- normalize_cell_id(umap)
  umap <- normalize_umap_cols(umap)

  if (!(cluster_col %in% colnames(metadata))) {
    stop(paste("cluster_col not found in metadata:", cluster_col))
  }

  merged <- merge(
    umap[, c("cell_id", "UMAP_1", "UMAP_2")],
    metadata[, c("cell_id", cluster_col)],
    by = "cell_id",
    all = FALSE
  )
  colnames(merged)[colnames(merged) == cluster_col] <- "Cluster"
  merged
}

load_seurat_rds <- function(rds_path, reduction, cluster_col) {
  if (!requireNamespace("Seurat", quietly = TRUE)) {
    stop("Seurat is required for input_mode=seurat_rds. Install Seurat in this env.")
  }
  obj <- readRDS(rds_path)
  emb <- Seurat::Embeddings(obj, reduction = reduction)
  meta <- obj@meta.data
  if (!(cluster_col %in% colnames(meta))) {
    stop(paste("cluster_col not found in Seurat meta.data:", cluster_col))
  }
  df <- data.frame(
    cell_id = rownames(emb),
    UMAP_1 = emb[, 1],
    UMAP_2 = emb[, 2],
    Cluster = meta[rownames(emb), cluster_col],
    stringsAsFactors = FALSE
  )
  df
}

choose_colors <- function(cluster_vec, palette_colors) {
  default_cols <- c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
    "#A65628", "#F781BF", "#999999", "#66C2A5", "#FC8D62",
    "#8DA0CB", "#E78AC3", "#A6D854"
  )
  cols <- default_cols
  if (!is.null(palette_colors) && trimws(palette_colors) != "") {
    cols <- trimws(strsplit(palette_colors, ",", fixed = TRUE)[[1]])
    cols <- cols[cols != ""]
  }

  lv <- unique(as.character(cluster_vec))
  if (length(cols) < length(lv)) {
    extra <- grDevices::hcl.colors(length(lv) - length(cols), palette = "Dark 3")
    cols <- c(cols, extra)
  }
  setNames(cols[seq_along(lv)], lv)
}

save_plot <- function(plot_obj, path, width, height, dpi) {
  ggplot2::ggsave(filename = path, plot = plot_obj, width = width, height = height, dpi = dpi, bg = "white")
}

compute_point_size <- function(n_cells, cfg) {
  point_size_mode <- tolower(cfg_get(cfg, "point_size_mode", "auto"))
  pt_multiplier <- to_num(cfg_get(cfg, "point_size_multiplier", "1.5"), 1.5)
  if (point_size_mode == "fixed") {
    base_size <- to_num(cfg_get(cfg, "point_size", "0.3"), 0.3)
    return(list(
      value = base_size * pt_multiplier,
      mode = "fixed",
      formula = paste0("point_size * ", pt_multiplier)
    ))
  }

  ref_n <- to_num(cfg_get(cfg, "auto_pt_ref_n", "5000"), 5000)
  ref_size <- to_num(cfg_get(cfg, "auto_pt_ref_size", "0.42"), 0.42)
  exponent <- to_num(cfg_get(cfg, "auto_pt_exponent", "0.45"), 0.45)
  min_size <- to_num(cfg_get(cfg, "auto_pt_min", "0.12"), 0.12)
  max_size <- to_num(cfg_get(cfg, "auto_pt_max", "0.75"), 0.75)

  raw_size <- ref_size * (ref_n / n_cells) ^ exponent * pt_multiplier
  size <- clamp_num(raw_size, min_size, max_size)
  formula <- paste0(
    "clamp(",
    ref_size, " * (", ref_n, "/n)^", exponent, " * ", pt_multiplier,
    ", ", min_size, ", ", max_size, ")"
  )
  list(value = size, mode = "auto", formula = formula)
}

reorder_points_by_cluster_size <- function(df, rare_on_top = FALSE) {
  if (!rare_on_top || !("Cluster" %in% colnames(df))) {
    return(df)
  }
  cluster_sizes <- table(df$Cluster)
  size_map <- as.integer(cluster_sizes)
  names(size_map) <- names(cluster_sizes)
  df$..cluster_n <- size_map[as.character(df$Cluster)]
  # Plot abundant classes first; rare classes later so they are on top.
  df <- df[order(df$..cluster_n, decreasing = TRUE), , drop = FALSE]
  df$..cluster_n <- NULL
  df
}

main <- function() {
  args <- parse_cli(commandArgs(trailingOnly = TRUE))
  params_path <- if (!is.null(args$params)) args$params else "references/umap_plot_params.txt"
  params_path <- normalizePath(params_path, winslash = "/", mustWork = FALSE)
  params_dir <- dirname(params_path)
  cfg <- read_params(params_path)

  input_mode <- cfg_get(cfg, "input_mode", "python_csv")
  output_dir <- resolve_cfg_path(cfg_get(cfg, "output_dir", "."), params_dir)
  output_prefix <- cfg_get(cfg, "output_prefix", "umap_cloud")
  cluster_col <- cfg_get(cfg, "cluster_col", "cell_type_annot")
  facet_label <- cfg_get(cfg, "facet_label", "")
  palette_colors <- cfg_get(cfg, "palette_colors", "")

  point_alpha <- to_num(cfg_get(cfg, "point_alpha", "1.0"), 1.0)
  legend_ncol <- as.integer(to_num(cfg_get(cfg, "legend_ncol", "2"), 2))
  plot_width <- to_num(cfg_get(cfg, "plot_width", "2"), 2)
  plot_height <- to_num(cfg_get(cfg, "plot_height", "2"), 2)
  legend_width <- to_num(cfg_get(cfg, "legend_width", "2"), 2)
  legend_height <- to_num(cfg_get(cfg, "legend_height", "2"), 2)
  dpi <- as.integer(to_num(cfg_get(cfg, "dpi", "600"), 600))
  output_format <- tolower(cfg_get(cfg, "output_format", "pdf"))
  show_legend_on_map <- to_bool(cfg_get(cfg, "show_legend_on_map", "false"), FALSE)
  save_legend <- to_bool(cfg_get(cfg, "save_legend", "true"), TRUE)
  plot_minor_classes_on_top <- to_bool(cfg_get(cfg, "plot_minor_classes_on_top", "true"), TRUE)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Missing package ggplot2.")
  }
  if (!requireNamespace("cowplot", quietly = TRUE)) {
    stop("Missing package cowplot.")
  }
  if (!requireNamespace("grid", quietly = TRUE)) {
    stop("Missing package grid.")
  }

  if (input_mode == "python_csv") {
    metadata_csv <- resolve_cfg_path(cfg_get(cfg, "metadata_csv", "cell_metadata.csv"), params_dir)
    umap_csv <- resolve_cfg_path(cfg_get(cfg, "umap_csv", "umap_coordinates.csv"), params_dir)
    df <- load_python_csv(metadata_csv, umap_csv, cluster_col)
  } else if (input_mode == "seurat_rds") {
    seurat_rds_path <- resolve_cfg_path(cfg_get(cfg, "seurat_rds_path", ""), params_dir)
    reduction <- cfg_get(cfg, "seurat_reduction", "umap")
    if (seurat_rds_path == "") {
      stop("seurat_rds_path is required when input_mode=seurat_rds")
    }
    df <- load_seurat_rds(seurat_rds_path, reduction, cluster_col)
  } else {
    stop("input_mode must be one of: python_csv, seurat_rds")
  }

  if (nrow(df) == 0) {
    stop("No rows available for plotting.")
  }
  n_cells <- nrow(df)
  pt <- compute_point_size(n_cells, cfg)
  point_size <- pt$value

  df$Cluster <- as.factor(as.character(df$Cluster))
  df <- reorder_points_by_cluster_size(df, rare_on_top = plot_minor_classes_on_top)
  if (facet_label == "") {
    df$label <- ""
  } else {
    df$label <- facet_label
  }
  color_map <- choose_colors(df$Cluster, palette_colors)

  base <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
    ggplot2::geom_point(size = point_size, shape = 16, stroke = 0, alpha = point_alpha) +
    ggplot2::scale_color_manual(values = color_map) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      plot.background = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(
        colour = "black",
        linewidth = 0.3,
        arrow = grid::arrow(length = grid::unit(0.1, "cm"))
      ),
      strip.background = ggplot2::element_rect(fill = "white", color = NA),
      strip.placement = "outside",
      strip.text = ggplot2::element_text(size = 8),
      legend.position = if (show_legend_on_map) "right" else "none",
      aspect.ratio = 1
    ) +
    ggplot2::scale_x_continuous(limits = c(min(df$UMAP_1), max(df$UMAP_1))) +
    ggplot2::scale_y_continuous(limits = c(min(df$UMAP_2), max(df$UMAP_2)))

  if (facet_label != "") {
    base <- base + ggplot2::facet_grid(~label)
  }

  legend_plot <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
    ggplot2::geom_point(size = 0.01, shape = 16, stroke = 0) +
    ggplot2::theme_void() +
    ggplot2::scale_color_manual(values = color_map, name = "") +
    ggplot2::theme(
      aspect.ratio = 1,
      legend.position = "bottom",
      legend.text = ggplot2::element_text(size = 5),
      legend.spacing.y = grid::unit(0, "cm"),
      legend.key.height = grid::unit(0, "cm"),
      legend.box.spacing = grid::unit(0, "cm")
    ) +
    ggplot2::guides(color = ggplot2::guide_legend(
      ncol = legend_ncol,
      override.aes = list(size = 2, alpha = 1)
    ))

  legend_grob <- cowplot::get_legend(legend_plot)

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  map_pdf <- file.path(output_dir, paste0(output_prefix, "_map.pdf"))
  map_png <- file.path(output_dir, paste0(output_prefix, "_map.png"))
  legend_pdf <- file.path(output_dir, paste0(output_prefix, "_legend.pdf"))
  legend_png <- file.path(output_dir, paste0(output_prefix, "_legend.png"))

  if (output_format %in% c("pdf", "both")) {
    save_plot(base, map_pdf, plot_width, plot_height, dpi)
    if (save_legend) {
      save_plot(legend_grob, legend_pdf, legend_width, legend_height, dpi)
    }
  }
  if (output_format %in% c("png", "both")) {
    save_plot(base, map_png, plot_width, plot_height, dpi)
    if (save_legend) {
      save_plot(legend_grob, legend_png, legend_width, legend_height, dpi)
    }
  }

  meta_out <- file.path(output_dir, paste0(output_prefix, "_plot_meta.txt"))
  writeLines(
    c(
      paste0("n_cells = ", n_cells),
      paste0("point_size_mode = ", pt$mode),
      paste0("point_size_used = ", signif(point_size, 5)),
      paste0("point_size_formula = ", pt$formula),
      paste0("plot_minor_classes_on_top = ", plot_minor_classes_on_top),
      paste0("point_alpha = ", point_alpha),
      paste0("plot_width = ", plot_width),
      paste0("plot_height = ", plot_height),
      paste0("dpi = ", dpi)
    ),
    con = meta_out
  )

  message(
    "[INFO] n_cells=", n_cells,
    ", point_size_mode=", pt$mode,
    ", point_size_used=", signif(point_size, 5),
    ", plot_minor_classes_on_top=", plot_minor_classes_on_top
  )
  message("[OK] UMAP plotting completed: ", normalizePath(output_dir))
}

main()
