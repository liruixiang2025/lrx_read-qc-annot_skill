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

compute_auto_pt <- function(n_cells, cfg) {
  ref_n <- to_num(cfg_get(cfg, "auto_pt_ref_n", "5000"), 5000)
  ref_size <- to_num(cfg_get(cfg, "auto_pt_ref_size", "0.42"), 0.42)
  exponent <- to_num(cfg_get(cfg, "auto_pt_exponent", "0.45"), 0.45)
  min_size <- to_num(cfg_get(cfg, "auto_pt_min", "0.12"), 0.12)
  max_size <- to_num(cfg_get(cfg, "auto_pt_max", "0.75"), 0.75)
  pt_multiplier <- to_num(cfg_get(cfg, "point_size_multiplier", "1.5"), 1.5)
  raw <- ref_size * (ref_n / n_cells) ^ exponent * pt_multiplier
  clamp_num(raw, min_size, max_size)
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
  stop("UMAP columns not found.")
}

load_python_csv <- function(metadata_csv, umap_csv, cluster_col) {
  metadata <- read.csv(metadata_csv, check.names = FALSE, stringsAsFactors = FALSE)
  umap <- read.csv(umap_csv, check.names = FALSE, stringsAsFactors = FALSE)
  metadata <- normalize_cell_id(metadata)
  umap <- normalize_cell_id(umap)
  umap <- normalize_umap_cols(umap)
  merged <- merge(
    umap[, c("cell_id", "UMAP_1", "UMAP_2")],
    metadata[, c("cell_id", cluster_col)],
    by = "cell_id",
    all = FALSE
  )
  colnames(merged)[colnames(merged) == cluster_col] <- "Cluster"
  merged
}

sub_or_expand <- function(df, target_n, jitter_factor = 0.002) {
  n0 <- nrow(df)
  if (n0 == target_n) {
    return(df)
  }
  if (n0 > target_n) {
    idx <- sample(seq_len(n0), target_n, replace = FALSE)
    return(df[idx, , drop = FALSE])
  }

  idx <- sample(seq_len(n0), target_n, replace = TRUE)
  out <- df[idx, , drop = FALSE]
  rx <- diff(range(df$UMAP_1))
  ry <- diff(range(df$UMAP_2))
  sx <- max(rx, 1e-6) * jitter_factor
  sy <- max(ry, 1e-6) * jitter_factor
  out$UMAP_1 <- out$UMAP_1 + stats::rnorm(target_n, sd = sx)
  out$UMAP_2 <- out$UMAP_2 + stats::rnorm(target_n, sd = sy)
  out
}

reorder_points_by_cluster_size <- function(df, rare_on_top = FALSE) {
  if (!rare_on_top || !("Cluster" %in% colnames(df))) {
    return(df)
  }
  cluster_sizes <- table(df$Cluster)
  size_map <- as.integer(cluster_sizes)
  names(size_map) <- names(cluster_sizes)
  df$..cluster_n <- size_map[as.character(df$Cluster)]
  df <- df[order(df$..cluster_n, decreasing = TRUE), , drop = FALSE]
  df$..cluster_n <- NULL
  df
}

plot_one <- function(df, pt_size, title_txt, out_file, width = 4, height = 4, dpi = 300, rare_on_top = TRUE) {
  df <- reorder_points_by_cluster_size(df, rare_on_top = rare_on_top)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
    ggplot2::geom_point(size = pt_size, shape = 16, stroke = 0, alpha = 1) +
    ggplot2::theme_void() +
    ggplot2::theme(
      aspect.ratio = 1,
      legend.position = "none",
      plot.title = ggplot2::element_text(size = 10, hjust = 0.5)
    ) +
    ggplot2::ggtitle(title_txt)
  ggplot2::ggsave(out_file, p, width = width, height = height, dpi = dpi, bg = "white")
}

main <- function() {
  args <- parse_cli(commandArgs(trailingOnly = TRUE))
  params_path <- if (!is.null(args$params)) args$params else "references/umap_plot_params.txt"
  params_path <- normalizePath(params_path, winslash = "/", mustWork = FALSE)
  params_dir <- dirname(params_path)
  cfg <- read_params(params_path)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Missing package ggplot2.")
  }
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("Missing package patchwork.")
  }

  metadata_csv <- resolve_cfg_path(cfg_get(cfg, "metadata_csv", "cell_metadata.csv"), params_dir)
  umap_csv <- resolve_cfg_path(cfg_get(cfg, "umap_csv", "umap_coordinates.csv"), params_dir)
  cluster_col <- cfg_get(cfg, "cluster_col", "cell_type_annot")
  out_dir <- resolve_cfg_path(cfg_get(cfg, "benchmark_output_dir", "./ptsize_benchmark"), params_dir)
  plot_minor_classes_on_top <- tolower(cfg_get(cfg, "plot_minor_classes_on_top", "true")) %in% c("1", "true", "yes", "y", "on")
  target_cells <- trimws(strsplit(cfg_get(cfg, "benchmark_target_cells", "5000,10000,20000,50000"), ",", fixed = TRUE)[[1]])
  target_cells <- as.integer(target_cells[target_cells != ""])
  if (length(target_cells) == 0) {
    target_cells <- c(5000, 10000, 20000, 50000)
  }
  candidate_sizes <- trimws(strsplit(cfg_get(cfg, "benchmark_candidate_ptsize", "0.16,0.22,0.30,0.38,0.46,0.55,0.63"), ",", fixed = TRUE)[[1]])
  candidate_sizes <- as.numeric(candidate_sizes[candidate_sizes != ""])
  candidate_sizes <- candidate_sizes[!is.na(candidate_sizes)]
  if (length(candidate_sizes) == 0) {
    candidate_sizes <- c(0.16, 0.22, 0.30, 0.38, 0.46, 0.55, 0.63)
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  df0 <- load_python_csv(metadata_csv, umap_csv, cluster_col)
  df0$Cluster <- as.factor(as.character(df0$Cluster))

  summary_rows <- list()
  auto_panels <- list()

  for (target_n in target_cells) {
    df_t <- sub_or_expand(df0, target_n)
    auto_pt <- compute_auto_pt(target_n, cfg)
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      target_cells = target_n,
      auto_point_size = auto_pt,
      stringsAsFactors = FALSE
    )

    for (pt in candidate_sizes) {
      out_png <- file.path(out_dir, paste0("target_", target_n, "_pt_", gsub("\\.", "_", sprintf("%.2f", pt)), ".png"))
      title_txt <- paste0("target=", target_n, "  pt=", sprintf("%.2f", pt))
      plot_one(df_t, pt, title_txt, out_png, width = 3.3, height = 3.3, dpi = 250, rare_on_top = plot_minor_classes_on_top)
    }

    auto_png <- file.path(out_dir, paste0("target_", target_n, "_auto.png"))
    auto_title <- paste0("target=", target_n, "  auto_pt=", sprintf("%.3f", auto_pt))
    plot_one(df_t, auto_pt, auto_title, auto_png, width = 3.3, height = 3.3, dpi = 250, rare_on_top = plot_minor_classes_on_top)
    df_auto <- reorder_points_by_cluster_size(df_t, rare_on_top = plot_minor_classes_on_top)
    auto_panels[[length(auto_panels) + 1]] <- ggplot2::ggplot(df_auto, ggplot2::aes(x = UMAP_1, y = UMAP_2, color = Cluster)) +
      ggplot2::geom_point(size = auto_pt, shape = 16, stroke = 0, alpha = 1) +
      ggplot2::theme_void() +
      ggplot2::theme(aspect.ratio = 1, legend.position = "none") +
      ggplot2::ggtitle(auto_title)
  }

  summary_df <- do.call(rbind, summary_rows)
  write.csv(summary_df, file.path(out_dir, "ptsize_auto_recommendation_5k_50k.csv"), row.names = FALSE)

  panel <- patchwork::wrap_plots(auto_panels, ncol = 2)
  ggplot2::ggsave(
    filename = file.path(out_dir, "ptsize_auto_panel_5k_50k.png"),
    plot = panel,
    width = 8,
    height = 8,
    dpi = 250,
    bg = "white"
  )

  message("[OK] Benchmark outputs: ", normalizePath(out_dir))
}

main()
