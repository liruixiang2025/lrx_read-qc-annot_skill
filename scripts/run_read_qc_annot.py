#!/usr/bin/env python3
"""
End-to-end scRNA-seq read/QC/marker-annotation workflow using Scanpy.
Support single sample or multi-sample merge from an input directory.
"""

import argparse
import re
from pathlib import Path


DEFAULTS = {
    "input_format": "auto",
    "input_file_pattern": "*.h5",
    "merge_samples": True,
    "merge_join": "outer",
    "sample_id_from_filename": True,
    "species": "human",
    "sample_id": "",
    "min_genes": 200,
    "max_genes": 8000,
    "min_counts": 500,
    "max_counts": 60000,
    "max_mito_pct": 20.0,
    "max_hb_pct": 5.0,
    "min_cells_per_gene": 3,
    "normalize_target_sum": 10000.0,
    "n_top_hvg": 2000,
    "hvg_batch_key": "sample_id",
    "scale_data": False,
    "scale_max_value": 10.0,
    "n_pcs": 30,
    "n_neighbors": 15,
    "leiden_resolution": 0.8,
    "run_umap": True,
    "annotation_min_score": 0.15,
    "force_no_unknown": True,
    "unknown_label": "Unknown",
    "unknown_reassign_method": "umap_knn",
    "unknown_reassign_k": 25,
    "unknown_reassign_pca_dims": 15,
    "unknown_reassign_weighted": True,
    "random_state": 0,
    "markers_file": "",
}

INT_KEYS = {
    "min_genes",
    "max_genes",
    "min_counts",
    "max_counts",
    "min_cells_per_gene",
    "n_top_hvg",
    "n_pcs",
    "n_neighbors",
    "random_state",
    "unknown_reassign_k",
    "unknown_reassign_pca_dims",
}

FLOAT_KEYS = {
    "max_mito_pct",
    "max_hb_pct",
    "normalize_target_sum",
    "scale_max_value",
    "leiden_resolution",
    "annotation_min_score",
}

BOOL_KEYS = {
    "merge_samples",
    "sample_id_from_filename",
    "scale_data",
    "run_umap",
    "force_no_unknown",
    "unknown_reassign_weighted",
}


def _str_to_bool(value):
    return str(value).strip().lower() in {"1", "true", "yes", "y", "on"}


def _normalize_nullable_str(value):
    if value is None:
        return ""
    out = str(value).strip()
    if out.lower() in {"", "none", "null", "na", "n/a"}:
        return ""
    return out


def parse_params_txt(path):
    config = dict(DEFAULTS)
    if not path:
        return config

    params_path = Path(path).resolve()
    if not params_path.exists():
        raise FileNotFoundError(f"Parameter file not found: {params_path}")

    for raw_line in params_path.read_text(encoding="utf-8").splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.split("#", 1)[0].strip()
        if key in INT_KEYS:
            config[key] = int(value)
        elif key in FLOAT_KEYS:
            config[key] = float(value)
        elif key in BOOL_KEYS:
            config[key] = _str_to_bool(value)
        else:
            config[key] = value
    return config


def infer_input_format(input_path, configured):
    if configured and configured != "auto":
        return configured
    p = Path(input_path)
    if p.is_dir():
        if (p / "matrix.mtx").exists() or (p / "matrix.mtx.gz").exists():
            return "10x_mtx"
        return "directory"
    suffix = p.suffix.lower()
    if suffix == ".h5ad":
        return "h5ad"
    if suffix in {".h5", ".hdf5"}:
        return "10x_h5"
    raise ValueError(
        f"Cannot infer input format from path: {input_path}. "
        "Set input_format in params file."
    )


def read_single(sc, data_path, input_format):
    if input_format == "10x_mtx":
        adata = sc.read_10x_mtx(str(data_path), var_names="gene_symbols", cache=False)
    elif input_format == "10x_h5":
        adata = sc.read_10x_h5(str(data_path))
    elif input_format == "h5ad":
        adata = sc.read_h5ad(str(data_path))
    else:
        raise ValueError(f"Unsupported input_format: {input_format}")
    adata.var_names_make_unique()
    return adata


def _resolve_directory_files(directory_path, cfg):
    if (directory_path / "matrix.mtx").exists() or (directory_path / "matrix.mtx.gz").exists():
        return []

    raw_pattern = _normalize_nullable_str(cfg.get("input_file_pattern", "*.h5"))
    patterns = [p.strip() for p in re.split(r"[;,]", raw_pattern) if p.strip()]
    if not patterns:
        patterns = ["*.h5"]

    files = []
    for pattern in patterns:
        files.extend([p for p in directory_path.glob(pattern) if p.is_file()])
    if not files:
        for pattern in patterns:
            files.extend([p for p in directory_path.rglob(pattern) if p.is_file()])

    uniq = {}
    for p in files:
        uniq[str(p.resolve())] = p.resolve()
    return [uniq[k] for k in sorted(uniq.keys())]


def _assign_single_sample_id(adata, cfg, fallback_name):
    sid = _normalize_nullable_str(cfg.get("sample_id", ""))
    if cfg.get("sample_id_from_filename", True):
        sid = fallback_name if not sid else sid
    elif not sid:
        sid = fallback_name
    adata.obs["sample_id"] = sid


def _make_unique_name(name, seen):
    if name not in seen:
        seen.add(name)
        return name
    idx = 2
    while f"{name}_{idx}" in seen:
        idx += 1
    uniq = f"{name}_{idx}"
    seen.add(uniq)
    return uniq


def read_data(sc, anndata, input_path, cfg):
    data_path = Path(input_path).resolve()
    configured_format = _normalize_nullable_str(cfg.get("input_format", "auto")) or "auto"
    inferred = infer_input_format(data_path, configured_format)

    if data_path.is_file() or inferred == "10x_mtx":
        single_fmt = inferred if inferred != "directory" else configured_format
        adata = read_single(sc, data_path, single_fmt)
        fallback_name = data_path.stem if data_path.is_file() else data_path.name
        _assign_single_sample_id(adata, cfg, fallback_name)
        return adata

    if not data_path.is_dir():
        raise FileNotFoundError(f"Input path not found: {data_path}")

    input_files = _resolve_directory_files(data_path, cfg)
    if not input_files:
        raise ValueError(
            f"No input files found under {data_path}. "
            "Adjust input_file_pattern or provide a direct file path."
        )

    if len(input_files) == 1 and not cfg.get("merge_samples", True):
        fmt = infer_input_format(input_files[0], configured_format)
        adata = read_single(sc, input_files[0], fmt)
        _assign_single_sample_id(adata, cfg, input_files[0].stem)
        return adata

    adatas = []
    seen_sample_ids = set()
    for file_path in input_files:
        fmt = infer_input_format(file_path, configured_format)
        adata_i = read_single(sc, file_path, fmt)
        sid = file_path.stem if cfg.get("sample_id_from_filename", True) else _normalize_nullable_str(cfg.get("sample_id", ""))
        if not sid:
            sid = file_path.stem
        sid = _make_unique_name(sid, seen_sample_ids)
        adata_i.obs_names = [f"{sid}_{cell}" for cell in adata_i.obs_names]
        adata_i.obs["sample_id"] = sid
        adatas.append(adata_i)

    merge_join = str(cfg.get("merge_join", "outer")).strip().lower()
    if merge_join not in {"outer", "inner"}:
        raise ValueError("merge_join must be 'outer' or 'inner'.")

    merged = anndata.concat(adatas, join=merge_join, merge="same", index_unique=None)
    merged.var_names_make_unique()
    return merged


def add_qc_flags(adata, species):
    genes = adata.var_names.astype(str)
    if species.lower() == "mouse":
        mt_mask = genes.str.startswith(("mt-", "MT-"))
        hb_mask = genes.str.match(r"^Hb[ab].*", na=False)
    else:
        mt_mask = genes.str.upper().str.startswith("MT-")
        hb_mask = genes.str.upper().str.match(r"^HB[ABDEGMQZ].*", na=False)

    adata.var["mt"] = mt_mask
    adata.var["hb"] = hb_mask


def _sample_counts(adata):
    if "sample_id" not in adata.obs:
        return {}
    counts = adata.obs["sample_id"].value_counts()
    return {str(k): int(v) for k, v in counts.items()}


def run_qc(sc, adata, cfg):
    before_cells = int(adata.n_obs)
    before_genes = int(adata.n_vars)
    before_by_sample = _sample_counts(adata)

    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "hb"], inplace=True, log1p=False)

    if cfg["min_genes"] > 0:
        sc.pp.filter_cells(adata, min_genes=cfg["min_genes"])
    if cfg["min_counts"] > 0:
        sc.pp.filter_cells(adata, min_counts=cfg["min_counts"])
    if cfg["max_genes"] > 0:
        adata = adata[adata.obs["n_genes_by_counts"] <= cfg["max_genes"]].copy()
    if cfg["max_counts"] > 0:
        adata = adata[adata.obs["total_counts"] <= cfg["max_counts"]].copy()
    if cfg["max_mito_pct"] >= 0 and "pct_counts_mt" in adata.obs:
        adata = adata[adata.obs["pct_counts_mt"] <= cfg["max_mito_pct"]].copy()
    if cfg["max_hb_pct"] >= 0 and "pct_counts_hb" in adata.obs:
        adata = adata[adata.obs["pct_counts_hb"] <= cfg["max_hb_pct"]].copy()
    if cfg["min_cells_per_gene"] > 0:
        sc.pp.filter_genes(adata, min_cells=cfg["min_cells_per_gene"])

    after_cells = int(adata.n_obs)
    after_genes = int(adata.n_vars)
    after_by_sample = _sample_counts(adata)

    qc_summary = {
        "cells_before": before_cells,
        "cells_after": after_cells,
        "genes_before": before_genes,
        "genes_after": after_genes,
        "n_samples": len(before_by_sample) if before_by_sample else 1,
    }
    return adata, qc_summary, before_by_sample, after_by_sample


def preprocess(sc, adata, cfg):
    sc.pp.normalize_total(adata, target_sum=cfg["normalize_target_sum"])
    sc.pp.log1p(adata)

    hvg_kwargs = {}
    hvg_batch_key = _normalize_nullable_str(cfg.get("hvg_batch_key", ""))
    if hvg_batch_key and hvg_batch_key in adata.obs.columns:
        hvg_kwargs["batch_key"] = hvg_batch_key
    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=cfg["n_top_hvg"],
        flavor="seurat",
        **hvg_kwargs,
    )
    if "highly_variable" in adata.var:
        adata = adata[:, adata.var["highly_variable"]].copy()

    if cfg.get("scale_data", False):
        sc.pp.scale(adata, max_value=cfg["scale_max_value"])

    sc.tl.pca(adata, svd_solver="arpack", random_state=cfg["random_state"])
    sc.pp.neighbors(
        adata,
        n_neighbors=cfg["n_neighbors"],
        n_pcs=cfg["n_pcs"],
        random_state=cfg["random_state"],
    )
    sc.tl.leiden(
        adata,
        resolution=cfg["leiden_resolution"],
        random_state=cfg["random_state"],
    )
    if cfg["run_umap"]:
        sc.tl.umap(adata, random_state=cfg["random_state"])
    return adata


def load_markers(pd, marker_path):
    marker_df = pd.read_csv(marker_path, sep="\t")
    if {"cell_type", "gene"}.issubset(marker_df.columns):
        grouped = marker_df.groupby("cell_type")["gene"].apply(list).to_dict()
    elif {"cell_type", "markers"}.issubset(marker_df.columns):
        grouped = {}
        for _, row in marker_df.iterrows():
            ct = str(row["cell_type"]).strip()
            markers = [
                g.strip()
                for g in re.split(r"[;,]", str(row["markers"]))
                if g.strip()
            ]
            grouped.setdefault(ct, []).extend(markers)
    else:
        raise ValueError("Marker TSV must contain [cell_type,gene] or [cell_type,markers].")
    cleaned = {}
    for cell_type, genes in grouped.items():
        uniq = []
        seen = set()
        for g in genes:
            if g not in seen:
                uniq.append(g)
                seen.add(g)
        cleaned[cell_type] = uniq
    return cleaned


def _weighted_majority_vote(np, query_dist, query_idx, ref_labels, weighted=True):
    if query_dist.ndim == 1:
        query_dist = query_dist[:, np.newaxis]
        query_idx = query_idx[:, np.newaxis]

    pred = []
    for i in range(query_idx.shape[0]):
        labels_i = ref_labels[query_idx[i]]
        dist_i = query_dist[i]
        if weighted:
            weights_i = 1.0 / (dist_i + 1e-8)
        else:
            weights_i = np.ones_like(dist_i, dtype=float)

        votes = {}
        for lab, wt in zip(labels_i, weights_i):
            votes[lab] = votes.get(lab, 0.0) + float(wt)
        pred.append(max(votes.items(), key=lambda x: x[1])[0])
    return np.array(pred, dtype=object)


def _reassign_unknown_by_spatial(np, adata, unknown_mask, label_col, cfg):
    known_mask = ~unknown_mask
    if int(known_mask.sum()) == 0:
        return False

    method = _normalize_nullable_str(cfg.get("unknown_reassign_method", "umap_knn")).lower()
    if method in {"", "auto"}:
        method = "umap_knn"

    coords = None
    if method == "umap_knn" and "X_umap" in adata.obsm:
        coords = adata.obsm["X_umap"]
    elif method in {"pca_knn", "pca"} and "X_pca" in adata.obsm:
        n_dim = int(cfg.get("unknown_reassign_pca_dims", 15))
        n_dim = max(2, min(n_dim, adata.obsm["X_pca"].shape[1]))
        coords = adata.obsm["X_pca"][:, :n_dim]
    elif "X_umap" in adata.obsm:
        coords = adata.obsm["X_umap"]
    elif "X_pca" in adata.obsm:
        n_dim = int(cfg.get("unknown_reassign_pca_dims", 15))
        n_dim = max(2, min(n_dim, adata.obsm["X_pca"].shape[1]))
        coords = adata.obsm["X_pca"][:, :n_dim]
    else:
        return False

    try:
        from scipy.spatial import cKDTree
    except ImportError:
        return False

    weighted = bool(cfg.get("unknown_reassign_weighted", True))
    k = int(cfg.get("unknown_reassign_k", 25))
    known_n = int(known_mask.sum())
    k_eff = max(1, min(k, known_n))

    known_coords = coords[known_mask.values]
    unknown_coords = coords[unknown_mask.values]
    known_labels = adata.obs.loc[known_mask, label_col].astype(str).values

    tree = cKDTree(known_coords)
    dist, idx = tree.query(unknown_coords, k=k_eff)
    pred_labels = _weighted_majority_vote(
        np=np,
        query_dist=dist,
        query_idx=idx,
        ref_labels=known_labels,
        weighted=weighted,
    )
    adata.obs.loc[unknown_mask, label_col] = pred_labels
    return True


def _force_no_unknown_labels(np, adata, score_cols, score_map, cfg):
    label_col = "cell_type_annot"
    unknown_label = str(cfg.get("unknown_label", "Unknown"))
    if not bool(cfg.get("force_no_unknown", True)):
        return 0

    unknown_mask = adata.obs[label_col].astype(str) == unknown_label
    if int(unknown_mask.sum()) == 0:
        return 0

    adata.obs["annotation_reassigned_from_unknown"] = False
    adata.obs.loc[unknown_mask, "annotation_reassigned_from_unknown"] = True

    spatial_done = _reassign_unknown_by_spatial(
        np=np,
        adata=adata,
        unknown_mask=unknown_mask,
        label_col=label_col,
        cfg=cfg,
    )

    unknown_mask = adata.obs[label_col].astype(str) == unknown_label
    if int(unknown_mask.sum()) > 0:
        # Fallback to marker-score argmax for any remaining unknowns.
        fallback_cols = adata.obs.loc[unknown_mask, score_cols].idxmax(axis=1)
        fallback_labels = fallback_cols.map(score_map).fillna("")
        adata.obs.loc[unknown_mask, label_col] = fallback_labels.values

    unknown_mask = adata.obs[label_col].astype(str).isin({unknown_label, "", "None", "nan"})
    if int(unknown_mask.sum()) > 0:
        # Last-resort fallback to global majority known label.
        known = adata.obs.loc[~unknown_mask, label_col].astype(str)
        if len(known) > 0:
            majority = known.value_counts().index[0]
            adata.obs.loc[unknown_mask, label_col] = majority

    unknown_mask = adata.obs[label_col].astype(str).isin({unknown_label, "", "None", "nan"})
    remaining = int(unknown_mask.sum())
    if remaining > 0:
        raise ValueError(
            f"force_no_unknown is enabled but {remaining} cells are still unlabeled."
        )

    if not spatial_done:
        # Keep column deterministic even when spatial reassignment was skipped.
        adata.obs.loc[adata.obs["annotation_reassigned_from_unknown"], "annotation_reassigned_from_unknown"] = True

    return int(adata.obs["annotation_reassigned_from_unknown"].sum())


def annotate_cells(sc, pd, np, adata, marker_path, cfg):
    marker_file = Path(marker_path).resolve()
    if not marker_file.exists():
        raise FileNotFoundError(f"Marker file not found: {marker_file}")

    marker_dict = load_markers(pd, marker_file)
    score_map = {}
    coverage_rows = []

    for cell_type, genes in marker_dict.items():
        valid = [g for g in genes if g in adata.var_names]
        coverage_rows.append(
            {
                "cell_type": cell_type,
                "markers_total": len(genes),
                "markers_found": len(valid),
            }
        )
        if not valid:
            continue
        safe = re.sub(r"[^0-9a-zA-Z_]+", "_", cell_type).strip("_")
        base = f"score_{safe}" if safe else "score_cell_type"
        score_col = base
        counter = 2
        while score_col in score_map:
            score_col = f"{base}_{counter}"
            counter += 1
        sc.tl.score_genes(adata, gene_list=valid, score_name=score_col, use_raw=False)
        score_map[score_col] = cell_type

    if not score_map:
        raise ValueError("No marker genes matched adata.var_names for annotation.")

    score_cols = list(score_map.keys())
    best_col = adata.obs[score_cols].idxmax(axis=1)
    best_score = adata.obs[score_cols].max(axis=1)

    adata.obs["annotation_score"] = best_score
    adata.obs["annotation_reassigned_from_unknown"] = False
    adata.obs["cell_type_annot"] = best_col.map(score_map).fillna(cfg["unknown_label"])
    low_conf = adata.obs["annotation_score"] < cfg["annotation_min_score"]
    adata.obs.loc[low_conf, "cell_type_annot"] = cfg["unknown_label"]
    reassigned_count = _force_no_unknown_labels(
        np=np,
        adata=adata,
        score_cols=score_cols,
        score_map=score_map,
        cfg=cfg,
    )

    coverage_df = pd.DataFrame(coverage_rows)
    return adata, coverage_df, score_cols, reassigned_count


def write_params(out_dir, cfg):
    params_out = Path(out_dir) / "used_params.txt"
    lines = [f"{k} = {v}" for k, v in cfg.items()]
    params_out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_sample_qc_summary(out_dir, before_by_sample, after_by_sample):
    out_path = Path(out_dir) / "sample_qc_summary.csv"
    sample_ids = sorted(set(before_by_sample.keys()) | set(after_by_sample.keys()))
    rows = []
    for sid in sample_ids:
        rows.append(
            {
                "sample_id": sid,
                "cells_before": int(before_by_sample.get(sid, 0)),
                "cells_after": int(after_by_sample.get(sid, 0)),
            }
        )
    if rows:
        import pandas as pd
        pd.DataFrame(rows).to_csv(out_path, index=False)


def main():
    parser = argparse.ArgumentParser(description="Run scRNA-seq read/QC/marker annotation.")
    parser.add_argument("--input", required=True, help="Input dataset path (file or directory)")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument("--params", default="", help="Parameter txt path")
    parser.add_argument("--markers", default="", help="Marker TSV path (optional override)")
    parser.add_argument("--skip-annotation", action="store_true", help="Skip marker annotation")
    args = parser.parse_args()

    try:
        import numpy as np  # noqa: F401
        import anndata
        import pandas as pd
        import scanpy as sc
    except ImportError as exc:
        raise ImportError(
            "Missing dependency. Install: pip install scanpy anndata pandas numpy scipy"
        ) from exc

    cfg = parse_params_txt(args.params)
    if args.markers:
        cfg["markers_file"] = args.markers

    adata = read_data(sc, anndata, args.input, cfg)

    add_qc_flags(adata, cfg.get("species", "human"))
    adata, qc_summary, before_by_sample, after_by_sample = run_qc(sc, adata, cfg)
    adata = preprocess(sc, adata, cfg)

    output_dir = Path(args.output).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    marker_cols = []
    coverage_df = None
    reassigned_count = 0
    markers_path = _normalize_nullable_str(cfg.get("markers_file", ""))
    if (not args.skip_annotation) and markers_path:
        adata, coverage_df, marker_cols, reassigned_count = annotate_cells(
            sc, pd, np, adata, markers_path, cfg
        )
    else:
        adata.obs["annotation_score"] = 0.0
        if "leiden" in adata.obs:
            adata.obs["cell_type_annot"] = "Leiden_" + adata.obs["leiden"].astype(str)
        else:
            adata.obs["cell_type_annot"] = "CellType_1"
        adata.obs["annotation_reassigned_from_unknown"] = False

    qc_df = pd.DataFrame([qc_summary])
    for key in (
        "min_genes",
        "max_genes",
        "min_counts",
        "max_counts",
        "max_mito_pct",
        "max_hb_pct",
        "min_cells_per_gene",
    ):
        qc_df[key] = cfg[key]
    qc_df["annotation_reassigned_count"] = reassigned_count

    adata.write(str(output_dir / "processed_annotated.h5ad"))
    qc_df.to_csv(output_dir / "qc_summary.csv", index=False)
    adata.obs.to_csv(output_dir / "cell_metadata.csv")

    if marker_cols:
        adata.obs[
            marker_cols + ["annotation_score", "cell_type_annot", "annotation_reassigned_from_unknown"]
        ].to_csv(
            output_dir / "marker_scores.csv"
        )
    else:
        adata.obs[["annotation_score", "cell_type_annot", "annotation_reassigned_from_unknown"]].to_csv(
            output_dir / "marker_scores.csv"
        )

    if coverage_df is not None:
        coverage_df.to_csv(output_dir / "marker_coverage.csv", index=False)

    if "X_umap" in adata.obsm:
        umap_df = pd.DataFrame(
            adata.obsm["X_umap"],
            index=adata.obs_names,
            columns=["UMAP1", "UMAP2"],
        )
        umap_df.to_csv(output_dir / "umap_coordinates.csv")

    write_sample_qc_summary(output_dir, before_by_sample, after_by_sample)
    write_params(output_dir, cfg)
    print(f"[OK] Completed. Outputs written to: {output_dir}")


if __name__ == "__main__":
    main()
