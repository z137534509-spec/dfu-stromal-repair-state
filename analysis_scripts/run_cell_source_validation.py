from __future__ import annotations

import csv
import gzip
import io
import math
import re
import tarfile
from collections import OrderedDict, defaultdict
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from run_repair_readiness_validation import MODULES
from run_external_validation import parse_series_matrix_metadata


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
ROOT = REPO_ROOT
DOWNLOADS = ROOT / "data_source_audit_20260603" / "downloads"
RESULTS = PILOT / "results" / "cell_source_validation_20260603"

MARKERS = OrderedDict(
    [
        ("Keratinocyte", ["KRT14", "KRT5", "KRT1", "KRT10", "KRT15", "KRT17", "DSG1", "DSC1"]),
        ("Fibroblast_stromal", ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP", "COL6A3"]),
        ("Endothelial", ["PECAM1", "VWF", "CDH5", "CLDN5", "ESAM", "EMCN", "KDR"]),
        ("Pericyte_smooth_muscle", ["RGS5", "ACTA2", "MYH11", "MCAM", "CSPG4", "PDGFRB", "NOTCH3"]),
        ("Macrophage_monocyte", ["LST1", "C1QA", "C1QB", "C1QC", "CD68", "CD14", "MS4A7", "FCGR3A"]),
        ("T_NK", ["CD3D", "CD3E", "TRAC", "NKG7", "GNLY", "KLRD1"]),
        ("B_plasma", ["MS4A1", "CD79A", "CD79B", "IGKC", "MZB1", "JCHAIN"]),
        ("Neutrophil", ["S100A8", "S100A9", "FCGR3B", "CSF3R", "CXCR2"]),
        ("Mast", ["TPSAB1", "TPSB2", "CPA3", "KIT"]),
        ("Melanocyte", ["PMEL", "MLANA", "TYR", "MITF"]),
    ]
)

MODULE_GENES = sorted({gene for genes in MODULES.values() for gene in genes})
MARKER_GENES = sorted({gene for genes in MARKERS.values() for gene in genes})
SELECTED_GENES = sorted(set(MODULE_GENES) | set(MARKER_GENES))
SOURCE_MODULES = [
    "repair_readiness_core",
    "nonhealing_stress",
    "hgf_met_axis",
    "angiogenesis_axis",
    "ecm_remodeling_axis",
    "inflammation_axis",
]


def log(message: str) -> None:
    print(f"[cell-source] {message}", flush=True)


def read_gzip_member_text(tar: tarfile.TarFile, name: str):
    member = tar.getmember(name)
    with tar.extractfile(member) as raw:
        assert raw is not None
        with gzip.GzipFile(fileobj=raw) as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8", errors="replace"):
                yield line.rstrip("\n")


def safe_cpm(counts: np.ndarray, total_umi: np.ndarray) -> np.ndarray:
    out = np.zeros_like(counts, dtype=float)
    mask = total_umi > 0
    out[mask] = counts[mask] / total_umi[mask] * 1_000_000.0
    return out


def gene_matrix_to_cell_frame(
    dataset: str,
    sample_id: str,
    healing_status: str,
    extra_meta: dict,
    total_umi: np.ndarray,
    gene_counts: dict[str, np.ndarray],
) -> pd.DataFrame:
    n_cells = len(total_umi)
    log_cpm = {}
    for gene in SELECTED_GENES:
        counts = gene_counts.get(gene)
        if counts is None:
            counts = np.zeros(n_cells, dtype=float)
        log_cpm[gene] = np.log1p(safe_cpm(counts.astype(float), total_umi))

    marker_scores = {}
    marker_hits = {}
    marker_umis = {}
    for cell_type, genes in MARKERS.items():
        present = [gene for gene in genes if gene in log_cpm]
        if present:
            marker_scores[cell_type] = np.vstack([log_cpm[gene] for gene in present]).mean(axis=0)
            marker_hits[cell_type] = np.vstack([(gene_counts.get(gene, np.zeros(n_cells)) > 0) for gene in present]).sum(axis=0)
            marker_umis[cell_type] = np.vstack([gene_counts.get(gene, np.zeros(n_cells)) for gene in present]).sum(axis=0)
        else:
            marker_scores[cell_type] = np.zeros(n_cells)
            marker_hits[cell_type] = np.zeros(n_cells)
            marker_umis[cell_type] = np.zeros(n_cells)

    marker_order = list(MARKERS.keys())
    score_mat = np.vstack([marker_scores[cell_type] for cell_type in marker_order]).T
    best_idx = np.argmax(score_mat, axis=1)
    best_score = score_mat[np.arange(n_cells), best_idx]
    best_type = np.array(marker_order, dtype=object)[best_idx]
    best_hits = np.zeros(n_cells)
    best_umi = np.zeros(n_cells)
    for idx, cell_type in enumerate(marker_order):
        mask = best_idx == idx
        best_hits[mask] = marker_hits[cell_type][mask]
        best_umi[mask] = marker_umis[cell_type][mask]
    assigned = np.where((best_hits >= 2) | (best_umi >= 3), best_type, "Unassigned")

    rows = {
        "dataset": dataset,
        "sample_id": sample_id,
        "cell_id": [f"{sample_id}_cell{i+1}" for i in range(n_cells)],
        "healing_status": healing_status,
        "cell_type_inferred": assigned,
        "best_marker_score": best_score,
        "best_marker_hits": best_hits,
        "best_marker_umi": best_umi,
        "total_umi": total_umi,
    }
    for key, value in extra_meta.items():
        rows[key] = value

    out = pd.DataFrame(rows)
    for module in SOURCE_MODULES:
        genes = [gene for gene in MODULES[module] if gene in log_cpm]
        if genes:
            out[f"{module}_score"] = np.vstack([log_cpm[gene] for gene in genes]).mean(axis=0)
            out[f"{module}_umi"] = np.vstack([gene_counts.get(gene, np.zeros(n_cells)) for gene in genes]).sum(axis=0)
        else:
            out[f"{module}_score"] = 0.0
            out[f"{module}_umi"] = 0.0
    out["repair_readiness_index_score"] = out["repair_readiness_core_score"] - out["nonhealing_stress_score"]
    out["repair_readiness_index_umi"] = out["repair_readiness_core_umi"] - out["nonhealing_stress_umi"]
    return out


def parse_gse231643_cells() -> pd.DataFrame:
    log("Inferring broad cell sources in GSE231643")
    tar_path = DOWNLOADS / "GSE231643_RAW.tar"
    sample_files = defaultdict(dict)
    frames = []
    with tarfile.open(tar_path, "r") as tar:
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_([^_]+)_(barcodes|features|matrix)\.(?:tsv|mtx)\.gz$", name)
            if match:
                gsm, label, kind = match.groups()
                sample_files[(gsm, label)][kind] = name

        for (gsm, label), files in sorted(sample_files.items()):
            healing_status = "Non-Healer" if label.startswith("NH") else "Healer"
            barcodes = list(read_gzip_member_text(tar, files["barcodes"]))
            n_cells = len(barcodes)
            feature_gene_by_row = {}
            for idx, line in enumerate(read_gzip_member_text(tar, files["features"]), start=1):
                parts = line.split("\t")
                symbol = parts[1] if len(parts) > 1 else parts[0]
                if symbol in SELECTED_GENES:
                    feature_gene_by_row[idx] = symbol

            total_umi = np.zeros(n_cells, dtype=float)
            gene_counts = {gene: np.zeros(n_cells, dtype=float) for gene in SELECTED_GENES}
            in_body = False
            for line in read_gzip_member_text(tar, files["matrix"]):
                if line.startswith("%"):
                    continue
                if not in_body:
                    in_body = True
                    continue
                row_s, col_s, val_s = line.split()[:3]
                col = int(col_s) - 1
                val = float(val_s)
                total_umi[col] += val
                gene = feature_gene_by_row.get(int(row_s))
                if gene:
                    gene_counts[gene][col] += val
            frames.append(
                gene_matrix_to_cell_frame(
                    "GSE231643_scRNA",
                    f"{gsm}_{label}",
                    healing_status,
                    {"gsm": gsm, "sample": label},
                    total_umi,
                    gene_counts,
                )
            )
    return pd.concat(frames, ignore_index=True)


def parse_gse165816_cells() -> pd.DataFrame:
    log("Inferring broad cell sources in GSE165816 DFU foot skin")
    meta = parse_series_matrix_metadata(DOWNLOADS / "GSE165816_series_matrix.txt.gz")
    keep = meta[(meta["tissue"] == "Foot skin") & (meta["disease"].isin(["DFU-healer", "DFU-nonhealer"]))].copy()
    keep["healing_status"] = keep["disease"].map({"DFU-healer": "Healer", "DFU-nonhealer": "Non-Healer"})
    keep["sample_code"] = keep["title"].str.extract(r"^(G\d+[A-Z]?)", expand=False)

    tar_path = DOWNLOADS / "GSE165816_RAW.tar"
    frames = []
    with tarfile.open(tar_path, "r") as tar:
        name_by_gsm = {}
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_(G\d+[A-Z]?)counts\.csv\.gz$", name)
            if match:
                name_by_gsm[match.group(1)] = name

        for rec in keep.to_dict("records"):
            name = name_by_gsm.get(rec["gsm"])
            if not name:
                continue
            n_cells = 0
            total_umi = None
            gene_counts = {}
            for i, line in enumerate(read_gzip_member_text(tar, name)):
                if i == 0:
                    n_cells = len(line.split(","))
                    total_umi = np.zeros(n_cells, dtype=float)
                    gene_counts = {gene: np.zeros(n_cells, dtype=float) for gene in SELECTED_GENES}
                    continue
                gene, values_s = line.split(",", 1)
                values = np.fromstring(values_s, sep=",", dtype=float)
                if len(values) != n_cells:
                    values = np.resize(values, n_cells)
                total_umi += values
                if gene in gene_counts:
                    gene_counts[gene] += values
            assert total_umi is not None
            frames.append(
                gene_matrix_to_cell_frame(
                    "GSE165816_scRNA",
                    f"{rec['gsm']}_{rec['sample_code']}",
                    rec["healing_status"],
                    {"gsm": rec["gsm"], "sample_code": rec["sample_code"], "disease": rec["disease"]},
                    total_umi,
                    gene_counts,
                )
            )
    return pd.concat(frames, ignore_index=True)


def parse_gse223964_cells() -> pd.DataFrame:
    log("Inferring broad cell sources in GSE223964 integrated h5ad reference")
    h5ad = DOWNLOADS / "GSE223964_Integrated_all_cells.h5ad"
    if not h5ad.exists():
        gz = h5ad.with_suffix(".h5ad.gz")
        with gzip.open(gz, "rb") as src, h5ad.open("wb") as dst:
            dst.write(src.read())

    atlas = ad.read_h5ad(h5ad, backed="r")
    present = [gene for gene in SELECTED_GENES if gene in atlas.var_names]
    sub = atlas[:, present].to_memory()
    x = sub.X
    if sparse.issparse(x):
        x = x.toarray()
    x = np.asarray(x, dtype=float)
    total_umi = sub.obs["total_counts"].astype(float).to_numpy()
    gene_counts = {gene: np.zeros(sub.n_obs, dtype=float) for gene in SELECTED_GENES}
    for idx, gene in enumerate(present):
        gene_counts[gene] = x[:, idx]

    frame = gene_matrix_to_cell_frame(
        "GSE223964_h5ad_reference",
        "GSE223964_all_cells",
        "",
        {
            "condition": sub.obs["condition"].astype(str).to_numpy(),
            "sample": sub.obs["sample"].astype(str).to_numpy(),
            "leiden": sub.obs["leiden"].astype(str).to_numpy(),
        },
        total_umi,
        gene_counts,
    )
    return frame


def summarize_cell_sources(cell_df: pd.DataFrame, dataset: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    df = cell_df[cell_df["dataset"] == dataset].copy()
    sample_cols = ["dataset", "sample_id", "healing_status", "cell_type_inferred"]
    if "condition" in df.columns and dataset == "GSE223964_h5ad_reference":
        sample_cols = ["dataset", "sample_id", "condition", "cell_type_inferred"]

    composition = (
        df.groupby(sample_cols, dropna=False)
        .size()
        .reset_index(name="n_cells")
    )
    total_by_sample = composition.groupby(["dataset", "sample_id"])["n_cells"].transform("sum")
    composition["pct_cells"] = composition["n_cells"] / total_by_sample

    score_cols = [f"{m}_score" for m in SOURCE_MODULES] + ["repair_readiness_index_score"]
    umi_cols = [f"{m}_umi" for m in SOURCE_MODULES]
    agg = (
        df.groupby(sample_cols, dropna=False)
        .agg(n_cells=("cell_id", "count"), **{col: (col, "mean") for col in score_cols}, **{col: (col, "sum") for col in umi_cols})
        .reset_index()
    )

    contribution_rows = []
    for module in SOURCE_MODULES:
        mod_col = f"{module}_umi"
        tmp = agg[["dataset", "sample_id", "cell_type_inferred", mod_col] + [c for c in ["healing_status", "condition"] if c in agg.columns]].copy()
        totals = tmp.groupby(["dataset", "sample_id"])[mod_col].transform("sum")
        tmp["module"] = module
        tmp["module_umi"] = tmp[mod_col]
        tmp["module_umi_contribution"] = np.where(totals > 0, tmp[mod_col] / totals, 0.0)
        contribution_rows.append(tmp.drop(columns=[mod_col]))
    contribution = pd.concat(contribution_rows, ignore_index=True)

    return composition, agg, contribution


def contribution_summary(contribution: pd.DataFrame) -> pd.DataFrame:
    group_cols = ["dataset", "module", "cell_type_inferred"]
    if "healing_status" in contribution.columns:
        group_cols.append("healing_status")
    elif "condition" in contribution.columns:
        group_cols.append("condition")
    return (
        contribution.groupby(group_cols, dropna=False)
        .agg(
            mean_contribution=("module_umi_contribution", "mean"),
            median_contribution=("module_umi_contribution", "median"),
            total_module_umi=("module_umi", "sum"),
            n_sample_units=("sample_id", "nunique"),
        )
        .reset_index()
        .sort_values(["dataset", "module", "mean_contribution"], ascending=[True, True, False])
    )


def celltype_outcome_stats(source_scores: pd.DataFrame, dataset: str) -> pd.DataFrame:
    rows = []
    df = source_scores[(source_scores["dataset"] == dataset) & (source_scores["healing_status"].isin(["Healer", "Non-Healer"]))].copy()
    for cell_type, sub in df.groupby("cell_type_inferred"):
        for score in [f"{m}_score" for m in SOURCE_MODULES] + ["repair_readiness_index_score"]:
            h = sub[sub["healing_status"] == "Healer"][score].dropna().astype(float)
            nh = sub[sub["healing_status"] == "Non-Healer"][score].dropna().astype(float)
            if len(h) < 2 or len(nh) < 2:
                continue
            rows.append(
                {
                    "dataset": dataset,
                    "cell_type_inferred": cell_type,
                    "score": score.replace("_score", ""),
                    "n_healer_samples": int(len(h)),
                    "n_nonhealer_samples": int(len(nh)),
                    "mean_healer": float(h.mean()),
                    "mean_nonhealer": float(nh.mean()),
                    "diff_healer_minus_nonhealer": float(h.mean() - nh.mean()),
                    "median_healer": float(h.median()),
                    "median_nonhealer": float(nh.median()),
                }
            )
    return pd.DataFrame(rows)


def write_summary(comp_all: pd.DataFrame, score_all: pd.DataFrame, contrib_all: pd.DataFrame, stats_all: pd.DataFrame) -> None:
    focus_modules = ["repair_readiness_core", "ecm_remodeling_axis", "nonhealing_stress", "hgf_met_axis"]
    lines = [
        "# Cell-source validation of locked DFU repair modules",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        "This is a broad marker-inferred cell-source screen, not a final single-cell annotation. It is sufficient to decide whether the project has a plausible cell-source layer before investing in full annotation.",
        "",
        "## Top Module UMI Sources",
        "",
    ]
    summary = contribution_summary(contrib_all)
    for dataset in ["GSE231643_scRNA", "GSE165816_scRNA", "GSE223964_h5ad_reference"]:
        lines.append(f"### {dataset}")
        for module in focus_modules:
            sub = summary[(summary["dataset"] == dataset) & (summary["module"] == module)]
            if "healing_status" in sub.columns and sub["healing_status"].notna().any():
                sub = sub[sub["healing_status"].astype(str).isin(["Healer", "Non-Healer", ""])]
            top = sub.sort_values("mean_contribution", ascending=False).head(5)
            parts = [
                f"{row.cell_type_inferred} {row.mean_contribution:.2f}"
                for row in top.itertuples()
            ]
            lines.append(f"- {module}: " + "; ".join(parts))
        lines.append("")

    lines.extend(
        [
            "## Outcome Direction By Inferred Cell Type",
            "",
            "Positive values mean Healer > Non-Healer in that inferred cell type.",
            "",
        ]
    )
    for dataset in ["GSE231643_scRNA", "GSE165816_scRNA"]:
        lines.append(f"### {dataset}")
        sub = stats_all[
            (stats_all["dataset"] == dataset)
            & (stats_all["score"].isin(["repair_readiness_core", "ecm_remodeling_axis", "nonhealing_stress", "repair_readiness_index"]))
        ].copy()
        sub = sub.sort_values(["score", "diff_healer_minus_nonhealer"], ascending=[True, False])
        for row in sub.head(24).itertuples():
            lines.append(
                f"- {row.score} / {row.cell_type_inferred}: diff={row.diff_healer_minus_nonhealer:.3f}, n={row.n_healer_samples}/{row.n_nonhealer_samples}"
            )
        lines.append("")

    lines.extend(
        [
            "## Interpretation Boundary",
            "",
            "- HGF/MET should remain a minor explanatory axis unless it localizes clearly to a biologically relevant source and shows outcome direction.",
            "- If repair-core and ECM-remodeling concentrate in fibroblast/stromal or keratinocyte compartments with consistent Healer direction, the repair-state article route remains viable.",
            "- If sources are dominated by unassigned cells or contradict between GSE231643 and GSE165816, the project should not proceed to manuscript drafting.",
        ]
    )
    (RESULTS / "cell_source_validation_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    frames = [parse_gse231643_cells(), parse_gse165816_cells(), parse_gse223964_cells()]
    cell_df = pd.concat(frames, ignore_index=True)
    cell_df.to_csv(RESULTS / "cell_level_broad_assignments_and_scores.csv", index=False)

    comp_frames = []
    score_frames = []
    contrib_frames = []
    stat_frames = []
    for dataset in sorted(cell_df["dataset"].unique()):
        comp, score, contrib = summarize_cell_sources(cell_df, dataset)
        comp_frames.append(comp)
        score_frames.append(score)
        contrib_frames.append(contrib)
        if dataset in ("GSE231643_scRNA", "GSE165816_scRNA"):
            stat_frames.append(celltype_outcome_stats(score, dataset))

    comp_all = pd.concat(comp_frames, ignore_index=True)
    score_all = pd.concat(score_frames, ignore_index=True)
    contrib_all = pd.concat(contrib_frames, ignore_index=True)
    stats_all = pd.concat(stat_frames, ignore_index=True) if stat_frames else pd.DataFrame()

    comp_all.to_csv(RESULTS / "cell_type_composition_by_sample.csv", index=False)
    score_all.to_csv(RESULTS / "module_scores_by_sample_celltype.csv", index=False)
    contrib_all.to_csv(RESULTS / "module_umi_contribution_by_sample_celltype.csv", index=False)
    contribution_summary(contrib_all).to_csv(RESULTS / "module_umi_contribution_summary.csv", index=False)
    stats_all.to_csv(RESULTS / "celltype_outcome_direction_stats.csv", index=False)
    write_summary(comp_all, score_all, contrib_all, stats_all)
    log(f"Done. Results written to {RESULTS}")


if __name__ == "__main__":
    main()
