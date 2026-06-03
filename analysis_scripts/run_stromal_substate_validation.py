from __future__ import annotations

import gzip
import io
import itertools
import math
import re
import tarfile
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from run_external_validation import parse_series_matrix_metadata
from run_niche_axis_validation import bootstrap_ci, cliffs_delta, exact_permutation, fdr_bh, lodo_direction


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
ROOT = REPO_ROOT
DOWNLOADS = ROOT / "data_source_audit_20260603" / "downloads"
RESULTS = PILOT / "results"
CELL_SOURCE = RESULTS / "cell_source_validation_20260603"
SIGNATURE = RESULTS / "stromal_signature_bridge_20260603" / "scrna_consensus_stromal_signature_genes.csv"
OUT = RESULTS / "stromal_substate_validation_20260603"

OUTCOME_DATASETS = ["GSE231643_scRNA", "GSE165816_scRNA"]

CORE_MARKERS = OrderedDict(
    [
        ("fibroblast_core", ["COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP", "COL6A3"]),
        ("keratinocyte_negative", ["KRT14", "KRT5", "KRT1", "KRT10", "KRT15", "KRT17"]),
        ("endothelial_negative", ["PECAM1", "VWF", "CDH5", "CLDN5", "ESAM"]),
        ("macrophage_negative", ["LST1", "C1QA", "C1QB", "C1QC", "CD68", "CD14", "MS4A7"]),
        ("neutrophil_negative", ["S100A8", "S100A9", "FCGR3B", "CSF3R"]),
        ("lymphocyte_negative", ["CD3D", "CD3E", "TRAC", "NKG7", "MS4A1", "CD79A"]),
    ]
)

STATE_PANELS = OrderedDict(
    [
        (
            "active_repair_remodeling",
            [
                "MMP13",
                "CHI3L1",
                "CHI3L2",
                "CXCL5",
                "CXCL6",
                "CCL20",
                "COL10A1",
                "HAS1",
                "SAA1",
                "SAA2",
                "LBP",
                "LIF",
                "ALPL",
                "CXCL1",
                "CXCL3",
                "C15orf48",
            ],
        ),
        (
            "homeostatic_quiescent_like",
            [
                "CXCL14",
                "APOD",
                "SELENOP",
                "ITIH5",
                "F10",
                "BMP4",
                "APCDD1",
                "ADIRF",
                "TNXB",
                "SPRY1",
                "CRABP1",
                "ABCA8",
                "PAMR1",
                "HPSE2",
            ],
        ),
        (
            "ecm_structural",
            ["COL1A1", "COL1A2", "COL3A1", "COL6A3", "DCN", "LUM", "FN1", "POSTN", "MMP2", "TIMP1", "THBS1"],
        ),
        (
            "contractile_perivascular_like",
            ["ACTA2", "TAGLN", "MYL9", "TPM2", "CNN1", "MYH11", "RGS5", "PDGFRB", "MCAM", "CSPG4", "NOTCH3"],
        ),
        (
            "inflammatory_cytokine",
            ["IL6", "CXCL8", "CCL2", "CXCL1", "CXCL2", "CXCL3", "TNFAIP3", "NFKBIA", "ICAM1", "CCL7"],
        ),
        (
            "proliferative",
            ["MKI67", "TOP2A", "CENPF", "UBE2C", "STMN1", "PCLAF", "TYMS", "MCM5", "PCNA"],
        ),
    ]
)

STATE_LABELS = {
    "active_repair_remodeling": "Active repair-remodeling stromal",
    "homeostatic_quiescent_like": "Homeostatic/quiescent-like stromal",
    "ecm_structural": "ECM-structural stromal",
    "contractile_perivascular_like": "Contractile/perivascular-like stromal",
    "inflammatory_cytokine": "Inflammatory-cytokine stromal",
    "proliferative": "Proliferative stromal",
}


def log(message: str) -> None:
    print(f"[stromal-substate] {message}", flush=True)


def read_gzip_member_text(tar: tarfile.TarFile, name: str):
    member = tar.getmember(name)
    with tar.extractfile(member) as raw:
        assert raw is not None
        with gzip.GzipFile(fileobj=raw) as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8", errors="replace"):
                yield line.rstrip("\n")


def selected_genes() -> list[str]:
    genes = {gene for genes in CORE_MARKERS.values() for gene in genes}
    genes.update(gene for genes in STATE_PANELS.values() for gene in genes)
    if SIGNATURE.exists():
        sig = pd.read_csv(SIGNATURE)
        genes.update(sig["gene"].dropna().astype(str).tolist())
    return sorted(genes)


def load_fibroblast_masks() -> dict[tuple[str, str], dict]:
    log("Loading existing fibroblast/stromal cell masks")
    usecols = ["dataset", "sample_id", "cell_id", "healing_status", "cell_type_inferred"]
    cells = pd.read_csv(CELL_SOURCE / "cell_level_broad_assignments_and_scores.csv", usecols=usecols, low_memory=False)
    cells = cells[(cells["dataset"].isin(OUTCOME_DATASETS)) & (cells["healing_status"].isin(["Healer", "Non-Healer"]))].copy()
    cells["cell_number"] = cells["cell_id"].str.extract(r"_cell(\d+)$", expand=False).astype(int)

    masks = {}
    for (dataset, sample_id), sub in cells.groupby(["dataset", "sample_id"], sort=False):
        sub = sub.sort_values("cell_number")
        mask = sub["cell_type_inferred"].eq("Fibroblast_stromal").to_numpy()
        masks[(dataset, sample_id)] = {
            "mask": mask,
            "healing_status": str(sub["healing_status"].iloc[0]),
            "n_total_cells": int(len(sub)),
            "n_fibroblast_stromal_cells": int(mask.sum()),
            "fibroblast_stromal_fraction": float(mask.mean()) if len(mask) else 0.0,
        }
    return masks


def safe_log_cpm(counts: np.ndarray, total_umi: np.ndarray) -> np.ndarray:
    out = np.zeros_like(counts, dtype=float)
    mask = total_umi > 0
    out[mask] = np.log1p(counts[mask] / total_umi[mask] * 1_000_000.0)
    return out


def panel_score(log_cpm: dict[str, np.ndarray], genes: list[str], n_cells: int) -> tuple[np.ndarray, np.ndarray]:
    present = [gene for gene in genes if gene in log_cpm]
    if not present:
        return np.zeros(n_cells, dtype=float), np.zeros(n_cells, dtype=float)
    values = np.vstack([log_cpm[gene] for gene in present])
    detected = np.vstack([(log_cpm[gene] > 0) for gene in present])
    return values.mean(axis=0), detected.mean(axis=0)


def sample_cell_scores(
    dataset: str,
    sample_id: str,
    mask_meta: dict,
    total_umi: np.ndarray,
    gene_counts: dict[str, np.ndarray],
    present_genes: set[str],
    extra_meta: dict | None = None,
) -> tuple[pd.DataFrame, list[dict]]:
    mask = mask_meta["mask"]
    n_cells = int(mask.sum())
    if n_cells == 0:
        return pd.DataFrame(), []

    log_cpm = {}
    for gene, counts in gene_counts.items():
        log_cpm[gene] = safe_log_cpm(counts.astype(float), total_umi)[mask]

    rows = {
        "dataset": dataset,
        "sample_id": sample_id,
        "healing_status": mask_meta["healing_status"],
        "fibroblast_cell_index": np.arange(1, n_cells + 1),
        "n_total_cells": mask_meta["n_total_cells"],
        "n_fibroblast_stromal_cells": mask_meta["n_fibroblast_stromal_cells"],
        "fibroblast_stromal_fraction": mask_meta["fibroblast_stromal_fraction"],
    }
    if extra_meta:
        for key, value in extra_meta.items():
            rows[key] = value

    out = pd.DataFrame(rows)
    coverage = []
    for panel_type, panel_dict in [("lineage_qc", CORE_MARKERS), ("stromal_state", STATE_PANELS)]:
        for panel_name, genes in panel_dict.items():
            score, detection = panel_score(log_cpm, genes, n_cells)
            out[f"{panel_name}_score"] = score
            out[f"{panel_name}_detection_fraction"] = detection
            coverage.append(
                {
                    "dataset": dataset,
                    "sample_id": sample_id,
                    "panel_type": panel_type,
                    "panel": panel_name,
                    "n_panel_genes": len(genes),
                    "n_genes_present": sum(1 for gene in genes if gene in present_genes),
                    "genes_present": ";".join(gene for gene in genes if gene in present_genes),
                    "genes_missing": ";".join(gene for gene in genes if gene not in present_genes),
                }
            )

    return out, coverage


def parse_gse231643(masks: dict[tuple[str, str], dict], genes: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Streaming GSE231643 for fibroblast/stromal substate scores")
    tar_path = DOWNLOADS / "GSE231643_RAW.tar"
    sample_files = defaultdict(dict)
    frames = []
    coverage = []
    with tarfile.open(tar_path, "r") as tar:
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_([^_]+)_(barcodes|features|matrix)\.(?:tsv|mtx)\.gz$", name)
            if match:
                gsm, label, kind = match.groups()
                sample_files[(gsm, label)][kind] = name

        for (gsm, label), files in sorted(sample_files.items()):
            sample_id = f"{gsm}_{label}"
            mask_meta = masks.get(("GSE231643_scRNA", sample_id))
            if mask_meta is None:
                continue

            n_cells = sum(1 for _ in read_gzip_member_text(tar, files["barcodes"]))
            if n_cells != len(mask_meta["mask"]):
                raise ValueError(f"Cell count mismatch for {sample_id}: {n_cells} vs {len(mask_meta['mask'])}")

            feature_gene_by_row = {}
            present_genes = set()
            for idx, line in enumerate(read_gzip_member_text(tar, files["features"]), start=1):
                parts = line.split("\t")
                symbol = parts[1] if len(parts) > 1 else parts[0]
                if symbol in genes:
                    feature_gene_by_row[idx] = symbol
                    present_genes.add(symbol)

            total_umi = np.zeros(n_cells, dtype=float)
            gene_counts = {gene: np.zeros(n_cells, dtype=float) for gene in genes}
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

            sample_df, sample_cov = sample_cell_scores(
                "GSE231643_scRNA",
                sample_id,
                mask_meta,
                total_umi,
                gene_counts,
                present_genes,
                {"gsm": gsm, "sample": label},
            )
            frames.append(sample_df)
            coverage.extend(sample_cov)
    return pd.concat(frames, ignore_index=True), pd.DataFrame(coverage)


def parse_gse165816(masks: dict[tuple[str, str], dict], genes: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Streaming GSE165816 for fibroblast/stromal substate scores")
    meta = parse_series_matrix_metadata(DOWNLOADS / "GSE165816_series_matrix.txt.gz")
    keep = meta[(meta["tissue"] == "Foot skin") & (meta["disease"].isin(["DFU-healer", "DFU-nonhealer"]))].copy()
    keep["sample_code"] = keep["title"].str.extract(r"^(G\d+[A-Z]?)", expand=False)

    tar_path = DOWNLOADS / "GSE165816_RAW.tar"
    frames = []
    coverage = []
    with tarfile.open(tar_path, "r") as tar:
        name_by_gsm = {}
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_(G\d+[A-Z]?)counts\.csv\.gz$", name)
            if match:
                name_by_gsm[match.group(1)] = name

        for rec in keep.to_dict("records"):
            sample_id = f"{rec['gsm']}_{rec['sample_code']}"
            mask_meta = masks.get(("GSE165816_scRNA", sample_id))
            if mask_meta is None:
                continue
            name = name_by_gsm.get(rec["gsm"])
            if not name:
                continue

            total_umi = None
            gene_counts = {}
            present_genes = set()
            for i, line in enumerate(read_gzip_member_text(tar, name)):
                if i == 0:
                    n_cells = len(line.split(","))
                    if n_cells != len(mask_meta["mask"]):
                        raise ValueError(f"Cell count mismatch for {sample_id}: {n_cells} vs {len(mask_meta['mask'])}")
                    total_umi = np.zeros(n_cells, dtype=float)
                    gene_counts = {gene: np.zeros(n_cells, dtype=float) for gene in genes}
                    continue
                gene, values_s = line.split(",", 1)
                values = np.fromstring(values_s, sep=",", dtype=float)
                if len(values) != len(mask_meta["mask"]):
                    values = np.resize(values, len(mask_meta["mask"]))
                assert total_umi is not None
                total_umi += values
                if gene in gene_counts:
                    present_genes.add(gene)
                    gene_counts[gene] += values
            assert total_umi is not None
            sample_df, sample_cov = sample_cell_scores(
                "GSE165816_scRNA",
                sample_id,
                mask_meta,
                total_umi,
                gene_counts,
                present_genes,
                {"gsm": rec["gsm"], "sample_code": rec["sample_code"], "disease": rec["disease"]},
            )
            frames.append(sample_df)
            coverage.extend(sample_cov)
    return pd.concat(frames, ignore_index=True), pd.DataFrame(coverage)


def zscore_cell_scores(cells: pd.DataFrame) -> pd.DataFrame:
    out = cells.copy()
    state_cols = [f"{panel}_score" for panel in STATE_PANELS]
    for dataset, idx in out.groupby("dataset").groups.items():
        for col in state_cols:
            vals = out.loc[idx, col].astype(float)
            sd = vals.std(ddof=0)
            out.loc[idx, f"{col}_z"] = 0.0 if not np.isfinite(sd) or sd == 0 else (vals - vals.mean()) / sd
    z_cols = [f"{panel}_score_z" for panel in STATE_PANELS]
    zmat = out[z_cols].to_numpy()
    best_idx = np.argmax(zmat, axis=1)
    panels = list(STATE_PANELS.keys())
    out["stromal_substate_panel"] = [panels[i] for i in best_idx]
    out["stromal_substate"] = out["stromal_substate_panel"].map(STATE_LABELS)
    out["stromal_substate_max_z"] = zmat[np.arange(len(out)), best_idx]
    out.loc[out["stromal_substate_max_z"] < -0.25, "stromal_substate"] = "Low-signal stromal"
    out.loc[out["stromal_substate_max_z"] < -0.25, "stromal_substate_panel"] = "low_signal"
    out["active_minus_homeostatic_z"] = out["active_repair_remodeling_score_z"] - out["homeostatic_quiescent_like_score_z"]
    out["repair_inflammatory_z"] = out[["active_repair_remodeling_score_z", "inflammatory_cytokine_score_z"]].mean(axis=1)
    out["core_minus_negative_lineage_score"] = out["fibroblast_core_score"] - out[
        [
            "keratinocyte_negative_score",
            "endothelial_negative_score",
            "macrophage_negative_score",
            "neutrophil_negative_score",
            "lymphocyte_negative_score",
        ]
    ].mean(axis=1)
    return out


def aggregate_outputs(cells: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    log("Aggregating fibroblast/stromal substate scores at sample level")
    panel_cols = [f"{panel}_score" for panel in STATE_PANELS] + [f"{panel}_score_z" for panel in STATE_PANELS]
    extra_cols = ["active_minus_homeostatic_z", "repair_inflammatory_z", "core_minus_negative_lineage_score", "fibroblast_core_score"]
    score_cols = panel_cols + extra_cols
    sample_scores = (
        cells.groupby(["dataset", "sample_id", "healing_status"], as_index=False)[score_cols]
        .mean()
        .merge(
            cells[
                [
                    "dataset",
                    "sample_id",
                    "n_total_cells",
                    "n_fibroblast_stromal_cells",
                    "fibroblast_stromal_fraction",
                ]
            ].drop_duplicates(),
            on=["dataset", "sample_id"],
            how="left",
        )
    )

    prop = cells.groupby(["dataset", "sample_id", "healing_status", "stromal_substate"]).size().reset_index(name="n_cells")
    totals = prop.groupby(["dataset", "sample_id"])["n_cells"].transform("sum")
    prop["pct_fibroblast_stromal_cells"] = prop["n_cells"] / totals
    sample_meta = cells[["dataset", "sample_id", "healing_status"]].drop_duplicates()
    states = sorted(cells["stromal_substate"].unique())
    full = pd.DataFrame(
        [{**rec, "stromal_substate": state} for rec in sample_meta.to_dict("records") for state in states]
    )
    prop = full.merge(prop, on=["dataset", "sample_id", "healing_status", "stromal_substate"], how="left").fillna(
        {"n_cells": 0, "pct_fibroblast_stromal_cells": 0.0}
    )

    purity = sample_scores[
        [
            "dataset",
            "sample_id",
            "healing_status",
            "n_total_cells",
            "n_fibroblast_stromal_cells",
            "fibroblast_stromal_fraction",
            "fibroblast_core_score",
            "core_minus_negative_lineage_score",
        ]
    ].copy()
    return sample_scores, prop, purity


def outcome_stats(df: pd.DataFrame, dataset: str, unit_col: str, group_col: str, metrics: list[str]) -> pd.DataFrame:
    rows = []
    sub = df[(df["dataset"] == dataset) & (df[group_col].isin(["Healer", "Non-Healer"]))].copy()
    for metric in metrics:
        m = sub[[unit_col, group_col, metric]].dropna()
        pos = m[m[group_col] == "Healer"][metric].astype(float).to_numpy()
        neg = m[m[group_col] == "Non-Healer"][metric].astype(float).to_numpy()
        if len(pos) < 2 or len(neg) < 2:
            continue
        perm = exact_permutation(m[metric].astype(float).to_numpy(), m[group_col].astype(str).to_numpy())
        ci_low, ci_high = bootstrap_ci(pos, neg)
        rows.append(
            {
                "dataset": dataset,
                "metric": metric,
                "n_healer": len(pos),
                "n_nonhealer": len(neg),
                "mean_healer": float(np.mean(pos)),
                "mean_nonhealer": float(np.mean(neg)),
                "diff_healer_minus_nonhealer": perm["diff"],
                "bootstrap_ci_low": ci_low,
                "bootstrap_ci_high": ci_high,
                "permutation_p_two_sided": perm["p_two_sided"],
                "welch_p": float(stats.ttest_ind(pos, neg, equal_var=False).pvalue),
                "cliffs_delta": cliffs_delta(pos, neg),
                "lodo_direction": lodo_direction(m[metric].astype(float), m[group_col].astype(str), m[unit_col].astype(str)),
            }
        )
    return pd.DataFrame(rows)


def combined_evidence(stats_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for metric, sub in stats_df.groupby("metric"):
        if set(sub["dataset"]) != set(OUTCOME_DATASETS):
            continue
        pvals = sub["permutation_p_two_sided"].clip(lower=1e-12).to_numpy()
        stat = -2 * np.log(pvals).sum()
        fisher_p = float(stats.chi2.sf(stat, 2 * len(pvals)))
        diffs = sub["diff_healer_minus_nonhealer"].to_numpy()
        direction = "positive" if (diffs > 0).all() else "negative" if (diffs < 0).all() else "mixed"
        rows.append(
            {
                "metric": metric,
                "n_datasets": len(pvals),
                "fisher_chisq": float(stat),
                "fisher_p": fisher_p,
                "replicated_direction": direction,
                "dataset_diffs": ";".join(f"{r.dataset}:{r.diff_healer_minus_nonhealer:.4g}" for r in sub.itertuples()),
                "dataset_pvalues": ";".join(f"{r.dataset}:{r.permutation_p_two_sided:.4g}" for r in sub.itertuples()),
                "dataset_lodo": ";".join(f"{r.dataset}:{r.lodo_direction}" for r in sub.itertuples()),
            }
        )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["fdr"] = fdr_bh(out["fisher_p"])
        out = out.sort_values(["fisher_p", "metric"])
    return out


def make_stats(sample_scores: pd.DataFrame, prop: pd.DataFrame, purity: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    score_metrics = (
        [f"{panel}_score_z" for panel in STATE_PANELS]
        + ["active_minus_homeostatic_z", "repair_inflammatory_z", "core_minus_negative_lineage_score", "fibroblast_stromal_fraction"]
    )
    state_frames = []
    for state in sorted(prop["stromal_substate"].unique()):
        sub = prop[prop["stromal_substate"] == state].rename(columns={"pct_fibroblast_stromal_cells": "state_fraction"}).copy()
        for dataset in OUTCOME_DATASETS:
            stat = outcome_stats(sub, dataset, "sample_id", "healing_status", ["state_fraction"])
            if not stat.empty:
                stat["stromal_substate"] = state
                state_frames.append(stat)
    state_stats = pd.concat(state_frames, ignore_index=True) if state_frames else pd.DataFrame()

    score_frames = []
    for dataset in OUTCOME_DATASETS:
        score_frames.append(outcome_stats(sample_scores, dataset, "sample_id", "healing_status", score_metrics))
    score_stats = pd.concat(score_frames, ignore_index=True)

    combined = combined_evidence(
        pd.concat(
            [
                score_stats[["dataset", "metric", "diff_healer_minus_nonhealer", "permutation_p_two_sided", "lodo_direction"]],
                state_stats.assign(metric=lambda x: "state_fraction:" + x["stromal_substate"])[
                    ["dataset", "metric", "diff_healer_minus_nonhealer", "permutation_p_two_sided", "lodo_direction"]
                ],
            ],
            ignore_index=True,
        )
    )
    return score_stats, state_stats, combined


def write_summary(score_stats: pd.DataFrame, state_stats: pd.DataFrame, combined: pd.DataFrame, coverage: pd.DataFrame) -> None:
    def pick_metric(metric: str, dataset: str | None = None) -> str:
        if dataset:
            hit = score_stats[(score_stats["metric"] == metric) & (score_stats["dataset"] == dataset)]
            if hit.empty:
                hit = state_stats[(state_stats["stromal_substate"] == metric) & (state_stats["dataset"] == dataset)]
        else:
            hit = combined[combined["metric"] == metric]
        if hit.empty:
            return "NA"
        row = hit.iloc[0]
        if dataset:
            return (
                f"diff={row['diff_healer_minus_nonhealer']:.3f}, perm p={row['permutation_p_two_sided']:.4g}, "
                f"Cliff={row['cliffs_delta']:.3f}, LODO={row['lodo_direction']}"
            )
        return f"Fisher p={row['fisher_p']:.4g}, direction={row['replicated_direction']}, diffs={row['dataset_diffs']}"

    top_combined = combined.head(12)
    coverage_summary = coverage.groupby(["dataset", "panel"])["n_genes_present"].min().reset_index()
    lines = [
        "# Fibroblast/stromal substate hardening",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        "This analysis hardens the central stromal claim by assigning marker-panel stromal substates within the existing fibroblast/stromal compartment and testing all outcomes at the sample level.",
        "",
        "## Panel Coverage",
        "",
    ]
    for row in coverage_summary.itertuples():
        total = coverage[(coverage["dataset"] == row.dataset) & (coverage["panel"] == row.panel)]["n_panel_genes"].iloc[0]
        lines.append(f"- {row.dataset} / {row.panel}: at least {int(row.n_genes_present)}/{int(total)} panel genes present across samples.")

    lines.extend(
        [
            "",
            "## Main Score-Level Results",
            "",
            f"- GSE231643 active repair-remodeling z: {pick_metric('active_repair_remodeling_score_z', 'GSE231643_scRNA')}",
            f"- GSE165816 active repair-remodeling z: {pick_metric('active_repair_remodeling_score_z', 'GSE165816_scRNA')}",
            f"- Combined active repair-remodeling z: {pick_metric('active_repair_remodeling_score_z')}",
            f"- Combined active-minus-homeostatic z: {pick_metric('active_minus_homeostatic_z')}",
            f"- Combined repair-inflammatory z: {pick_metric('repair_inflammatory_z')}",
            "",
            "## Main Substate-Fraction Results",
            "",
        ]
    )
    for state in [
        "Active repair-remodeling stromal",
        "Homeostatic/quiescent-like stromal",
        "ECM-structural stromal",
        "Inflammatory-cytokine stromal",
        "Contractile/perivascular-like stromal",
        "Proliferative stromal",
    ]:
        lines.append(f"- {state}: {pick_metric('state_fraction:' + state)}")

    lines.extend(["", "## Top Combined Metrics", ""])
    for row in top_combined.itertuples():
        lines.append(
            f"- {row.metric}: Fisher p={row.fisher_p:.4g}, FDR={row.fdr:.4g}, direction={row.replicated_direction}, diffs={row.dataset_diffs}, LODO={row.dataset_lodo}"
        )

    lines.extend(
        [
            "",
            "## Interpretation Boundary",
            "",
            "- This is marker-panel substate hardening, not definitive reference-mapped fibroblast taxonomy.",
            "- State labels should be described as repair-remodeling, homeostatic/quiescent-like, contractile/perivascular-like, inflammatory-cytokine, and proliferative programs.",
            "- All outcome statistics are sample-level to avoid single-cell pseudoreplication.",
            "- These results can strengthen Figure 2-3, but formal spatial/protein validation is still missing.",
        ]
    )
    (OUT / "stromal_substate_validation_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    genes = selected_genes()
    panel_rows = []
    for panel_type, panel_dict in [("lineage_qc", CORE_MARKERS), ("stromal_state", STATE_PANELS)]:
        for panel, panel_genes in panel_dict.items():
            panel_rows.append({"panel_type": panel_type, "panel": panel, "genes": ";".join(panel_genes), "n_genes": len(panel_genes)})
    pd.DataFrame(panel_rows).to_csv(OUT / "stromal_substate_marker_panels.csv", index=False)

    masks = load_fibroblast_masks()
    gse231, cov231 = parse_gse231643(masks, genes)
    gse165, cov165 = parse_gse165816(masks, genes)

    cells = pd.concat([gse231, gse165], ignore_index=True, sort=False)
    cells = zscore_cell_scores(cells)
    cells.to_csv(OUT / "fibroblast_stromal_substate_cell_scores.csv", index=False)

    coverage = pd.concat([cov231, cov165], ignore_index=True)
    coverage.to_csv(OUT / "stromal_substate_panel_coverage.csv", index=False)

    sample_scores, prop, purity = aggregate_outputs(cells)
    sample_scores.to_csv(OUT / "stromal_substate_scores_by_sample.csv", index=False)
    prop.to_csv(OUT / "stromal_substate_proportions_by_sample.csv", index=False)
    purity.to_csv(OUT / "stromal_annotation_purity_by_sample.csv", index=False)

    score_stats, state_stats, combined = make_stats(sample_scores, prop, purity)
    score_stats.to_csv(OUT / "stromal_substate_score_outcome_stats.csv", index=False)
    state_stats.to_csv(OUT / "stromal_substate_fraction_outcome_stats.csv", index=False)
    combined.to_csv(OUT / "stromal_substate_combined_evidence.csv", index=False)

    write_summary(score_stats, state_stats, combined, coverage)
    log(f"Done. Results written to {OUT}")


if __name__ == "__main__":
    main()
