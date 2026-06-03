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


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
ROOT = REPO_ROOT
DOWNLOADS = ROOT / "data_source_audit_20260603" / "downloads"
RESULTS = PILOT / "results"
OUT = RESULTS / "niche_axis_validation_20260603"

OUTCOME_DATASETS = ["GSE231643_scRNA", "GSE165816_scRNA"]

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

INTERACTIONS = [
    {
        "interaction_id": "Fibroblast_to_Keratinocyte_FGF7_FGFR2",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Keratinocyte",
        "ligand_genes": ["FGF7"],
        "receptor_genes": ["FGFR2"],
        "axis_family": "epithelial_repair",
    },
    {
        "interaction_id": "Fibroblast_to_Keratinocyte_FGF10_FGFR2",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Keratinocyte",
        "ligand_genes": ["FGF10"],
        "receptor_genes": ["FGFR2"],
        "axis_family": "epithelial_repair",
    },
    {
        "interaction_id": "Fibroblast_to_Keratinocyte_HGF_MET",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Keratinocyte",
        "ligand_genes": ["HGF"],
        "receptor_genes": ["MET"],
        "axis_family": "growth_factor",
    },
    {
        "interaction_id": "Fibroblast_to_Endothelial_VEGFA_KDR",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Endothelial",
        "ligand_genes": ["VEGFA"],
        "receptor_genes": ["KDR"],
        "axis_family": "angiogenesis",
    },
    {
        "interaction_id": "Fibroblast_to_Endothelial_VEGFA_FLT1",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Endothelial",
        "ligand_genes": ["VEGFA"],
        "receptor_genes": ["FLT1"],
        "axis_family": "angiogenesis",
    },
    {
        "interaction_id": "Fibroblast_to_Endothelial_CXCL12_CXCR4",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Endothelial",
        "ligand_genes": ["CXCL12"],
        "receptor_genes": ["CXCR4"],
        "axis_family": "chemokine_repair",
    },
    {
        "interaction_id": "Fibroblast_to_Macrophage_CXCL12_CXCR4",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Macrophage_monocyte",
        "ligand_genes": ["CXCL12"],
        "receptor_genes": ["CXCR4"],
        "axis_family": "chemokine_repair",
    },
    {
        "interaction_id": "Fibroblast_to_Endothelial_ANGPT1_TEK",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Endothelial",
        "ligand_genes": ["ANGPT1"],
        "receptor_genes": ["TEK"],
        "axis_family": "angiogenesis",
    },
    {
        "interaction_id": "Fibroblast_to_Endothelial_ANGPT2_TEK",
        "source_cell": "Fibroblast_stromal",
        "target_cell": "Endothelial",
        "ligand_genes": ["ANGPT2"],
        "receptor_genes": ["TEK"],
        "axis_family": "angiogenesis",
    },
    {
        "interaction_id": "Endothelial_to_Pericyte_PDGFB_PDGFRB",
        "source_cell": "Endothelial",
        "target_cell": "Pericyte_smooth_muscle",
        "ligand_genes": ["PDGFB"],
        "receptor_genes": ["PDGFRB"],
        "axis_family": "vascular_maturation",
    },
    {
        "interaction_id": "Endothelial_to_Pericyte_JAG1_NOTCH3",
        "source_cell": "Endothelial",
        "target_cell": "Pericyte_smooth_muscle",
        "ligand_genes": ["JAG1"],
        "receptor_genes": ["NOTCH3"],
        "axis_family": "vascular_maturation",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_SPP1_ITGAV",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["SPP1"],
        "receptor_genes": ["ITGAV"],
        "axis_family": "immune_stromal",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_SPP1_ITGB1",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["SPP1"],
        "receptor_genes": ["ITGB1"],
        "axis_family": "immune_stromal",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_SPP1_CD44",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["SPP1"],
        "receptor_genes": ["CD44"],
        "axis_family": "immune_stromal",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_TGFB1_TGFBR2",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["TGFB1"],
        "receptor_genes": ["TGFBR2"],
        "axis_family": "immune_stromal",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_TGFB1_TGFBR1",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["TGFB1"],
        "receptor_genes": ["TGFBR1"],
        "axis_family": "immune_stromal",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_IL6_IL6R_IL6ST",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["IL6"],
        "receptor_genes": ["IL6R", "IL6ST"],
        "axis_family": "inflammatory_cytokine",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_TNF_TNFRSF1A",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["TNF"],
        "receptor_genes": ["TNFRSF1A"],
        "axis_family": "inflammatory_cytokine",
    },
    {
        "interaction_id": "Macrophage_to_Fibroblast_TNF_TNFRSF1B",
        "source_cell": "Macrophage_monocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["TNF"],
        "receptor_genes": ["TNFRSF1B"],
        "axis_family": "inflammatory_cytokine",
    },
    {
        "interaction_id": "Keratinocyte_to_Fibroblast_TGFB1_TGFBR2",
        "source_cell": "Keratinocyte",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["TGFB1"],
        "receptor_genes": ["TGFBR2"],
        "axis_family": "epithelial_stromal",
    },
    {
        "interaction_id": "Neutrophil_to_Fibroblast_IL6_IL6R_IL6ST",
        "source_cell": "Neutrophil",
        "target_cell": "Fibroblast_stromal",
        "ligand_genes": ["IL6"],
        "receptor_genes": ["IL6R", "IL6ST"],
        "axis_family": "inflammatory_cytokine",
    },
]

MARKER_GENES = sorted({gene for genes in MARKERS.values() for gene in genes})
LR_GENES = sorted({gene for item in INTERACTIONS for gene in item["ligand_genes"] + item["receptor_genes"]})
SELECTED_GENES = sorted(set(MARKER_GENES) | set(LR_GENES))
CELL_TYPES = list(MARKERS.keys()) + ["Unassigned"]


def log(message: str) -> None:
    print(f"[niche-axis] {message}", flush=True)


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


def assign_cell_types(total_umi: np.ndarray, gene_counts: dict[str, np.ndarray]) -> np.ndarray:
    n_cells = len(total_umi)
    log_cpm = {}
    for gene in MARKER_GENES:
        counts = gene_counts.get(gene)
        if counts is None:
            counts = np.zeros(n_cells, dtype=float)
        log_cpm[gene] = np.log1p(safe_cpm(counts.astype(float), total_umi))

    marker_scores = {}
    marker_hits = {}
    marker_umis = {}
    for cell_type, genes in MARKERS.items():
        present = [gene for gene in genes if gene in log_cpm]
        marker_scores[cell_type] = np.vstack([log_cpm[gene] for gene in present]).mean(axis=0)
        marker_hits[cell_type] = np.vstack([(gene_counts.get(gene, np.zeros(n_cells)) > 0) for gene in present]).sum(axis=0)
        marker_umis[cell_type] = np.vstack([gene_counts.get(gene, np.zeros(n_cells)) for gene in present]).sum(axis=0)

    marker_order = list(MARKERS.keys())
    score_mat = np.vstack([marker_scores[cell_type] for cell_type in marker_order]).T
    best_idx = np.argmax(score_mat, axis=1)
    best_type = np.array(marker_order, dtype=object)[best_idx]
    best_hits = np.zeros(n_cells)
    best_umi = np.zeros(n_cells)
    for idx, cell_type in enumerate(marker_order):
        mask = best_idx == idx
        best_hits[mask] = marker_hits[cell_type][mask]
        best_umi[mask] = marker_umis[cell_type][mask]
    return np.where((best_hits >= 2) | (best_umi >= 3), best_type, "Unassigned")


def aggregate_sample_celltypes(
    dataset: str,
    sample_id: str,
    healing_status: str,
    extra_meta: dict,
    total_umi: np.ndarray,
    gene_counts: dict[str, np.ndarray],
    present_genes: set[str],
) -> tuple[list[dict], list[dict]]:
    n_cells = len(total_umi)
    assigned = assign_cell_types(total_umi, gene_counts)
    log_cpm = {}
    for gene in LR_GENES:
        counts = gene_counts.get(gene)
        if counts is None:
            counts = np.zeros(n_cells, dtype=float)
        log_cpm[gene] = np.log1p(safe_cpm(counts.astype(float), total_umi))

    rows = []
    for cell_type in CELL_TYPES:
        mask = assigned == cell_type
        n_type = int(mask.sum())
        row = {
            "dataset": dataset,
            "sample_id": sample_id,
            "healing_status": healing_status,
            "cell_type_inferred": cell_type,
            "n_cells": n_type,
            "sample_total_cells": n_cells,
            "pct_cells": n_type / n_cells if n_cells else 0.0,
            **extra_meta,
        }
        for gene in LR_GENES:
            counts = gene_counts.get(gene, np.zeros(n_cells, dtype=float))
            if n_type:
                row[f"{gene}_mean_log1p_cpm"] = float(log_cpm[gene][mask].mean())
                row[f"{gene}_pct_detected"] = float((counts[mask] > 0).mean())
                row[f"{gene}_umi_sum"] = float(counts[mask].sum())
            else:
                row[f"{gene}_mean_log1p_cpm"] = 0.0
                row[f"{gene}_pct_detected"] = 0.0
                row[f"{gene}_umi_sum"] = 0.0
        rows.append(row)

    coverage = []
    for gene in LR_GENES:
        coverage.append(
            {
                "dataset": dataset,
                "sample_id": sample_id,
                "gene": gene,
                "gene_in_matrix": gene in present_genes,
            }
        )
    return rows, coverage


def parse_gse231643() -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Streaming GSE231643 RAW counts for focused niche-axis screen")
    tar_path = DOWNLOADS / "GSE231643_RAW.tar"
    sample_files = defaultdict(dict)
    rows = []
    coverage = []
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
            present_genes = set()
            for idx, line in enumerate(read_gzip_member_text(tar, files["features"]), start=1):
                parts = line.split("\t")
                symbol = parts[1] if len(parts) > 1 else parts[0]
                if symbol in SELECTED_GENES:
                    feature_gene_by_row[idx] = symbol
                    present_genes.add(symbol)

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

            sample_rows, sample_coverage = aggregate_sample_celltypes(
                "GSE231643_scRNA",
                f"{gsm}_{label}",
                healing_status,
                {"gsm": gsm, "sample": label},
                total_umi,
                gene_counts,
                present_genes,
            )
            rows.extend(sample_rows)
            coverage.extend(sample_coverage)
    return pd.DataFrame(rows), pd.DataFrame(coverage)


def parse_gse165816() -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Streaming GSE165816 RAW counts for focused niche-axis screen")
    meta = parse_series_matrix_metadata(DOWNLOADS / "GSE165816_series_matrix.txt.gz")
    keep = meta[(meta["tissue"] == "Foot skin") & (meta["disease"].isin(["DFU-healer", "DFU-nonhealer"]))].copy()
    keep["healing_status"] = keep["disease"].map({"DFU-healer": "Healer", "DFU-nonhealer": "Non-Healer"})
    keep["sample_code"] = keep["title"].str.extract(r"^(G\d+[A-Z]?)", expand=False)

    tar_path = DOWNLOADS / "GSE165816_RAW.tar"
    rows = []
    coverage = []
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
            present_genes = set()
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
                assert total_umi is not None
                total_umi += values
                if gene in gene_counts:
                    present_genes.add(gene)
                    gene_counts[gene] += values
            assert total_umi is not None
            sample_rows, sample_coverage = aggregate_sample_celltypes(
                "GSE165816_scRNA",
                f"{rec['gsm']}_{rec['sample_code']}",
                rec["healing_status"],
                {"gsm": rec["gsm"], "sample_code": rec["sample_code"], "disease": rec["disease"]},
                total_umi,
                gene_counts,
                present_genes,
            )
            rows.extend(sample_rows)
            coverage.extend(sample_coverage)
    return pd.DataFrame(rows), pd.DataFrame(coverage)


def mean_gene_expr(row: pd.Series, genes: list[str]) -> float:
    cols = [f"{gene}_mean_log1p_cpm" for gene in genes]
    return float(row[cols].astype(float).mean())


def mean_gene_detection(row: pd.Series, genes: list[str]) -> float:
    cols = [f"{gene}_pct_detected" for gene in genes]
    return float(row[cols].astype(float).mean())


def make_interaction_scores(expr: pd.DataFrame) -> pd.DataFrame:
    rows = []
    key_cols = ["dataset", "sample_id", "healing_status", "cell_type_inferred"]
    indexed = expr.set_index(key_cols)
    sample_meta = expr[["dataset", "sample_id", "healing_status"]].drop_duplicates()

    for rec in sample_meta.to_dict("records"):
        dataset = rec["dataset"]
        sample_id = rec["sample_id"]
        healing_status = rec["healing_status"]
        for interaction in INTERACTIONS:
            source_key = (dataset, sample_id, healing_status, interaction["source_cell"])
            target_key = (dataset, sample_id, healing_status, interaction["target_cell"])
            if source_key not in indexed.index or target_key not in indexed.index:
                continue
            source = indexed.loc[source_key]
            target = indexed.loc[target_key]
            ligand_expr = mean_gene_expr(source, interaction["ligand_genes"])
            receptor_expr = mean_gene_expr(target, interaction["receptor_genes"])
            ligand_detect = mean_gene_detection(source, interaction["ligand_genes"])
            receptor_detect = mean_gene_detection(target, interaction["receptor_genes"])
            expression_product = ligand_expr * receptor_expr
            source_fraction = float(source["pct_cells"])
            target_fraction = float(target["pct_cells"])
            abundance_weight = math.sqrt(max(source_fraction, 0.0) * max(target_fraction, 0.0))
            rows.append(
                {
                    "dataset": dataset,
                    "sample_id": sample_id,
                    "healing_status": healing_status,
                    "interaction_id": interaction["interaction_id"],
                    "axis_family": interaction["axis_family"],
                    "source_cell": interaction["source_cell"],
                    "target_cell": interaction["target_cell"],
                    "ligand_genes": "+".join(interaction["ligand_genes"]),
                    "receptor_genes": "+".join(interaction["receptor_genes"]),
                    "source_n_cells": int(source["n_cells"]),
                    "target_n_cells": int(target["n_cells"]),
                    "source_fraction": source_fraction,
                    "target_fraction": target_fraction,
                    "ligand_expr": ligand_expr,
                    "receptor_expr": receptor_expr,
                    "ligand_pct_detected": ligand_detect,
                    "receptor_pct_detected": receptor_detect,
                    "expression_product": expression_product,
                    "abundance_weighted_product": expression_product * abundance_weight,
                }
            )
    return pd.DataFrame(rows)


def exact_permutation(values: np.ndarray, labels: np.ndarray, positive_label: str = "Healer") -> dict:
    pos_mask = labels == positive_label
    n_pos = int(pos_mask.sum())
    observed = float(values[pos_mask].mean() - values[~pos_mask].mean())
    diffs = []
    for combo in itertools.combinations(range(len(values)), n_pos):
        mask = np.zeros(len(values), dtype=bool)
        mask[list(combo)] = True
        diffs.append(float(values[mask].mean() - values[~mask].mean()))
    diffs = np.array(diffs)
    return {
        "diff": observed,
        "p_two_sided": float((np.abs(diffs) >= abs(observed) - 1e-12).mean()),
        "p_positive_greater": float((diffs >= observed - 1e-12).mean()),
        "n_permutations": len(diffs),
    }


def cliffs_delta(pos: np.ndarray, neg: np.ndarray) -> float:
    wins = 0
    losses = 0
    for x in pos:
        for y in neg:
            if x > y:
                wins += 1
            elif x < y:
                losses += 1
    denom = len(pos) * len(neg)
    return float((wins - losses) / denom) if denom else np.nan


def bootstrap_ci(pos: np.ndarray, neg: np.ndarray, seed: int = 20260603, n_boot: int = 5000) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    diffs = []
    for _ in range(n_boot):
        p = rng.choice(pos, size=len(pos), replace=True)
        n = rng.choice(neg, size=len(neg), replace=True)
        diffs.append(float(p.mean() - n.mean()))
    return (float(np.percentile(diffs, 2.5)), float(np.percentile(diffs, 97.5)))


def lodo_direction(values: pd.Series, labels: pd.Series, units: pd.Series) -> str:
    full = float(values[labels == "Healer"].mean() - values[labels == "Non-Healer"].mean())
    full_sign = math.copysign(1.0, full) if full != 0 else 0.0
    same = 0
    total = 0
    for unit in units.tolist():
        keep = units != unit
        labs = labels[keep]
        vals = values[keep]
        if (labs == "Healer").sum() == 0 or (labs == "Non-Healer").sum() == 0:
            continue
        diff = float(vals[labs == "Healer"].mean() - vals[labs == "Non-Healer"].mean())
        if full_sign == 0 or diff == 0 or math.copysign(1.0, diff) == full_sign:
            same += 1
        total += 1
    return f"{same}/{total}"


def fdr_bh(pvalues: pd.Series) -> pd.Series:
    p = pvalues.astype(float).to_numpy()
    n = len(p)
    if n == 0:
        return pd.Series([], index=pvalues.index, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * n / (np.arange(n) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)
    out = np.empty(n, dtype=float)
    out[order] = adjusted
    return pd.Series(out, index=pvalues.index)


def outcome_stats(scores: pd.DataFrame) -> pd.DataFrame:
    long = scores.melt(
        id_vars=[
            "dataset",
            "sample_id",
            "healing_status",
            "interaction_id",
            "axis_family",
            "source_cell",
            "target_cell",
            "ligand_genes",
            "receptor_genes",
        ],
        value_vars=["expression_product", "abundance_weighted_product"],
        var_name="score_type",
        value_name="score",
    )

    rows = []
    group_cols = [
        "dataset",
        "interaction_id",
        "axis_family",
        "source_cell",
        "target_cell",
        "ligand_genes",
        "receptor_genes",
        "score_type",
    ]
    for keys, sub in long.groupby(group_cols):
        sub = sub[sub["healing_status"].isin(["Healer", "Non-Healer"])].copy()
        pos = sub[sub["healing_status"] == "Healer"]["score"].astype(float).to_numpy()
        neg = sub[sub["healing_status"] == "Non-Healer"]["score"].astype(float).to_numpy()
        if len(pos) < 2 or len(neg) < 2:
            continue
        perm = exact_permutation(sub["score"].astype(float).to_numpy(), sub["healing_status"].astype(str).to_numpy())
        ci_low, ci_high = bootstrap_ci(pos, neg)
        (
            dataset,
            interaction_id,
            axis_family,
            source_cell,
            target_cell,
            ligand_genes,
            receptor_genes,
            score_type,
        ) = keys
        rows.append(
            {
                "dataset": dataset,
                "interaction_id": interaction_id,
                "axis_family": axis_family,
                "source_cell": source_cell,
                "target_cell": target_cell,
                "ligand_genes": ligand_genes,
                "receptor_genes": receptor_genes,
                "score_type": score_type,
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
                "lodo_direction": lodo_direction(sub["score"].astype(float), sub["healing_status"].astype(str), sub["sample_id"].astype(str)),
            }
        )
    stats_df = pd.DataFrame(rows)
    if not stats_df.empty:
        stats_df["fdr_within_dataset_score_type"] = (
            stats_df.groupby(["dataset", "score_type"], group_keys=False)["permutation_p_two_sided"].apply(fdr_bh)
        )
    return stats_df


def combined_evidence(stats_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    group_cols = [
        "interaction_id",
        "axis_family",
        "source_cell",
        "target_cell",
        "ligand_genes",
        "receptor_genes",
        "score_type",
    ]
    for keys, sub in stats_df.groupby(group_cols):
        if set(sub["dataset"]) != set(OUTCOME_DATASETS):
            continue
        pvals = sub["permutation_p_two_sided"].clip(lower=1e-12).to_numpy()
        stat = -2 * np.log(pvals).sum()
        fisher_p = float(stats.chi2.sf(stat, 2 * len(pvals)))
        diffs = sub["diff_healer_minus_nonhealer"].to_numpy()
        direction = "positive" if (diffs > 0).all() else "negative" if (diffs < 0).all() else "mixed"
        rows.append(
            {
                "interaction_id": keys[0],
                "axis_family": keys[1],
                "source_cell": keys[2],
                "target_cell": keys[3],
                "ligand_genes": keys[4],
                "receptor_genes": keys[5],
                "score_type": keys[6],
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
        out["fdr_within_score_type"] = out.groupby("score_type", group_keys=False)["fisher_p"].apply(fdr_bh)
        out = out.sort_values(["score_type", "fisher_p", "interaction_id"])
    return out


def write_summary(stats_df: pd.DataFrame, combined: pd.DataFrame, coverage: pd.DataFrame) -> None:
    lines = [
        "# Focused niche-axis validation for DFU repair-state model",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        "This is a focused sample-level ligand-receptor screen across two DFU scRNA cohorts. It is intended to nominate repair-niche axes, not to replace full CellChat/LIANA analysis or experimental validation.",
        "",
        "## Gene Coverage",
        "",
    ]

    cov_summary = (
        coverage.groupby(["dataset", "gene"])["gene_in_matrix"]
        .all()
        .reset_index()
        .groupby("dataset")["gene_in_matrix"]
        .agg(["sum", "count"])
        .reset_index()
    )
    for row in cov_summary.itertuples():
        lines.append(f"- {row.dataset}: {int(row.sum)}/{int(row.count)} LR genes present in the matrix.")

    lines.extend(["", "## Top Replicated Healer-Enriched Axes", ""])
    aw = combined[combined["score_type"] == "abundance_weighted_product"].copy()
    positive = aw[aw["replicated_direction"] == "positive"].sort_values("fisher_p").head(8)
    if positive.empty:
        lines.append("- No replicated positive axes in the focused panel.")
    else:
        for row in positive.itertuples():
            lines.append(
                f"- {row.interaction_id}: Fisher p={row.fisher_p:.4g}, FDR={row.fdr_within_score_type:.4g}, diffs={row.dataset_diffs}, LODO={row.dataset_lodo}"
            )

    lines.extend(["", "## Top Replicated Non-Healer-Enriched Axes", ""])
    negative = aw[aw["replicated_direction"] == "negative"].sort_values("fisher_p").head(8)
    if negative.empty:
        lines.append("- No replicated negative axes in the focused panel.")
    else:
        for row in negative.itertuples():
            lines.append(
                f"- {row.interaction_id}: Fisher p={row.fisher_p:.4g}, FDR={row.fdr_within_score_type:.4g}, diffs={row.dataset_diffs}, LODO={row.dataset_lodo}"
            )

    lines.extend(["", "## HGF/MET Boundary", ""])
    hgf = stats_df[stats_df["interaction_id"].str.contains("HGF_MET", regex=False)].copy()
    if hgf.empty:
        lines.append("- HGF/MET was not evaluable in this focused screen.")
    else:
        for row in hgf[hgf["score_type"] == "abundance_weighted_product"].itertuples():
            lines.append(
                f"- {row.dataset} {row.interaction_id}: diff={row.diff_healer_minus_nonhealer:.4g}, perm p={row.permutation_p_two_sided:.4g}, LODO={row.lodo_direction}"
            )

    lines.extend(
        [
            "",
            "## Interpretation Boundary",
            "",
            "- These scores are sample-level ligand expression x receptor expression products, with an abundance-weighted version that also reflects source/target cell fractions.",
            "- The results are directional and hypothesis-generating because cell types are marker-inferred and interactions are a focused curated panel.",
            "- Axes with replicated direction across both scRNA cohorts are stronger than single-cohort nominal hits.",
            "- Nominal p values and FDR are both reported; the manuscript should avoid causal wording unless an orthogonal validation layer is added.",
        ]
    )
    (OUT / "niche_axis_validation_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    gse231643_expr, gse231643_cov = parse_gse231643()
    gse165816_expr, gse165816_cov = parse_gse165816()
    expr = pd.concat([gse231643_expr, gse165816_expr], ignore_index=True, sort=False)
    coverage = pd.concat([gse231643_cov, gse165816_cov], ignore_index=True)

    expr.to_csv(OUT / "sample_celltype_lr_gene_expression.csv", index=False)
    coverage.to_csv(OUT / "lr_gene_coverage_by_sample.csv", index=False)

    scores = make_interaction_scores(expr)
    scores.to_csv(OUT / "niche_interaction_scores_by_sample.csv", index=False)

    stats_df = outcome_stats(scores)
    stats_df.to_csv(OUT / "niche_interaction_outcome_stats.csv", index=False)

    combined = combined_evidence(stats_df)
    combined.to_csv(OUT / "niche_interaction_combined_evidence.csv", index=False)

    write_summary(stats_df, combined, coverage)
    log(f"Done. Results written to {OUT}")


if __name__ == "__main__":
    main()
