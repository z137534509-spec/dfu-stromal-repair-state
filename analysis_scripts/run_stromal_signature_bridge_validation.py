from __future__ import annotations

import gzip
import io
import math
import re
import tarfile
from collections import defaultdict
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
OUT = RESULTS / "stromal_signature_bridge_20260603"

SCRNA_DATASETS = ["GSE231643_scRNA", "GSE165816_scRNA"]
META_COLS = [
    "dataset",
    "sample_id",
    "healing_status",
    "n_total_cells",
    "n_fibroblast_stromal_cells",
    "fibroblast_stromal_fraction",
]


def log(message: str) -> None:
    print(f"[stromal-signature] {message}", flush=True)


def read_gzip_member_text(tar: tarfile.TarFile, name: str):
    member = tar.getmember(name)
    with tar.extractfile(member) as raw:
        assert raw is not None
        with gzip.GzipFile(fileobj=raw) as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8", errors="replace"):
                yield line.rstrip("\n")


def load_fibroblast_masks() -> dict[tuple[str, str], dict]:
    log("Loading existing marker-inferred cell assignments")
    usecols = ["dataset", "sample_id", "cell_id", "healing_status", "cell_type_inferred"]
    cells = pd.read_csv(CELL_SOURCE / "cell_level_broad_assignments_and_scores.csv", usecols=usecols)
    cells = cells[(cells["dataset"].isin(SCRNA_DATASETS)) & (cells["healing_status"].isin(["Healer", "Non-Healer"]))].copy()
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


def sample_record(
    dataset: str,
    sample_id: str,
    mask_meta: dict,
    total_fibro_umi: float,
    gene_sums: dict[str, float],
    extra_meta: dict | None = None,
) -> dict:
    record = {
        "dataset": dataset,
        "sample_id": sample_id,
        "healing_status": mask_meta["healing_status"],
        "n_total_cells": mask_meta["n_total_cells"],
        "n_fibroblast_stromal_cells": mask_meta["n_fibroblast_stromal_cells"],
        "fibroblast_stromal_fraction": mask_meta["fibroblast_stromal_fraction"],
        "total_fibroblast_stromal_umi": total_fibro_umi,
    }
    if extra_meta:
        record.update(extra_meta)
    if total_fibro_umi > 0:
        for gene, value in gene_sums.items():
            if value > 0:
                record[gene] = math.log1p(value / total_fibro_umi * 1_000_000.0)
    return record


def parse_gse231643_fibroblast_pseudobulk(masks: dict[tuple[str, str], dict]) -> list[dict]:
    log("Aggregating GSE231643 fibroblast/stromal pseudobulk expression")
    tar_path = DOWNLOADS / "GSE231643_RAW.tar"
    sample_files = defaultdict(dict)
    records = []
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
            mask = mask_meta["mask"]
            n_barcodes = sum(1 for _ in read_gzip_member_text(tar, files["barcodes"]))
            if n_barcodes != len(mask):
                raise ValueError(f"Cell count mismatch for {sample_id}: {n_barcodes} vs {len(mask)}")

            feature_gene_by_row = {}
            for idx, line in enumerate(read_gzip_member_text(tar, files["features"]), start=1):
                parts = line.split("\t")
                symbol = parts[1] if len(parts) > 1 else parts[0]
                if symbol:
                    feature_gene_by_row[idx] = symbol

            gene_sums = defaultdict(float)
            total_fibro_umi = 0.0
            in_body = False
            for line in read_gzip_member_text(tar, files["matrix"]):
                if line.startswith("%"):
                    continue
                if not in_body:
                    in_body = True
                    continue
                row_s, col_s, val_s = line.split()[:3]
                col = int(col_s) - 1
                if col >= len(mask) or not mask[col]:
                    continue
                val = float(val_s)
                gene = feature_gene_by_row.get(int(row_s))
                if not gene:
                    continue
                gene_sums[gene] += val
                total_fibro_umi += val

            records.append(
                sample_record(
                    "GSE231643_scRNA",
                    sample_id,
                    mask_meta,
                    total_fibro_umi,
                    gene_sums,
                    {"gsm": gsm, "sample": label},
                )
            )
    return records


def parse_gse165816_fibroblast_pseudobulk(masks: dict[tuple[str, str], dict]) -> list[dict]:
    log("Aggregating GSE165816 fibroblast/stromal pseudobulk expression")
    meta = parse_series_matrix_metadata(DOWNLOADS / "GSE165816_series_matrix.txt.gz")
    keep = meta[(meta["tissue"] == "Foot skin") & (meta["disease"].isin(["DFU-healer", "DFU-nonhealer"]))].copy()
    keep["sample_code"] = keep["title"].str.extract(r"^(G\d+[A-Z]?)", expand=False)

    tar_path = DOWNLOADS / "GSE165816_RAW.tar"
    records = []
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
            mask = mask_meta["mask"]
            name = name_by_gsm.get(rec["gsm"])
            if not name:
                continue

            gene_sums = defaultdict(float)
            total_fibro_umi = 0.0
            for i, line in enumerate(read_gzip_member_text(tar, name)):
                if i == 0:
                    n_cells = len(line.split(","))
                    if n_cells != len(mask):
                        raise ValueError(f"Cell count mismatch for {sample_id}: {n_cells} vs {len(mask)}")
                    continue
                gene, values_s = line.split(",", 1)
                values = np.fromstring(values_s, sep=",", dtype=float)
                if len(values) != len(mask):
                    values = np.resize(values, len(mask))
                value = float(values[mask].sum())
                if value > 0:
                    gene_sums[gene] += value
                    total_fibro_umi += value

            records.append(
                sample_record(
                    "GSE165816_scRNA",
                    sample_id,
                    mask_meta,
                    total_fibro_umi,
                    gene_sums,
                    {"gsm": rec["gsm"], "sample_code": rec["sample_code"], "disease": rec["disease"]},
                )
            )
    return records


def gene_filter_reason(gene: str) -> str:
    if not isinstance(gene, str) or not gene:
        return "missing_symbol"
    upper = gene.upper()
    if upper.startswith("MT-") or upper.startswith("MTRNR"):
        return "mitochondrial"
    if upper.startswith("RPL") or upper.startswith("RPS"):
        return "ribosomal"
    if re.match(r"^HB[ABDEGQMZ]", upper):
        return "hemoglobin"
    if upper.startswith("IGH") or upper.startswith("IGK") or upper.startswith("IGL"):
        return "immunoglobulin"
    if upper in {"MALAT1", "XIST", "TSIX"}:
        return "technical_or_sex_linked"
    return ""


def gene_columns(matrix: pd.DataFrame) -> list[str]:
    return [col for col in matrix.columns if col not in set(META_COLS + ["total_fibroblast_stromal_umi", "gsm", "sample", "sample_code", "disease"])]


def compute_gene_stats(matrix: pd.DataFrame) -> pd.DataFrame:
    rows = []
    genes = gene_columns(matrix)
    for dataset in SCRNA_DATASETS:
        sub = matrix[matrix["dataset"] == dataset].copy()
        pos_mask = sub["healing_status"].eq("Healer").to_numpy()
        neg_mask = sub["healing_status"].eq("Non-Healer").to_numpy()
        for gene in genes:
            values = sub[gene].astype(float).to_numpy()
            pos = values[pos_mask]
            neg = values[neg_mask]
            if len(pos) < 2 or len(neg) < 2:
                continue
            mean_all = float(values.mean())
            detected_samples = int((values > 0).sum())
            diff = float(pos.mean() - neg.mean())
            try:
                welch_p = float(stats.ttest_ind(pos, neg, equal_var=False).pvalue)
            except Exception:
                welch_p = np.nan
            rows.append(
                {
                    "dataset": dataset,
                    "gene": gene,
                    "mean_expr_all": mean_all,
                    "detected_samples": detected_samples,
                    "n_samples": len(values),
                    "mean_healer": float(pos.mean()),
                    "mean_nonhealer": float(neg.mean()),
                    "diff_healer_minus_nonhealer": diff,
                    "welch_p": welch_p,
                    "cliffs_delta": cliffs_delta(pos, neg),
                    "filter_reason": gene_filter_reason(gene),
                }
            )
    out = pd.DataFrame(rows)
    if not out.empty:
        out["welch_fdr_within_dataset"] = out.groupby("dataset", group_keys=False)["welch_p"].apply(lambda x: fdr_bh(x.fillna(1.0)))
    return out


def select_consensus_signature(gene_stats: pd.DataFrame, n_genes: int = 30) -> pd.DataFrame:
    usable = gene_stats[
        (gene_stats["filter_reason"] == "")
        & (gene_stats["mean_expr_all"] >= 0.10)
        & (gene_stats["detected_samples"] >= 3)
    ].copy()
    wide = usable.pivot(index="gene", columns="dataset", values=["diff_healer_minus_nonhealer", "mean_expr_all", "detected_samples", "welch_p", "cliffs_delta"])
    wide.columns = [f"{a}__{b}" for a, b in wide.columns]
    wide = wide.reset_index()
    for dataset in SCRNA_DATASETS:
        if f"diff_healer_minus_nonhealer__{dataset}" not in wide.columns:
            raise ValueError(f"Missing stats for {dataset}")

    wide["min_mean_expr"] = wide[[f"mean_expr_all__{d}" for d in SCRNA_DATASETS]].min(axis=1)
    wide["min_detected_samples"] = wide[[f"detected_samples__{d}" for d in SCRNA_DATASETS]].min(axis=1)
    wide["positive_direction"] = (wide[f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[0]}"] > 0) & (
        wide[f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[1]}"] > 0
    )
    wide["negative_direction"] = (wide[f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[0]}"] < 0) & (
        wide[f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[1]}"] < 0
    )
    wide["positive_rank_score"] = wide[f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[0]}"].rank(ascending=False) + wide[
        f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[1]}"
    ].rank(ascending=False)
    wide["negative_rank_score"] = wide[f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[0]}"].rank(ascending=True) + wide[
        f"diff_healer_minus_nonhealer__{SCRNA_DATASETS[1]}"
    ].rank(ascending=True)

    positive = wide[wide["positive_direction"]].sort_values(["positive_rank_score", "gene"]).head(n_genes).copy()
    positive["signature_direction"] = "healer_enriched_stromal"
    positive["signature_rank"] = np.arange(1, len(positive) + 1)
    negative = wide[wide["negative_direction"]].sort_values(["negative_rank_score", "gene"]).head(n_genes).copy()
    negative["signature_direction"] = "nonhealer_enriched_stromal"
    negative["signature_rank"] = np.arange(1, len(negative) + 1)
    return pd.concat([positive, negative], ignore_index=True, sort=False)


def sample_number(external_id: str) -> int | None:
    match = re.match(r"Sample(\d+)_", str(external_id))
    return int(match.group(1)) if match else None


def parse_gse134431_full_bulk() -> pd.DataFrame:
    log("Parsing full GSE134431 bulk RPKM matrix")
    xlsx = DOWNLOADS / "GSE134431_181016_diabetic_rna-seq_results.gene.rpkm.xlsx"
    sample_sheet = pd.read_excel(xlsx, sheet_name="Samples")
    sample_meta = {}
    for _, row in sample_sheet.iterrows():
        sid = row["Sample ID"]
        group = row["Group"]
        status = "DFS"
        number = sample_number(row["External ID"])
        if group == "DFU":
            if number in {9, 10, 11, 12, 13, 14, 15}:
                status = "Healer"
            elif number in {16, 17, 18, 19, 20, 22}:
                status = "Non-Healer"
            else:
                status = ""
        sample_meta[sid] = {
            "dataset": "GSE134431_bulk",
            "sample_id": sid,
            "external_id": row["External ID"],
            "patient_id": row["Patient ID"],
            "group": group,
            "healing_status": status,
        }

    raw = pd.read_excel(xlsx, sheet_name="181016_diabetic_rna-seq_results", header=None)
    sample_ids = raw.iloc[6, 1:22].tolist()
    data = raw.iloc[7:, 0:22].copy()
    data.columns = ["gene"] + sample_ids
    data = data.dropna(subset=["gene"])
    for sid in sample_ids:
        data[sid] = pd.to_numeric(data[sid], errors="coerce").fillna(0.0)
    data = data.groupby("gene", as_index=False)[sample_ids].mean()

    matrix = pd.DataFrame([sample_meta[sid] for sid in sample_ids])
    gene_expr = data.set_index("gene")[sample_ids].T
    gene_expr.index.name = "sample_id"
    gene_expr = np.log1p(gene_expr).reset_index()
    matrix = matrix.merge(gene_expr, on="sample_id", how="left")
    return matrix


def zscore_columns(df: pd.DataFrame, genes: list[str]) -> pd.DataFrame:
    out = pd.DataFrame(index=df.index)
    for gene in genes:
        values = df[gene].astype(float)
        sd = values.std(ddof=0)
        out[gene] = 0.0 if not np.isfinite(sd) or sd == 0 else (values - values.mean()) / sd
    return out


def score_signature(matrix: pd.DataFrame, signature: pd.DataFrame, layer_name: str, restrict_to_outcome: bool = False) -> pd.DataFrame:
    positive_genes = signature[signature["signature_direction"] == "healer_enriched_stromal"]["gene"].tolist()
    negative_genes = signature[signature["signature_direction"] == "nonhealer_enriched_stromal"]["gene"].tolist()
    available_positive = [gene for gene in positive_genes if gene in matrix.columns]
    available_negative = [gene for gene in negative_genes if gene in matrix.columns]

    score_base = matrix.copy()
    if restrict_to_outcome:
        score_base = score_base[score_base["healing_status"].isin(["Healer", "Non-Healer"])].copy()

    frames = []
    for dataset, sub in score_base.groupby("dataset", sort=False):
        sub = sub.copy()
        pos_z = zscore_columns(sub, available_positive) if available_positive else pd.DataFrame(index=sub.index)
        neg_z = zscore_columns(sub, available_negative) if available_negative else pd.DataFrame(index=sub.index)
        scored = sub[[col for col in sub.columns if col in META_COLS or col in ["external_id", "patient_id", "group"]]].copy()
        scored["analysis_layer"] = layer_name
        scored["n_healer_signature_genes_available"] = len(available_positive)
        scored["n_nonhealer_signature_genes_available"] = len(available_negative)
        scored["healer_stromal_signature_score"] = pos_z.mean(axis=1) if len(available_positive) else 0.0
        scored["nonhealer_stromal_signature_score"] = neg_z.mean(axis=1) if len(available_negative) else 0.0
        scored["stromal_signature_balance"] = scored["healer_stromal_signature_score"] - scored["nonhealer_stromal_signature_score"]
        frames.append(scored)
    return pd.concat(frames, ignore_index=True, sort=False)


def score_outcome_stats(scores: pd.DataFrame, dataset: str, metrics: list[str]) -> pd.DataFrame:
    rows = []
    sub = scores[(scores["dataset"] == dataset) & (scores["healing_status"].isin(["Healer", "Non-Healer"]))].copy()
    for metric in metrics:
        m = sub[["sample_id", "healing_status", metric]].dropna()
        pos = m[m["healing_status"] == "Healer"][metric].astype(float).to_numpy()
        neg = m[m["healing_status"] == "Non-Healer"][metric].astype(float).to_numpy()
        if len(pos) < 2 or len(neg) < 2:
            continue
        perm = exact_permutation(m[metric].astype(float).to_numpy(), m["healing_status"].astype(str).to_numpy())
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
                "lodo_direction": lodo_direction(m[metric].astype(float), m["healing_status"].astype(str), m["sample_id"].astype(str)),
            }
        )
    return pd.DataFrame(rows)


def write_summary(signature: pd.DataFrame, bulk_scores: pd.DataFrame, bulk_stats: pd.DataFrame) -> None:
    pos_genes = signature[signature["signature_direction"] == "healer_enriched_stromal"].sort_values("signature_rank")["gene"].head(15).tolist()
    neg_genes = signature[signature["signature_direction"] == "nonhealer_enriched_stromal"].sort_values("signature_rank")["gene"].head(15).tolist()

    def stat_line(metric: str) -> str:
        hit = bulk_stats[bulk_stats["metric"] == metric]
        if hit.empty:
            return "NA"
        row = hit.iloc[0]
        return (
            f"diff={row['diff_healer_minus_nonhealer']:.3f}, perm p={row['permutation_p_two_sided']:.4g}, "
            f"Cliff={row['cliffs_delta']:.3f}, LODO={row['lodo_direction']}"
        )

    balance_hit = bulk_stats[bulk_stats["metric"] == "stromal_signature_balance"]
    if not balance_hit.empty and balance_hit.iloc[0]["diff_healer_minus_nonhealer"] > 0 and balance_hit.iloc[0]["permutation_p_two_sided"] <= 0.10:
        decision = "The scRNA-derived stromal signature shows supportive external bulk outcome validation."
    elif not balance_hit.empty and balance_hit.iloc[0]["diff_healer_minus_nonhealer"] > 0:
        decision = "The scRNA-derived stromal signature is directionally supportive in bulk but not statistically strong."
    else:
        decision = "The scRNA-derived stromal signature does not validate as a bulk outcome score."

    present_pos = int(bulk_scores["n_healer_signature_genes_available"].iloc[0]) if len(bulk_scores) else 0
    present_neg = int(bulk_scores["n_nonhealer_signature_genes_available"].iloc[0]) if len(bulk_scores) else 0
    lines = [
        "# scRNA-derived stromal signature bridge validation",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        decision,
        "",
        "## Signature Construction",
        "",
        "- Fibroblast/stromal pseudobulk expression was aggregated from GSE231643 and GSE165816 scRNA using the existing marker-inferred cell assignments.",
        "- Genes were selected only from scRNA consensus direction and then tested in GSE134431 bulk outcome samples.",
        "- Mitochondrial, ribosomal, hemoglobin, immunoglobulin, MALAT1, and sex-linked technical genes were excluded before signature selection.",
        f"- Bulk coverage: {present_pos}/30 healer-enriched genes and {present_neg}/30 nonhealer-enriched genes were available.",
        "",
        "## Top Healer-Enriched Stromal Signature Genes",
        "",
        "- " + ", ".join(pos_genes),
        "",
        "## Top Non-Healer-Enriched Stromal Signature Genes",
        "",
        "- " + ", ".join(neg_genes),
        "",
        "## GSE134431 Bulk Outcome Validation",
        "",
        f"- Healer stromal signature score: {stat_line('healer_stromal_signature_score')}",
        f"- Non-healer stromal signature score: {stat_line('nonhealer_stromal_signature_score')}",
        f"- Stromal signature balance: {stat_line('stromal_signature_balance')}",
        "",
        "## Interpretation Boundary",
        "",
        "- This is a bulk-scRNA bridge, not proof that the same cells are directly measured in bulk.",
        "- Because the signature was derived from public scRNA cohorts with small donor counts, it should support the repair-state model rather than serve as a standalone clinical predictor.",
        "- A positive bulk bridge would support main-text inclusion; a null bridge should be reported as a boundary and keep the manuscript centered on scRNA donor-level evidence.",
    ]
    (OUT / "stromal_signature_bridge_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    masks = load_fibroblast_masks()
    records = []
    records.extend(parse_gse231643_fibroblast_pseudobulk(masks))
    records.extend(parse_gse165816_fibroblast_pseudobulk(masks))
    sc_matrix = pd.DataFrame(records).fillna(0.0)
    sc_matrix.to_csv(OUT / "scrna_fibroblast_stromal_pseudobulk_logcpm.csv", index=False)

    gene_stats = compute_gene_stats(sc_matrix)
    gene_stats.to_csv(OUT / "scrna_fibroblast_stromal_gene_stats.csv", index=False)

    signature = select_consensus_signature(gene_stats, n_genes=30)
    signature.to_csv(OUT / "scrna_consensus_stromal_signature_genes.csv", index=False)

    sc_scores = score_signature(sc_matrix, signature, "scRNA_fibroblast_stromal_pseudobulk", restrict_to_outcome=True)
    sc_scores.to_csv(OUT / "scrna_stromal_signature_scores.csv", index=False)
    sc_stats = pd.concat(
        [
            score_outcome_stats(sc_scores, dataset, ["healer_stromal_signature_score", "nonhealer_stromal_signature_score", "stromal_signature_balance"])
            for dataset in SCRNA_DATASETS
        ],
        ignore_index=True,
    )
    sc_stats.to_csv(OUT / "scrna_stromal_signature_outcome_stats.csv", index=False)

    bulk_matrix = parse_gse134431_full_bulk()
    bulk_matrix.to_csv(OUT / "gse134431_full_bulk_logrpkm_matrix.csv", index=False)
    bulk_scores = score_signature(bulk_matrix, signature, "GSE134431_bulk", restrict_to_outcome=False)
    bulk_scores.to_csv(OUT / "gse134431_stromal_signature_scores.csv", index=False)
    bulk_stats = score_outcome_stats(
        bulk_scores,
        "GSE134431_bulk",
        ["healer_stromal_signature_score", "nonhealer_stromal_signature_score", "stromal_signature_balance"],
    )
    bulk_stats.to_csv(OUT / "gse134431_stromal_signature_outcome_stats.csv", index=False)

    write_summary(signature, bulk_scores, bulk_stats)
    log(f"Done. Results written to {OUT}")


if __name__ == "__main__":
    main()
