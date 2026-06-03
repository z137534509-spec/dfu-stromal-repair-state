from __future__ import annotations

import csv
import gzip
import io
import math
import re
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from run_repair_readiness_validation import GENES, group_stats, score_modules


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
ROOT = REPO_ROOT
DOWNLOADS = ROOT / "data_source_audit_20260603" / "downloads"
RESULTS = PILOT / "results" / "external_validation_20260603"


def log(message: str) -> None:
    print(f"[external] {message}", flush=True)


def parse_series_matrix_metadata(series_gz: Path) -> pd.DataFrame:
    selected = []
    with gzip.open(series_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!Sample_geo_accession") or line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1"):
                selected.append(line.rstrip("\n").split("\t"))
    accession_row = next(row for row in selected if row[0] == "!Sample_geo_accession")
    accessions = [x.strip('"') for x in accession_row[1:]]
    meta = {gsm: {"gsm": gsm} for gsm in accessions}
    for row in selected:
        key = row[0]
        values = [x.strip('"') for x in row[1:]]
        if key != "!Sample_geo_accession":
            for gsm, value in zip(accessions, values):
                if key == "!Sample_title":
                    meta[gsm]["title"] = value
                elif ": " in value:
                    k, v = value.split(": ", 1)
                    meta[gsm][k.lower().replace(" ", "_")] = v
    return pd.DataFrame(meta.values())


def read_gzip_member_text(tar: tarfile.TarFile, name: str):
    member = tar.getmember(name)
    with tar.extractfile(member) as raw:
        assert raw is not None
        with gzip.GzipFile(fileobj=raw) as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8", errors="replace"):
                yield line.rstrip("\n")


def parse_gse165816_scrna() -> pd.DataFrame:
    log("Streaming GSE165816 RAW counts for locked-module external scRNA validation")
    meta = parse_series_matrix_metadata(DOWNLOADS / "GSE165816_series_matrix.txt.gz")
    keep = meta[
        (meta["tissue"] == "Foot skin")
        & (meta["disease"].isin(["DFU-healer", "DFU-nonhealer"]))
    ].copy()
    keep["healing_status"] = keep["disease"].map({"DFU-healer": "Healer", "DFU-nonhealer": "Non-Healer"})
    keep["sample_code"] = keep["title"].str.extract(r"^(G\d+[A-Z]?)", expand=False)

    tar_path = DOWNLOADS / "GSE165816_RAW.tar"
    rows = []
    with tarfile.open(tar_path, "r") as tar:
        name_by_gsm = {}
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_(G\d+[A-Z]?)counts\.csv\.gz$", name)
            if match:
                name_by_gsm[match.group(1)] = name

        for rec in keep.to_dict("records"):
            gsm = rec["gsm"]
            name = name_by_gsm.get(gsm)
            if not name:
                continue
            gene_umi = {gene: 0.0 for gene in GENES}
            detected_cells = {gene: 0 for gene in GENES}
            total_umi = 0.0
            n_cells = 0
            for i, line in enumerate(read_gzip_member_text(tar, name)):
                parts = line.split(",")
                if i == 0:
                    n_cells = len(parts)
                    continue
                gene = parts[0]
                values = [float(x) for x in parts[1:] if x != ""]
                row_sum = float(sum(values))
                total_umi += row_sum
                if gene in gene_umi:
                    gene_umi[gene] += row_sum
                    detected_cells[gene] += sum(1 for x in values if x > 0)
            for gene in GENES:
                cpm = gene_umi[gene] / total_umi * 1_000_000 if total_umi else 0.0
                rows.append(
                    {
                        "dataset": "GSE165816_scRNA",
                        "sample_id": f"{gsm}_{rec['sample_code']}",
                        "gsm": gsm,
                        "sample_code": rec["sample_code"],
                        "title": rec["title"],
                        "healing_status": rec["healing_status"],
                        "disease": rec["disease"],
                        "tissue": rec["tissue"],
                        "n_cells": n_cells,
                        "total_umi": total_umi,
                        "gene": gene,
                        "gene_umi": gene_umi[gene],
                        "cpm": cpm,
                        "log1p_cpm": math.log1p(cpm),
                        "detected_cells": detected_cells[gene],
                        "pct_detected_cells": detected_cells[gene] / n_cells if n_cells else 0.0,
                    }
                )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "gse165816_gene_expression_normalized.csv", index=False)
    keep.to_csv(RESULTS / "gse165816_dfu_footskin_samples_used.csv", index=False)
    return df


def sample_number(external_id: str) -> int | None:
    match = re.match(r"Sample(\d+)_", str(external_id))
    return int(match.group(1)) if match else None


def parse_gse134431_bulk() -> pd.DataFrame:
    log("Parsing GSE134431 RPKM matrix for external bulk outcome validation")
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
    data = data[data["gene"].isin(GENES)]

    rows = []
    for _, rec in data.iterrows():
        gene = rec["gene"]
        for sid in sample_ids:
            meta = sample_meta.get(sid, {})
            value = float(rec[sid])
            rows.append(
                {
                    "dataset": "GSE134431_bulk",
                    "sample_id": sid,
                    "external_id": meta.get("external_id", ""),
                    "patient_id": meta.get("patient_id", ""),
                    "group": meta.get("group", ""),
                    "healing_status": meta.get("healing_status", ""),
                    "gene": gene,
                    "rpkm": value,
                    "log1p_rpkm": math.log1p(value),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "gse134431_gene_expression_for_modules.csv", index=False)
    pd.DataFrame(sample_meta.values()).to_csv(RESULTS / "gse134431_samples_used.csv", index=False)
    return df


def lodo_summary(df: pd.DataFrame, score: str) -> str:
    hit = df[(df["score"] == score) & (df["dropped_unit"] == "__summary__")]
    return str(hit.iloc[0]["same_direction_as_full"]) if len(hit) else ""


def pick_stat(df: pd.DataFrame, score: str) -> dict:
    hit = df[df["score"] == score]
    return hit.iloc[0].to_dict() if len(hit) else {}


def write_summary(
    gse165_stats: pd.DataFrame,
    gse165_lodo: pd.DataFrame,
    gse134_stats: pd.DataFrame,
    gse134_lodo: pd.DataFrame,
    gse134_context_stats: pd.DataFrame,
) -> None:
    s165 = pick_stat(gse165_stats, "repair_readiness_index")
    s134 = pick_stat(gse134_stats, "repair_readiness_index")
    s134_context = pick_stat(gse134_context_stats, "repair_readiness_index")
    pass165 = bool(s165) and s165["mean_diff_positive_minus_negative"] > 0 and s165["permutation_p_two_sided"] <= 0.10
    pass134 = bool(s134) and s134["mean_diff_positive_minus_negative"] > 0 and s134["permutation_p_two_sided"] <= 0.10
    if pass165 and pass134:
        decision = "外部验证通过两层 outcome 数据，repair-readiness 路线值得进入细胞类型和空间机制分析。"
    elif pass165 or pass134:
        decision = "外部验证只有一层 outcome 数据通过，路线仍可谨慎推进，但文章定位需要降低，必须补细胞类型证据。"
    else:
        decision = "外部 outcome 验证未通过，建议停止 repair-readiness 文章路线。"

    text = [
        "# External validation of DFU repair-readiness score",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        decision,
        "",
        "The module genes were locked before this external run. No genes were added, removed, or reweighted using the external datasets.",
        "",
        "## GSE165816 scRNA Foot-Skin Outcome Validation",
        "",
        f"- Repair-readiness index, Healer minus Non-Healer: {s165.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Exact permutation two-sided p: {s165.get('permutation_p_two_sided', float('nan')):.4g}",
        f"- Cliff's delta: {s165.get('cliffs_delta_positive_vs_negative', float('nan')):.3f}",
        f"- Leave-one-sample-out direction: {lodo_summary(gse165_lodo, 'repair_readiness_index')}",
        "",
        "## GSE134431 Bulk Outcome Validation",
        "",
        f"- Repair-readiness index, Healer minus Non-Healer: {s134.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Exact permutation two-sided p: {s134.get('permutation_p_two_sided', float('nan')):.4g}",
        f"- Cliff's delta: {s134.get('cliffs_delta_positive_vs_negative', float('nan')):.3f}",
        f"- Leave-one-sample-out direction: {lodo_summary(gse134_lodo, 'repair_readiness_index')}",
        "",
        "## GSE134431 DFU-vs-DFS Context",
        "",
        f"- Repair-readiness index, DFU minus DFS: {s134_context.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Exact permutation two-sided p: {s134_context.get('permutation_p_two_sided', float('nan')):.4g}",
        "",
        "## Interpretation Boundary",
        "",
        "- Passing outcome validation supports a repair-state framework, not an HGF/MET causal-target claim.",
        "- GSE165816 is strong for sample-level scRNA outcome validation but is close to the established DFU single-cell literature, so novelty still depends on cell-type/source and spatial interpretation.",
        "- GSE134431 is bulk tissue and should be treated as outcome-level transcriptomic support, not cell-source evidence.",
        "- Next required analysis: cell-type-level module scoring and donor-level localization/communication-axis tiering.",
    ]
    (RESULTS / "external_validation_summary.md").write_text("\n".join(text) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)

    gse165_expr = parse_gse165816_scrna()
    gse165_scores = score_modules(
        gse165_expr,
        unit_col="sample_id",
        value_col="log1p_cpm",
        meta_cols=["gsm", "sample_code", "title", "healing_status", "disease", "n_cells", "total_umi"],
    )
    gse165_scores.to_csv(RESULTS / "gse165816_module_scores_by_sample.csv", index=False)
    gse165_stats, gse165_lodo = group_stats(
        gse165_scores,
        unit_col="sample_id",
        group_col="healing_status",
        positive_label="Healer",
        negative_label="Non-Healer",
        dataset="GSE165816_scRNA_footskin",
    )
    gse165_stats_df = pd.DataFrame(gse165_stats)
    gse165_lodo_df = pd.DataFrame(gse165_lodo)
    gse165_stats_df.to_csv(RESULTS / "gse165816_module_score_stats.csv", index=False)
    gse165_lodo_df.to_csv(RESULTS / "gse165816_leave_one_sample_out.csv", index=False)

    gse134_expr = parse_gse134431_bulk()
    gse134_scores = score_modules(
        gse134_expr,
        unit_col="sample_id",
        value_col="log1p_rpkm",
        meta_cols=["external_id", "patient_id", "group", "healing_status"],
    )
    gse134_scores.to_csv(RESULTS / "gse134431_module_scores_by_sample.csv", index=False)
    gse134_dfu_scores = gse134_scores[gse134_scores["healing_status"].isin(["Healer", "Non-Healer"])].copy()
    gse134_stats, gse134_lodo = group_stats(
        gse134_dfu_scores,
        unit_col="sample_id",
        group_col="healing_status",
        positive_label="Healer",
        negative_label="Non-Healer",
        dataset="GSE134431_bulk_DFU",
    )
    gse134_stats_df = pd.DataFrame(gse134_stats)
    gse134_lodo_df = pd.DataFrame(gse134_lodo)
    gse134_stats_df.to_csv(RESULTS / "gse134431_module_score_stats.csv", index=False)
    gse134_lodo_df.to_csv(RESULTS / "gse134431_leave_one_sample_out.csv", index=False)

    context = gse134_scores.copy()
    context["context_group"] = np.where(context["group"] == "DFU", "DFU", "DFS")
    gse134_context_stats, _ = group_stats(
        context,
        unit_col="sample_id",
        group_col="context_group",
        positive_label="DFU",
        negative_label="DFS",
        dataset="GSE134431_bulk_context",
    )
    gse134_context_stats_df = pd.DataFrame(gse134_context_stats)
    gse134_context_stats_df.to_csv(RESULTS / "gse134431_dfu_vs_dfs_context_stats.csv", index=False)

    write_summary(gse165_stats_df, gse165_lodo_df, gse134_stats_df, gse134_lodo_df, gse134_context_stats_df)
    log(f"Done. Results written to {RESULTS}")


if __name__ == "__main__":
    main()
