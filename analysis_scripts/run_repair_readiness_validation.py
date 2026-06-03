from __future__ import annotations

import csv
import gzip
import io
import itertools
import json
import math
import re
import tarfile
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
ROOT = REPO_ROOT
DOWNLOADS = ROOT / "data_source_audit_20260603" / "downloads"
RESULTS = PILOT / "results" / "repair_readiness_validation"

MODULES = OrderedDict(
    [
        (
            "repair_readiness_core",
            [
                "HGF",
                "CXCL12",
                "FGF2",
                "FGFR1",
                "VEGFA",
                "PDGFRB",
                "COL7A1",
                "CHI3L1",
                "MMP13",
                "TIMP1",
                "NRG1",
            ],
        ),
        (
            "nonhealing_stress",
            ["CXCL8", "SPP1", "TNF", "ANGPT2", "FLT1", "KDR", "TEK", "PDGFB", "MET"],
        ),
        ("hgf_met_axis", ["HGF", "MET"]),
        ("angiogenesis_axis", ["VEGFA", "KDR", "FLT1", "ANGPT1", "ANGPT2", "TEK", "PDGFB", "PDGFRB"]),
        ("ecm_remodeling_axis", ["MMP9", "MMP13", "TIMP1", "TGFB1", "SPP1", "CHI3L1", "COL7A1"]),
        ("inflammation_axis", ["CXCL8", "IL6", "TNF", "SPP1", "MMP9", "TGFB1"]),
    ]
)

COMPOSITE_SCORES = OrderedDict(
    [
        ("repair_readiness_index", ("repair_readiness_core", "nonhealing_stress")),
    ]
)

GENES = sorted({gene for genes in MODULES.values() for gene in genes})


def log(message: str) -> None:
    print(f"[repair] {message}", flush=True)


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fields: list[str] = []
        for row in rows:
            for key in row:
                if key not in fields:
                    fields.append(key)
        fieldnames = fields
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key, "") for key in fieldnames})


def read_gzip_member_text(tar: tarfile.TarFile, name: str):
    member = tar.getmember(name)
    with tar.extractfile(member) as raw:
        assert raw is not None
        with gzip.GzipFile(fileobj=raw) as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8"):
                yield line.rstrip("\n")


def zscore_frame(pivot: pd.DataFrame) -> pd.DataFrame:
    out = pivot.copy()
    for col in out.columns:
        values = out[col].astype(float)
        sd = values.std(ddof=0)
        if not np.isfinite(sd) or sd == 0:
            out[col] = 0.0
        else:
            out[col] = (values - values.mean()) / sd
    return out


def score_modules(
    long_df: pd.DataFrame,
    unit_col: str,
    value_col: str,
    meta_cols: list[str],
) -> pd.DataFrame:
    pivot = long_df.pivot_table(index=unit_col, columns="gene", values=value_col, aggfunc="mean")
    z = zscore_frame(pivot)
    meta = long_df[[unit_col] + meta_cols].drop_duplicates(unit_col).set_index(unit_col)

    rows: list[dict] = []
    for unit in z.index:
        row = {unit_col: unit}
        for col in meta_cols:
            row[col] = meta.loc[unit, col]
        for module, genes in MODULES.items():
            present = [gene for gene in genes if gene in z.columns]
            row[f"{module}_score"] = float(z.loc[unit, present].mean()) if present else np.nan
            row[f"{module}_n_genes"] = len(present)
        for composite, (positive, negative) in COMPOSITE_SCORES.items():
            row[f"{composite}_score"] = float(row[f"{positive}_score"] - row[f"{negative}_score"])
        rows.append(row)
    return pd.DataFrame(rows)


def exact_permutation_p(values: np.ndarray, labels: np.ndarray, positive_label: str) -> dict:
    pos_mask = labels == positive_label
    n_pos = int(pos_mask.sum())
    observed = float(values[pos_mask].mean() - values[~pos_mask].mean())
    diffs = []
    for combo in itertools.combinations(range(len(values)), n_pos):
        mask = np.zeros(len(values), dtype=bool)
        mask[list(combo)] = True
        diffs.append(float(values[mask].mean() - values[~mask].mean()))
    diffs_arr = np.array(diffs)
    two_sided = float((np.abs(diffs_arr) >= abs(observed) - 1e-12).mean())
    greater = float((diffs_arr >= observed - 1e-12).mean())
    less = float((diffs_arr <= observed + 1e-12).mean())
    return {
        "mean_diff_positive_minus_negative": observed,
        "permutation_p_two_sided": two_sided,
        "permutation_p_positive_greater": greater,
        "permutation_p_positive_less": less,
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


def group_stats(
    scores: pd.DataFrame,
    unit_col: str,
    group_col: str,
    positive_label: str,
    negative_label: str,
    dataset: str,
) -> tuple[list[dict], list[dict]]:
    score_cols = [c for c in scores.columns if c.endswith("_score")]
    stat_rows = []
    lodo_rows = []
    usable = scores[scores[group_col].isin([positive_label, negative_label])].copy()
    for col in score_cols:
        sub = usable[[unit_col, group_col, col]].dropna()
        pos = sub[sub[group_col] == positive_label][col].astype(float).to_numpy()
        neg = sub[sub[group_col] == negative_label][col].astype(float).to_numpy()
        if len(pos) == 0 or len(neg) == 0:
            continue
        perm = exact_permutation_p(sub[col].astype(float).to_numpy(), sub[group_col].astype(str).to_numpy(), positive_label)
        try:
            t_p = float(stats.ttest_ind(pos, neg, equal_var=False).pvalue)
        except Exception:
            t_p = np.nan
        stat_rows.append(
            {
                "dataset": dataset,
                "score": col.replace("_score", ""),
                "positive_label": positive_label,
                "negative_label": negative_label,
                "n_positive": len(pos),
                "n_negative": len(neg),
                "mean_positive": float(np.mean(pos)),
                "mean_negative": float(np.mean(neg)),
                "median_positive": float(np.median(pos)),
                "median_negative": float(np.median(neg)),
                "mean_diff_positive_minus_negative": perm["mean_diff_positive_minus_negative"],
                "permutation_p_two_sided": perm["permutation_p_two_sided"],
                "permutation_p_positive_greater": perm["permutation_p_positive_greater"],
                "permutation_p_positive_less": perm["permutation_p_positive_less"],
                "n_permutations": perm["n_permutations"],
                "welch_p": t_p,
                "cliffs_delta_positive_vs_negative": cliffs_delta(pos, neg),
            }
        )

        full_sign = math.copysign(1.0, perm["mean_diff_positive_minus_negative"]) if perm["mean_diff_positive_minus_negative"] != 0 else 0.0
        diffs = []
        for dropped in sub[unit_col].tolist():
            kept = sub[sub[unit_col] != dropped]
            kept_pos = kept[kept[group_col] == positive_label][col].astype(float).to_numpy()
            kept_neg = kept[kept[group_col] == negative_label][col].astype(float).to_numpy()
            if len(kept_pos) == 0 or len(kept_neg) == 0:
                continue
            diff = float(kept_pos.mean() - kept_neg.mean())
            diffs.append(diff)
            lodo_rows.append(
                {
                    "dataset": dataset,
                    "score": col.replace("_score", ""),
                    "dropped_unit": dropped,
                    "mean_diff_after_drop": diff,
                    "same_direction_as_full": int(full_sign == 0 or diff == 0 or math.copysign(1.0, diff) == full_sign),
                }
            )
        if diffs:
            lodo_rows.append(
                {
                    "dataset": dataset,
                    "score": col.replace("_score", ""),
                    "dropped_unit": "__summary__",
                    "mean_diff_after_drop": float(np.mean(diffs)),
                    "same_direction_as_full": f"{sum(1 for d in diffs if full_sign == 0 or d == 0 or math.copysign(1.0, d) == full_sign)}/{len(diffs)}",
                }
            )
    return stat_rows, lodo_rows


def parse_gse231643_scrna() -> pd.DataFrame:
    log("Streaming GSE231643 10x matrices with library-size normalization")
    tar_path = DOWNLOADS / "GSE231643_RAW.tar"
    sample_files = defaultdict(dict)
    rows = []
    with tarfile.open(tar_path, "r") as tar:
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_([^_]+)_(barcodes|features|matrix)\.(?:tsv|mtx)\.gz$", name)
            if match:
                gsm, label, kind = match.groups()
                sample_files[(gsm, label)][kind] = name

        for (gsm, label), files in sorted(sample_files.items()):
            status = "Non-Healer" if label.startswith("NH") else "Healer"
            sample_id = f"{gsm}_{label}"
            n_cells = sum(1 for _ in read_gzip_member_text(tar, files["barcodes"]))
            feature_gene_by_row = {}
            for idx, line in enumerate(read_gzip_member_text(tar, files["features"]), start=1):
                parts = line.split("\t")
                symbol = parts[1] if len(parts) > 1 else parts[0]
                if symbol in GENES:
                    feature_gene_by_row[idx] = symbol
            gene_umi = {gene: 0.0 for gene in GENES}
            detected = {gene: set() for gene in GENES}
            total_umi = 0.0
            in_body = False
            for line in read_gzip_member_text(tar, files["matrix"]):
                if line.startswith("%"):
                    continue
                if not in_body:
                    in_body = True
                    continue
                row_s, col_s, val_s = line.split()[:3]
                val = float(val_s)
                total_umi += val
                gene = feature_gene_by_row.get(int(row_s))
                if gene:
                    gene_umi[gene] += val
                    if val > 0:
                        detected[gene].add(int(col_s))
            for gene in GENES:
                cpm = (gene_umi[gene] / total_umi * 1_000_000) if total_umi else 0.0
                rows.append(
                    {
                        "dataset": "GSE231643_scRNA",
                        "sample_id": sample_id,
                        "gsm": gsm,
                        "sample": label,
                        "healing_status": status,
                        "n_cells": n_cells,
                        "total_umi": total_umi,
                        "gene": gene,
                        "gene_umi": gene_umi[gene],
                        "cpm": cpm,
                        "log1p_cpm": math.log1p(cpm),
                        "detected_cells": len(detected[gene]),
                        "pct_detected_cells": len(detected[gene]) / n_cells if n_cells else 0.0,
                    }
                )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "gse231643_gene_expression_normalized.csv", index=False)
    return df


def parse_series_matrix_metadata(series_gz: Path) -> dict[str, dict]:
    selected = []
    with gzip.open(series_gz, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!Sample_geo_accession") or line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1"):
                selected.append(line.rstrip("\n").split("\t"))
    meta = {}
    accessions = []
    for row in selected:
        key = row[0]
        values = [x.strip('"') for x in row[1:]]
        if key == "!Sample_geo_accession":
            accessions = values
            meta = {gsm: {"gsm": gsm} for gsm in accessions}
        elif accessions:
            for gsm, value in zip(accessions, values):
                if key == "!Sample_title":
                    meta[gsm]["title"] = value
                elif ": " in value:
                    k, v = value.split(": ", 1)
                    meta[gsm][k.lower().replace(" ", "_")] = v
    return meta


def parse_gse166120_geomx() -> pd.DataFrame:
    log("Parsing GSE166120 GeoMx DCC counts with panel-size normalization")
    pkc_path = DOWNLOADS / "GSE166120_Alpha_CTA_v2.0.pkc.txt.gz"
    pkc = json.load(gzip.open(pkc_path, "rt", encoding="utf-8"))
    code_to_gene = {}
    all_panel_codes = set()
    for target in pkc.get("Targets", []):
        gene = target.get("DisplayName")
        for probe in target.get("Probes", []):
            code = probe.get("RTS_ID")
            if not code:
                continue
            all_panel_codes.add(code)
            if gene in GENES:
                code_to_gene[code] = gene

    metadata = parse_series_matrix_metadata(DOWNLOADS / "GSE166120_series_matrix.txt.gz")
    tar_path = DOWNLOADS / "GSE166120_RAW.tar"
    rows = []
    with tarfile.open(tar_path, "r") as tar:
        for name in tar.getnames():
            match = re.match(r"^(GSM\d+)_.*\.dcc\.gz$", name)
            if not match:
                continue
            gsm = match.group(1)
            counts = defaultdict(float)
            total_panel_counts = 0.0
            in_code = False
            for line in read_gzip_member_text(tar, name):
                if line == "<Code_Summary>":
                    in_code = True
                    continue
                if line == "</Code_Summary>":
                    break
                if in_code and "," in line:
                    code, value_s = line.split(",", 1)
                    try:
                        value = float(value_s)
                    except ValueError:
                        continue
                    if code in all_panel_codes:
                        total_panel_counts += value
                    gene = code_to_gene.get(code)
                    if gene:
                        counts[gene] += value
            meta = metadata.get(gsm, {})
            roi_location = meta.get("roi_location", "")
            roi_norm = roi_location.lower().replace("-", " ").strip()
            if "non ulcer" in roi_norm or "epidermis" in roi_norm:
                roi_class = "non_ulcer_or_other"
            elif "ulcer" in roi_norm:
                roi_class = "ulcer_or_edge"
            else:
                roi_class = "non_ulcer_or_other"
            for gene in GENES:
                cpm = (counts[gene] / total_panel_counts * 1_000_000) if total_panel_counts else 0.0
                rows.append(
                    {
                        "dataset": "GSE166120_GeoMx",
                        "roi_id": gsm,
                        "gsm": gsm,
                        "healing_status": meta.get("healing_status", ""),
                        "roi_location": roi_location,
                        "roi_class": roi_class,
                        "subject_id": meta.get("subject_id", ""),
                        "gene": gene,
                        "raw_probe_sum": counts[gene],
                        "total_panel_counts": total_panel_counts,
                        "cpm": cpm,
                        "log1p_cpm": math.log1p(cpm),
                    }
                )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "gse166120_gene_expression_normalized.csv", index=False)
    return df


def parse_gse199939_bulk() -> pd.DataFrame:
    log("Projecting modules into GSE199939 bulk DFU/control samples")
    path = DOWNLOADS / "GSE199939_gene.tpm.matrix.annot_-_21.txt.gz"
    source = pd.read_csv(path, sep="\t")
    source = source[source["gene_name"].isin(GENES)].copy()
    sample_cols = [c for c in source.columns if re.match(r"^(DW|N)\d+$", c)]
    rows = []
    for _, rec in source.iterrows():
        for sample in sample_cols:
            rows.append(
                {
                    "dataset": "GSE199939_bulk",
                    "sample_id": sample,
                    "group": "DFU" if sample.startswith("DW") else "Non_diabetic_control",
                    "gene": rec["gene_name"],
                    "tpm": float(rec[sample]),
                    "log1p_tpm": math.log1p(float(rec[sample])),
                }
            )
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "gse199939_gene_expression_for_modules.csv", index=False)
    return df


def write_module_definitions() -> None:
    rows = []
    for module, genes in MODULES.items():
        for gene in genes:
            rows.append({"module": module, "gene": gene, "role": "positive"})
    for composite, (positive, negative) in COMPOSITE_SCORES.items():
        rows.append({"module": composite, "gene": positive, "role": "positive_module"})
        rows.append({"module": composite, "gene": negative, "role": "negative_module"})
    write_csv(RESULTS / "repair_readiness_module_definitions.csv", rows)


def summarize_results(stat_tables: dict[str, pd.DataFrame]) -> None:
    scrna = stat_tables["gse231643"]
    geomx_subject = stat_tables["gse166120_subject"]
    bulk = stat_tables["gse199939"]

    def pick(df: pd.DataFrame, score: str) -> dict:
        hit = df[df["score"] == score]
        return hit.iloc[0].to_dict() if len(hit) else {}

    scrna_index = pick(scrna, "repair_readiness_index")
    scrna_core = pick(scrna, "repair_readiness_core")
    scrna_stress = pick(scrna, "nonhealing_stress")
    geomx_index = pick(geomx_subject, "repair_readiness_index")
    bulk_index = pick(bulk, "repair_readiness_index")

    pass_scrna = (
        scrna_index
        and scrna_index["mean_diff_positive_minus_negative"] > 0
        and scrna_index["permutation_p_two_sided"] <= 0.10
    )
    geomx_agrees = geomx_index and geomx_index["mean_diff_positive_minus_negative"] > 0
    if pass_scrna and geomx_agrees:
        decision = "短验证支持继续做 repair-readiness 路线，但仍只能作为探索性组织状态框架。"
    elif pass_scrna:
        decision = "短验证支持保留 repair-readiness 路线做下一轮细胞类型验证；但 GeoMx subject-level 投射未同向，暂时不能称为空间验证通过。"
    else:
        decision = "短验证未达到继续扩大门槛，建议停止该 rescue 路线。"

    text = [
        "# Repair-readiness short validation",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        decision,
        "",
        "This validation intentionally tests sample-level and subject-level scores. It is not a single-cell-per-cell significance test and it does not rescue the failed genetic-target claim.",
        "",
        "## Main scRNA Outcome: GSE231643",
        "",
        f"- Repair-readiness index, Healer minus Non-Healer: {scrna_index.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Exact permutation two-sided p: {scrna_index.get('permutation_p_two_sided', float('nan')):.4f}",
        f"- Cliff's delta: {scrna_index.get('cliffs_delta_positive_vs_negative', float('nan')):.3f}",
        f"- Core repair score difference: {scrna_core.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Non-healing stress score difference: {scrna_stress.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        "",
        "## Spatial Projection: GSE166120 GeoMx",
        "",
        "GeoMx has only 4 subjects, so this is spatial/subject-level projection rather than independent outcome validation.",
        "",
        f"- Subject-level repair-readiness index, Healer minus Non-Healer: {geomx_index.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Exact permutation two-sided p: {geomx_index.get('permutation_p_two_sided', float('nan')):.4f}",
        "",
        "## Disease Context Projection: GSE199939 Bulk",
        "",
        "Bulk DFU vs non-diabetic control is disease-context support, not healing-outcome validation. A lower index in DFU means inflammatory/stress modules rose more than repair-core modules.",
        "",
        f"- Bulk repair-readiness index, DFU minus control: {bulk_index.get('mean_diff_positive_minus_negative', float('nan')):.3f}",
        f"- Welch p: {bulk_index.get('welch_p', float('nan')):.4g}",
        "",
        "## Interpretation",
        "",
        "- If the scRNA index is directionally stable, the project can be reframed as a DFU wound-bed repair-readiness paper.",
        "- HGF/MET should be interpreted as one explanatory module inside the repair/vascular framework, not as a genetically proven causal target.",
        "- In this run, GeoMx does not support the same healer-versus-non-healer direction at subject level; use it only for tissue-context exploration unless a cell-type or ROI-specific analysis rescues the direction.",
        "- The next full run should add cell-type-level module scores and donor-level communication-axis tiering.",
    ]
    (RESULTS / "repair_readiness_validation_summary.md").write_text("\n".join(text) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    write_module_definitions()

    scrna_expr = parse_gse231643_scrna()
    scrna_scores = score_modules(
        scrna_expr,
        unit_col="sample_id",
        value_col="log1p_cpm",
        meta_cols=["gsm", "sample", "healing_status", "n_cells", "total_umi"],
    )
    scrna_scores.to_csv(RESULTS / "gse231643_module_scores_by_sample.csv", index=False)
    scrna_stats, scrna_lodo = group_stats(
        scrna_scores,
        unit_col="sample_id",
        group_col="healing_status",
        positive_label="Healer",
        negative_label="Non-Healer",
        dataset="GSE231643_scRNA_sample",
    )
    pd.DataFrame(scrna_stats).to_csv(RESULTS / "gse231643_module_score_stats.csv", index=False)
    pd.DataFrame(scrna_lodo).to_csv(RESULTS / "gse231643_leave_one_sample_out.csv", index=False)

    geomx_expr = parse_gse166120_geomx()
    geomx_roi_scores = score_modules(
        geomx_expr,
        unit_col="roi_id",
        value_col="log1p_cpm",
        meta_cols=["gsm", "healing_status", "roi_location", "roi_class", "subject_id", "total_panel_counts"],
    )
    geomx_roi_scores.to_csv(RESULTS / "gse166120_module_scores_by_roi.csv", index=False)
    geomx_subject_scores = (
        geomx_roi_scores.groupby(["subject_id", "healing_status"], as_index=False)
        .mean(numeric_only=True)
        .rename(columns={"subject_id": "subject_unit"})
    )
    geomx_subject_scores.to_csv(RESULTS / "gse166120_module_scores_by_subject.csv", index=False)
    geomx_subject_stats, geomx_lodo = group_stats(
        geomx_subject_scores,
        unit_col="subject_unit",
        group_col="healing_status",
        positive_label="Healer",
        negative_label="Non-Healer",
        dataset="GSE166120_GeoMx_subject",
    )
    pd.DataFrame(geomx_subject_stats).to_csv(RESULTS / "gse166120_subject_module_score_stats.csv", index=False)
    pd.DataFrame(geomx_lodo).to_csv(RESULTS / "gse166120_leave_one_subject_out.csv", index=False)

    bulk_expr = parse_gse199939_bulk()
    bulk_scores = score_modules(
        bulk_expr,
        unit_col="sample_id",
        value_col="log1p_tpm",
        meta_cols=["group"],
    )
    bulk_scores.to_csv(RESULTS / "gse199939_module_scores_by_sample.csv", index=False)
    bulk_stats, bulk_lodo = group_stats(
        bulk_scores,
        unit_col="sample_id",
        group_col="group",
        positive_label="DFU",
        negative_label="Non_diabetic_control",
        dataset="GSE199939_bulk_sample",
    )
    pd.DataFrame(bulk_stats).to_csv(RESULTS / "gse199939_module_score_stats.csv", index=False)
    pd.DataFrame(bulk_lodo).to_csv(RESULTS / "gse199939_leave_one_sample_out.csv", index=False)

    summarize_results(
        {
            "gse231643": pd.DataFrame(scrna_stats),
            "gse166120_subject": pd.DataFrame(geomx_subject_stats),
            "gse199939": pd.DataFrame(bulk_stats),
        }
    )
    log(f"Done. Results written to {RESULTS}")


if __name__ == "__main__":
    main()
