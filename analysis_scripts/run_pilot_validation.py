from __future__ import annotations

import csv
import gzip
import io
import json
import math
import re
import tarfile
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats


REPO_ROOT = Path(__file__).resolve().parents[1]
ROOT = REPO_ROOT
AUDIT = ROOT / "data_source_audit_20260603"
DOWNLOADS = AUDIT / "downloads"
PILOT = REPO_ROOT
RESULTS = PILOT / "results"
PANEL = PILOT / "candidate_panel.tsv"

FINNGEN = "https://r13.finngen.fi"
PHENOCODE = "L12_ULCERLOWLIMB"
SESSION = requests.Session()
SESSION.headers.update({"Accept": "application/json", "User-Agent": "DFU-HGF-pilot/20260603"})


def log(message: str) -> None:
    print(f"[pilot] {message}", flush=True)


def get_json(url: str, timeout: int = 60):
    response = SESSION.get(url, timeout=timeout)
    response.raise_for_status()
    return response.json()


def write_csv(path: Path, rows: list[dict], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if fieldnames is None:
        fields = []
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


def load_panel() -> pd.DataFrame:
    return pd.read_csv(PANEL, sep="\t")


def lookup_ensembl_coordinates(genes: list[str]) -> dict[str, dict]:
    log("Looking up GRCh38 gene coordinates from Ensembl REST")
    out = {}
    for gene in genes:
        url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?"
        try:
            data = get_json(url, timeout=30)
            out[gene] = {
                "gene": gene,
                "ensembl_id": data.get("id"),
                "chr": str(data.get("seq_region_name")),
                "start": int(data.get("start")),
                "end": int(data.get("end")),
                "strand": data.get("strand"),
                "biotype": data.get("biotype"),
                "assembly": data.get("assembly_name"),
            }
        except Exception as exc:
            out[gene] = {"gene": gene, "error": str(exc)}
        time.sleep(0.08)
    write_csv(RESULTS / "gene_coordinates_grch38.csv", list(out.values()))
    return out


def flatten_dicts(obj):
    if isinstance(obj, dict):
        yield obj
        for value in obj.values():
            yield from flatten_dicts(value)
    elif isinstance(obj, list):
        for item in obj:
            yield from flatten_dicts(item)


def find_l12_coloc_entries(obj) -> list[dict]:
    hits = []
    for item in flatten_dicts(obj):
        text = json.dumps(item, ensure_ascii=False)
        if PHENOCODE in text or "Ulcer of lower limb" in text:
            hits.append(item)
    return hits


def parse_variant_pos(variant: str):
    if not isinstance(variant, str):
        return None
    m = re.match(r"^(?:chr)?([0-9XY]+):([0-9]+):", variant)
    if m:
        return str(m.group(1)), int(m.group(2))
    return None


def best_pph4(entries: list[dict]) -> float | None:
    vals = []
    for entry in entries:
        for key in ("PPH4abf", "PP.H4", "PPH4", "h4"):
            value = entry.get(key)
            if isinstance(value, (int, float)):
                vals.append(float(value))
    return max(vals) if vals else None


def finngen_region_summary(coords: dict[str, dict], window: int = 250_000) -> list[dict]:
    log("Querying FinnGen L12 candidate gene regions")
    rows = []

    # Positive control: the known L12 MHC peak must return a region summary.
    control = get_json(f"{FINNGEN}/api/region/{PHENOCODE}/6:32400000-32800000")
    (RESULTS / "finngen_l12_hla_positive_control.json").write_text(
        json.dumps(control, indent=2), encoding="utf-8"
    )

    for gene, info in coords.items():
        if "chr" not in info:
            rows.append({"gene": gene, "region_error": info.get("error", "missing coordinates")})
            continue
        start = max(1, int(info["start"]) - window)
        end = int(info["end"]) + window
        region = f"{info['chr']}:{start}-{end}"
        try:
            data = get_json(f"{FINNGEN}/api/region/{PHENOCODE}/{region}")
            summaries = data.get("region_summary") or []
            lead_variants = []
            for summary in summaries:
                for cs in summary.get("credible_sets", []) or []:
                    lead_variants.extend(cs.get("lead_variants", []) or [])
            best = None
            if lead_variants:
                best = min(lead_variants, key=lambda x: float(x.get("pvalue", 1)))
            rows.append(
                {
                    "gene": gene,
                    "region": region,
                    "region_summary_count": len(summaries),
                    "lead_variant_count": len(lead_variants),
                    "best_variant": best.get("varid") if best else "",
                    "best_p": best.get("pvalue") if best else "",
                    "best_mlog10p": -math.log10(float(best["pvalue"])) if best else "",
                    "best_beta": best.get("beta") if best else "",
                    "best_se": best.get("sebeta") if best else "",
                }
            )
        except Exception as exc:
            rows.append({"gene": gene, "region": region, "region_error": str(exc)})
        time.sleep(0.08)
    write_csv(RESULTS / "finngen_l12_candidate_regions.csv", rows)
    return rows


def pqtls_and_coloc(genes: list[str], coords: dict[str, dict]) -> list[dict]:
    log("Querying FinnGen gene pQTL and disease colocalization endpoints")
    rows = []
    raw_dir = RESULTS / "raw_finngen_gene_api"
    raw_dir.mkdir(parents=True, exist_ok=True)
    for gene in genes:
        row = {"gene": gene}
        try:
            pqtl = get_json(f"{FINNGEN}/api/gene_pqtl_colocalization/{gene}", timeout=60)
        except Exception as exc:
            pqtl = []
            row["pqtl_error"] = str(exc)
        try:
            disease = get_json(f"{FINNGEN}/api/gene_colocalization/{gene}", timeout=60)
        except Exception as exc:
            disease = []
            row["gene_coloc_error"] = str(exc)

        (raw_dir / f"{gene}_pqtl_coloc.json").write_text(json.dumps(pqtl), encoding="utf-8")
        (raw_dir / f"{gene}_gene_coloc.json").write_text(json.dumps(disease), encoding="utf-8")

        sources = sorted({x.get("source_displayname") for x in pqtl if isinstance(x, dict) and x.get("source_displayname")})
        pvals = [float(x["p"]) for x in pqtl if isinstance(x, dict) and x.get("p") is not None]
        cis_pvals = []
        info = coords.get(gene, {})
        for x in pqtl:
            if not isinstance(x, dict):
                continue
            parsed = parse_variant_pos(x.get("v"))
            if parsed and "chr" in info:
                chrom, pos = parsed
                if chrom == str(info["chr"]) and int(info["start"]) - 1_000_000 <= pos <= int(info["end"]) + 1_000_000:
                    if x.get("p") is not None:
                        cis_pvals.append(float(x["p"]))
        pqtl_l12 = find_l12_coloc_entries(pqtl)
        disease_l12 = find_l12_coloc_entries(disease)
        row.update(
            {
                "pqtl_record_count": len(pqtl) if isinstance(pqtl, list) else 0,
                "pqtl_sources": ";".join(sources),
                "best_pqtl_p": min(pvals) if pvals else "",
                "cis_pqtl_record_count_1mb": len(cis_pvals),
                "best_cis_pqtl_p_1mb": min(cis_pvals) if cis_pvals else "",
                "pqtl_l12_coloc_count": len(pqtl_l12),
                "pqtl_l12_best_pph4": best_pph4(pqtl_l12) or "",
                "gene_l12_coloc_count": len(disease_l12),
                "gene_l12_best_pph4": best_pph4(disease_l12) or "",
            }
        )
        rows.append(row)
        time.sleep(0.08)
    write_csv(RESULTS / "finngen_pqtl_coloc_summary.csv", rows)
    return rows


def gse199939_bulk(genes: list[str]) -> list[dict]:
    log("Analyzing GSE199939 DFU vs non-diabetic foot skin TPM matrix")
    path = DOWNLOADS / "GSE199939_gene.tpm.matrix.annot_-_21.txt.gz"
    df = pd.read_csv(path, sep="\t")
    df = df[df["gene_name"].isin(genes)].copy()
    dw = [f"DW{i}" for i in range(1, 11)]
    nn = [f"N{i}" for i in range(1, 12)]
    rows = []
    for _, rec in df.iterrows():
        x = rec[dw].astype(float).to_numpy()
        y = rec[nn].astype(float).to_numpy()
        logx = np.log2(x + 0.1)
        logy = np.log2(y + 0.1)
        test = stats.ttest_ind(logx, logy, equal_var=False)
        rows.append(
            {
                "gene": rec["gene_name"],
                "mean_tpm_dfu": float(np.mean(x)),
                "mean_tpm_control": float(np.mean(y)),
                "log2fc_dfu_vs_control": float(np.log2((np.mean(x) + 0.1) / (np.mean(y) + 0.1))),
                "welch_p_log2_tpm": float(test.pvalue) if np.isfinite(test.pvalue) else "",
            }
        )
    write_csv(RESULTS / "gse199939_bulk_candidate_expression.csv", rows)
    return rows


def gse80178_processed(genes: list[str]) -> list[dict]:
    log("Reading GSE80178 processed DFU-vs-foot-skin aggregate table")
    path = DOWNLOADS / "GSE80178_further_processed_data.txt.gz"
    df = pd.read_csv(path, sep="\t")
    rows = []
    for gene in genes:
        sub = df[df["Gene Symbol"].fillna("").astype(str).str.split(r"\s*///\s*").apply(lambda xs: gene in xs)]
        if sub.empty:
            continue
        sub = sub.copy()
        sub["abs_fc"] = pd.to_numeric(sub["Fold Change (linear) (DFU vs. FS)"], errors="coerce").abs()
        sub["fdr_num"] = pd.to_numeric(sub["FDR p-value (DFU vs. FS)"], errors="coerce")
        best = sub.sort_values(["fdr_num", "abs_fc"], ascending=[True, False]).iloc[0]
        rows.append(
            {
                "gene": gene,
                "probe_count": len(sub),
                "fold_change_linear_dfu_vs_fs_best_fdr": best.get("Fold Change (linear) (DFU vs. FS)"),
                "fdr_best": best.get("FDR p-value (DFU vs. FS)"),
                "anova_p_best": best.get("ANOVA p-value (DFU vs. FS)"),
                "description": best.get("Description"),
            }
        )
    write_csv(RESULTS / "gse80178_processed_candidate_expression.csv", rows)
    return rows


def read_gzip_member_text(tar: tarfile.TarFile, name: str):
    member = tar.getmember(name)
    with tar.extractfile(member) as raw:
        assert raw is not None
        with gzip.GzipFile(fileobj=raw) as gz:
            for line in io.TextIOWrapper(gz, encoding="utf-8"):
                yield line.rstrip("\n")


def gse231643_scrna(genes: list[str]) -> tuple[list[dict], list[dict]]:
    log("Streaming GSE231643 10x matrices for candidate-gene detection")
    tar_path = DOWNLOADS / "GSE231643_RAW.tar"
    sample_files = defaultdict(dict)
    with tarfile.open(tar_path, "r") as tar:
        for name in tar.getnames():
            m = re.match(r"^(GSM\d+)_([^_]+)_(barcodes|features|matrix)\.(?:tsv|mtx)\.gz$", name)
            if m:
                gsm, label, kind = m.groups()
                sample_files[(gsm, label)][kind] = name

        sample_rows = []
        for (gsm, label), files in sorted(sample_files.items()):
            status = "Non-Healer" if label.startswith("NH") else "Healer"
            barcodes = sum(1 for _ in read_gzip_member_text(tar, files["barcodes"]))
            feature_gene_by_row = {}
            for idx, line in enumerate(read_gzip_member_text(tar, files["features"]), start=1):
                parts = line.split("\t")
                symbol = parts[1] if len(parts) > 1 else parts[0]
                if symbol in genes:
                    feature_gene_by_row[idx] = symbol
            counts = {gene: 0.0 for gene in genes}
            detected = {gene: set() for gene in genes}
            in_body = False
            for line in read_gzip_member_text(tar, files["matrix"]):
                if line.startswith("%"):
                    continue
                if not in_body:
                    in_body = True
                    continue
                row_s, col_s, val_s = line.split()[:3]
                row = int(row_s)
                gene = feature_gene_by_row.get(row)
                if gene:
                    val = float(val_s)
                    counts[gene] += val
                    if val > 0:
                        detected[gene].add(int(col_s))
            for gene in genes:
                sample_rows.append(
                    {
                        "gene": gene,
                        "gsm": gsm,
                        "sample": label,
                        "healing_status": status,
                        "n_cells": barcodes,
                        "detected_cells": len(detected[gene]),
                        "pct_detected_cells": len(detected[gene]) / barcodes if barcodes else 0.0,
                        "total_counts": counts[gene],
                        "counts_per_cell": counts[gene] / barcodes if barcodes else 0.0,
                    }
                )
    write_csv(RESULTS / "gse231643_scrna_candidate_sample_expression.csv", sample_rows)

    agg_rows = []
    df = pd.DataFrame(sample_rows)
    for gene, sub in df.groupby("gene"):
        h = sub[sub["healing_status"] == "Healer"]
        nh = sub[sub["healing_status"] == "Non-Healer"]
        agg_rows.append(
            {
                "gene": gene,
                "samples_detected": int((sub["detected_cells"] > 0).sum()),
                "max_pct_detected_cells": float(sub["pct_detected_cells"].max()),
                "mean_pct_healer": float(h["pct_detected_cells"].mean()) if len(h) else "",
                "mean_pct_nonhealer": float(nh["pct_detected_cells"].mean()) if len(nh) else "",
                "mean_counts_per_cell_healer": float(h["counts_per_cell"].mean()) if len(h) else "",
                "mean_counts_per_cell_nonhealer": float(nh["counts_per_cell"].mean()) if len(nh) else "",
                "log2_ratio_counts_per_cell_healer_vs_nonhealer": float(
                    np.log2((h["counts_per_cell"].mean() + 1e-6) / (nh["counts_per_cell"].mean() + 1e-6))
                )
                if len(h) and len(nh)
                else "",
            }
        )
    write_csv(RESULTS / "gse231643_scrna_candidate_aggregate.csv", agg_rows)
    return sample_rows, agg_rows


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


def gse166120_spatial(genes: list[str]) -> tuple[list[dict], list[dict]]:
    log("Parsing GSE166120 GeoMx DCC counts for candidate genes")
    pkc_path = DOWNLOADS / "GSE166120_Alpha_CTA_v2.0.pkc.txt.gz"
    pkc = json.load(gzip.open(pkc_path, "rt", encoding="utf-8"))
    code_to_gene = {}
    gene_to_codes = defaultdict(list)
    for target in pkc.get("Targets", []):
        gene = target.get("DisplayName")
        if gene not in genes:
            continue
        for probe in target.get("Probes", []):
            code = probe.get("RTS_ID")
            if code:
                code_to_gene[code] = gene
                gene_to_codes[gene].append(code)
    metadata = parse_series_matrix_metadata(DOWNLOADS / "GSE166120_series_matrix.txt.gz")
    tar_path = DOWNLOADS / "GSE166120_RAW.tar"
    rows = []
    with tarfile.open(tar_path, "r") as tar:
        for name in tar.getnames():
            m = re.match(r"^(GSM\d+)_.*\.dcc\.gz$", name)
            if not m:
                continue
            gsm = m.group(1)
            counts = defaultdict(float)
            in_code = False
            for line in read_gzip_member_text(tar, name):
                if line == "<Code_Summary>":
                    in_code = True
                    continue
                if line == "</Code_Summary>":
                    break
                if in_code and "," in line:
                    code, value = line.split(",", 1)
                    gene = code_to_gene.get(code)
                    if gene:
                        try:
                            counts[gene] += float(value)
                        except ValueError:
                            pass
            meta = metadata.get(gsm, {})
            for gene in genes:
                rows.append(
                    {
                        "gene": gene,
                        "gsm": gsm,
                        "roi": meta.get("title", ""),
                        "healing_status": meta.get("healing_status", ""),
                        "roi_location": meta.get("roi_location", ""),
                        "subject_id": meta.get("subject_id", ""),
                        "probe_count_in_panel": len(gene_to_codes.get(gene, [])),
                        "raw_probe_sum": counts.get(gene, 0.0),
                    }
                )
    write_csv(RESULTS / "gse166120_geomx_candidate_roi_expression.csv", rows)

    df = pd.DataFrame(rows)
    agg_rows = []
    for gene, sub in df.groupby("gene"):
        h = sub[sub["healing_status"] == "Healer"]
        nh = sub[sub["healing_status"] == "Non-Healer"]
        ulcer = sub[sub["roi_location"].str.lower().str.contains("ulcer", na=False)]
        agg_rows.append(
            {
                "gene": gene,
                "probe_count_in_panel": int(sub["probe_count_in_panel"].max()),
                "roi_detected_count": int((sub["raw_probe_sum"] > 0).sum()),
                "max_roi_raw_sum": float(sub["raw_probe_sum"].max()),
                "mean_raw_sum_healer": float(h["raw_probe_sum"].mean()) if len(h) else "",
                "mean_raw_sum_nonhealer": float(nh["raw_probe_sum"].mean()) if len(nh) else "",
                "mean_raw_sum_ulcer_or_edge": float(ulcer["raw_probe_sum"].mean()) if len(ulcer) else "",
            }
        )
    write_csv(RESULTS / "gse166120_geomx_candidate_aggregate.csv", agg_rows)
    return rows, agg_rows


def as_map(rows: list[dict], key: str = "gene") -> dict[str, dict]:
    return {str(row[key]): row for row in rows}


def make_tier_summary(panel: pd.DataFrame, region_rows, pqtl_rows, bulk_rows, array_rows, scrna_rows, spatial_rows):
    log("Assembling Tier summary")
    rmap = as_map(region_rows)
    pmap = as_map(pqtl_rows)
    bmap = as_map(bulk_rows)
    amap = as_map(array_rows)
    smap = as_map(scrna_rows)
    gmap = as_map(spatial_rows)

    rows = []
    for rec in panel.to_dict("records"):
        gene = rec["gene"]
        region = rmap.get(gene, {})
        pqtl = pmap.get(gene, {})
        bulk = bmap.get(gene, {})
        array = amap.get(gene, {})
        scrna = smap.get(gene, {})
        spatial = gmap.get(gene, {})

        has_cis_pqtl = int(float(pqtl.get("cis_pqtl_record_count_1mb") or 0) > 0)
        has_l12_coloc = int(float(pqtl.get("pqtl_l12_coloc_count") or 0) > 0 or float(pqtl.get("gene_l12_coloc_count") or 0) > 0)
        has_l12_region = int(float(region.get("lead_variant_count") or 0) > 0)
        tissue_hits = 0
        if bulk.get("log2fc_dfu_vs_control") != "" and abs(float(bulk.get("log2fc_dfu_vs_control") or 0)) >= 0.5:
            tissue_hits += 1
        if scrna.get("samples_detected") != "" and int(float(scrna.get("samples_detected") or 0)) >= 2:
            tissue_hits += 1
        if spatial.get("roi_detected_count") != "" and int(float(spatial.get("roi_detected_count") or 0)) >= 3:
            tissue_hits += 1

        if has_cis_pqtl and has_l12_coloc and tissue_hits >= 2:
            tier = "Tier 1"
        elif has_cis_pqtl and tissue_hits >= 2:
            tier = "Tier 2"
        elif tissue_hits >= 2:
            tier = "Tissue-only support"
        elif has_cis_pqtl:
            tier = "Genetic-entry only"
        else:
            tier = "Stop/low priority"

        rows.append(
            {
                "gene": gene,
                "axis": rec["axis"],
                "tier": tier,
                "cis_pqtl_records_1mb": pqtl.get("cis_pqtl_record_count_1mb", ""),
                "best_cis_pqtl_p_1mb": pqtl.get("best_cis_pqtl_p_1mb", ""),
                "l12_gene_region_lead_variant_count": region.get("lead_variant_count", ""),
                "l12_best_region_p": region.get("best_p", ""),
                "l12_coloc_count_any": (float(pqtl.get("pqtl_l12_coloc_count") or 0) + float(pqtl.get("gene_l12_coloc_count") or 0)),
                "l12_best_pph4_any": max(
                    [float(x) for x in [pqtl.get("pqtl_l12_best_pph4"), pqtl.get("gene_l12_best_pph4")] if x not in ("", None)]
                    or [0]
                )
                or "",
                "gse199939_log2fc_dfu_vs_control": bulk.get("log2fc_dfu_vs_control", ""),
                "gse199939_p": bulk.get("welch_p_log2_tpm", ""),
                "gse80178_fc_dfu_vs_fs": array.get("fold_change_linear_dfu_vs_fs_best_fdr", ""),
                "gse80178_fdr": array.get("fdr_best", ""),
                "gse231643_samples_detected": scrna.get("samples_detected", ""),
                "gse231643_max_pct_detected_cells": scrna.get("max_pct_detected_cells", ""),
                "gse231643_healer_vs_nonhealer_log2_ratio": scrna.get("log2_ratio_counts_per_cell_healer_vs_nonhealer", ""),
                "gse166120_probe_count": spatial.get("probe_count_in_panel", ""),
                "gse166120_roi_detected_count": spatial.get("roi_detected_count", ""),
                "gse166120_mean_raw_sum_healer": spatial.get("mean_raw_sum_healer", ""),
                "gse166120_mean_raw_sum_nonhealer": spatial.get("mean_raw_sum_nonhealer", ""),
            }
        )
    write_csv(RESULTS / "pilot_tier_summary.csv", rows)
    return rows


def write_markdown_summary(rows: list[dict]) -> None:
    tier1 = [r for r in rows if r["tier"] == "Tier 1"]
    tier2 = [r for r in rows if r["tier"] == "Tier 2"]
    tissue = [r for r in rows if r["tier"] == "Tissue-only support"]
    text = [
        "# DFU/HGF pilot validation summary",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        "This small run should be interpreted as a feasibility screen, not a manuscript-ready analysis.",
        "",
        f"- Tier 1 candidates: {len(tier1)}",
        f"- Tier 2 candidates: {len(tier2)}",
        f"- Tissue-only support candidates: {len(tissue)}",
        "",
        "Tier 1 requires cis-pQTL entry, L12_ULCERLOWLIMB colocalization evidence from the FinnGen gene API, and at least two tissue-support layers. Tier 2 requires cis-pQTL entry plus at least two tissue-support layers but lacks L12 colocalization.",
        "",
        "## Top Rows",
        "",
        "| Gene | Tier | cis-pQTL records | L12 coloc count | GSE199939 log2FC | GSE231643 detected samples | GSE166120 detected ROI |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    priority = [r for r in rows if r["tier"] in ("Tier 1", "Tier 2", "Tissue-only support", "Genetic-entry only")]
    priority = priority[:]
    priority.sort(key=lambda r: (["Tier 1", "Tier 2", "Tissue-only support", "Genetic-entry only", "Stop/low priority"].index(r["tier"]), r["gene"]))
    for r in priority[:16]:
        text.append(
            f"| {r['gene']} | {r['tier']} | {r.get('cis_pqtl_records_1mb','')} | {r.get('l12_coloc_count_any','')} | {r.get('gse199939_log2fc_dfu_vs_control','')} | {r.get('gse231643_samples_detected','')} | {r.get('gse166120_roi_detected_count','')} |"
        )
    text.extend(
        [
            "",
            "## Interpretation Rules",
            "",
            "- If Tier 1 is empty, do not write a causal DFU-target paper from this public-data route.",
            "- Tier 2 candidates can justify a second-stage analysis only if their tissue signal is biologically coherent and drug direction is clinically plausible.",
            "- Tissue-only candidates are useful for wound-ecology narrative but should not be promoted as genetically prioritized targets.",
            "- Any claim based on FinnGen `L12_ULCERLOWLIMB` must say lower-limb-ulcer proxy, not strict DFU.",
        ]
    )
    (RESULTS / "pilot_validation_summary.md").write_text("\n".join(text) + "\n", encoding="utf-8")


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    panel = load_panel()
    genes = panel["gene"].tolist()

    pheno = get_json(f"{FINNGEN}/api/pheno/{PHENOCODE}")
    (RESULTS / "finngen_l12_pheno.json").write_text(json.dumps(pheno, indent=2), encoding="utf-8")

    coords = lookup_ensembl_coordinates(genes)
    region_rows = finngen_region_summary(coords)
    pqtl_rows = pqtls_and_coloc(genes, coords)
    bulk_rows = gse199939_bulk(genes)
    array_rows = gse80178_processed(genes)
    _, scrna_agg = gse231643_scrna(genes)
    _, spatial_agg = gse166120_spatial(genes)
    tier_rows = make_tier_summary(panel, region_rows, pqtl_rows, bulk_rows, array_rows, scrna_agg, spatial_agg)
    write_markdown_summary(tier_rows)
    log(f"Done. Results written to {RESULTS}")


if __name__ == "__main__":
    main()
