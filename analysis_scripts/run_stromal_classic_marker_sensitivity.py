from __future__ import annotations

from collections import OrderedDict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from run_niche_axis_validation import bootstrap_ci, cliffs_delta, exact_permutation, lodo_direction
from run_stromal_substate_validation import OUTCOME_DATASETS, combined_evidence


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
RESULTS = PILOT / "results"
BRIDGE = RESULTS / "stromal_signature_bridge_20260603"
OUT = RESULTS / "stromal_substate_validation_20260603"

CLASSIC_PANELS = OrderedDict(
    [
        ("classic_wound_activation", ["POSTN", "FN1", "TNC", "COMP", "THBS1", "THBS2", "FAP", "MMP2", "MMP13", "TIMP1"]),
        ("classic_homeostatic_universal", ["PI16", "DPT", "CD34", "APOD", "CFD", "DCN", "LUM", "CXCL14"]),
        ("classic_myofibroblast", ["ACTA2", "TAGLN", "MYL9", "TPM2", "CNN1", "MYH11"]),
        ("classic_pericyte_like", ["RGS5", "NOTCH3", "PDGFRB", "MCAM", "CSPG4"]),
        ("classic_chemokine_stromal", ["CCL2", "CXCL12", "CXCL14", "CCL11", "IL6", "CXCL8", "CXCL1"]),
        ("classic_proliferative", ["MKI67", "TOP2A", "PCNA", "CCNB1", "UBE2C"]),
    ]
)


def zscore(values: pd.Series) -> pd.Series:
    values = values.astype(float)
    sd = values.std(ddof=0)
    return values * 0.0 if not np.isfinite(sd) or sd == 0 else (values - values.mean()) / sd


def score_panels(matrix: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows = []
    coverage = []
    meta_cols = [
        "dataset",
        "sample_id",
        "healing_status",
        "n_total_cells",
        "n_fibroblast_stromal_cells",
        "fibroblast_stromal_fraction",
        "total_fibroblast_stromal_umi",
        "gsm",
        "sample",
        "sample_code",
        "disease",
    ]
    out = matrix[[col for col in meta_cols if col in matrix.columns]].copy()
    for panel, genes in CLASSIC_PANELS.items():
        present = [gene for gene in genes if gene in matrix.columns]
        coverage.append(
            {
                "panel": panel,
                "n_panel_genes": len(genes),
                "n_genes_present": len(present),
                "genes_present": ";".join(present),
                "genes_missing": ";".join(gene for gene in genes if gene not in matrix.columns),
            }
        )
        out[f"{panel}_raw_score"] = matrix[present].astype(float).mean(axis=1) if present else 0.0
    for dataset, idx in out.groupby("dataset").groups.items():
        for panel in CLASSIC_PANELS:
            out.loc[idx, f"{panel}_z"] = zscore(out.loc[idx, f"{panel}_raw_score"])
    out["classic_activation_minus_homeostatic_z"] = out["classic_wound_activation_z"] - out["classic_homeostatic_universal_z"]
    return out, pd.DataFrame(coverage)


def outcome_stats(df: pd.DataFrame, dataset: str, metrics: list[str]) -> pd.DataFrame:
    rows = []
    sub = df[(df["dataset"] == dataset) & (df["healing_status"].isin(["Healer", "Non-Healer"]))].copy()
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


def write_summary(stats_df: pd.DataFrame, combined: pd.DataFrame, coverage: pd.DataFrame) -> None:
    lines = [
        "# Classic fibroblast/wound marker sensitivity",
        "",
        "Date: 2026-06-03",
        "",
        "This sensitivity uses sample-level fibroblast/stromal pseudobulk expression, not cell-level substate fractions.",
        "",
        "## Coverage",
        "",
    ]
    for row in coverage.itertuples():
        lines.append(f"- {row.panel}: {row.n_genes_present}/{row.n_panel_genes} genes present.")

    lines.extend(["", "## Combined Results", ""])
    for row in combined.sort_values("fisher_p").itertuples():
        lines.append(
            f"- {row.metric}: Fisher p={row.fisher_p:.4g}, direction={row.replicated_direction}, diffs={row.dataset_diffs}, LODO={row.dataset_lodo}"
        )
    lines.extend(
        [
            "",
            "## Interpretation Boundary",
            "",
            "- Classic panels are used as sensitivity and annotation support, not as a separate discovery claim.",
            "- Wound activation markers overlap with generic fibroblast activation; use repair-associated or wound-activation-associated language rather than causal repair labels.",
        ]
    )
    (OUT / "classic_marker_sensitivity_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    matrix = pd.read_csv(BRIDGE / "scrna_fibroblast_stromal_pseudobulk_logcpm.csv", low_memory=False)
    scores, coverage = score_panels(matrix)
    scores.to_csv(OUT / "classic_marker_scores_by_sample.csv", index=False)
    coverage.to_csv(OUT / "classic_marker_panel_coverage.csv", index=False)
    metrics = [f"{panel}_z" for panel in CLASSIC_PANELS] + ["classic_activation_minus_homeostatic_z"]
    stats_df = pd.concat([outcome_stats(scores, dataset, metrics) for dataset in OUTCOME_DATASETS], ignore_index=True)
    stats_df.to_csv(OUT / "classic_marker_outcome_stats.csv", index=False)
    combined = combined_evidence(stats_df[["dataset", "metric", "diff_healer_minus_nonhealer", "permutation_p_two_sided", "lodo_direction"]])
    combined.to_csv(OUT / "classic_marker_combined_evidence.csv", index=False)
    write_summary(stats_df, combined, coverage)
    print(f"Done. Results written to {OUT}")


if __name__ == "__main__":
    main()
