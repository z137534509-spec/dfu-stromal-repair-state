from __future__ import annotations

import itertools
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
RESULTS = PILOT / "results"
CELL_SOURCE = RESULTS / "cell_source_validation_20260603"
EXTERNAL = RESULTS / "external_validation_20260603"
REPAIR = RESULTS / "repair_readiness_validation"
OUT = RESULTS / "hard_evidence_validation_20260603"

OUTCOME_DATASETS = ["GSE231643_scRNA", "GSE165816_scRNA"]


def log(message: str) -> None:
    print(f"[hard-evidence] {message}", flush=True)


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


def add_balance_axes(df: pd.DataFrame, dataset_col: str = "dataset") -> pd.DataFrame:
    out = df.copy()
    out["repair_remodeling_axis"] = out[["repair_readiness_core_score", "ecm_remodeling_axis_score"]].mean(axis=1)
    out["stress_inflammatory_axis"] = out[["nonhealing_stress_score", "inflammation_axis_score"]].mean(axis=1)
    out["repair_minus_stress_axis"] = out["repair_remodeling_axis"] - out["stress_inflammatory_axis"]
    out["repair_axis_z"] = np.nan
    out["stress_axis_z"] = np.nan
    for _, idx in out.groupby(dataset_col).groups.items():
        for source, target in [("repair_remodeling_axis", "repair_axis_z"), ("stress_inflammatory_axis", "stress_axis_z")]:
            vals = out.loc[idx, source].astype(float)
            sd = vals.std(ddof=0)
            out.loc[idx, target] = 0.0 if sd == 0 or not np.isfinite(sd) else (vals - vals.mean()) / sd
    out["balance_quadrant"] = np.select(
        [
            (out["repair_axis_z"] >= 0) & (out["stress_axis_z"] < 0),
            (out["repair_axis_z"] >= 0) & (out["stress_axis_z"] >= 0),
            (out["repair_axis_z"] < 0) & (out["stress_axis_z"] >= 0),
            (out["repair_axis_z"] < 0) & (out["stress_axis_z"] < 0),
        ],
        [
            "High repair / low stress",
            "High repair / high stress",
            "Low repair / high stress",
            "Low repair / low stress",
        ],
        default="Unclassified",
    )
    return out


def fisher_combined(rows: pd.DataFrame, metric: str) -> dict:
    sub = rows[rows["metric"] == metric].copy()
    if sub.empty:
        return {}
    pvals = sub["permutation_p_two_sided"].clip(lower=1e-12).to_numpy()
    stat = -2 * np.log(pvals).sum()
    p = float(stats.chi2.sf(stat, 2 * len(pvals)))
    return {
        "metric": metric,
        "n_datasets": len(pvals),
        "fisher_chisq": float(stat),
        "fisher_p": p,
        "all_directions_positive": bool((sub["diff_healer_minus_nonhealer"] > 0).all()),
        "dataset_diffs": ";".join(f"{r.dataset}:{r.diff_healer_minus_nonhealer:.3f}" for r in sub.itertuples()),
    }


def make_pseudobulk_outputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    log("Building sample-level fibroblast/stromal pseudobulk statistics")
    scores = pd.read_csv(CELL_SOURCE / "module_scores_by_sample_celltype.csv")
    outcome = scores[(scores["dataset"].isin(OUTCOME_DATASETS)) & (scores["healing_status"].isin(["Healer", "Non-Healer"]))].copy()
    fibro = outcome[outcome["cell_type_inferred"] == "Fibroblast_stromal"].copy()
    fibro = add_balance_axes(fibro)
    fibro.to_csv(OUT / "fibroblast_stromal_pseudobulk_balance_scores.csv", index=False)

    metrics = [
        "repair_readiness_core_score",
        "ecm_remodeling_axis_score",
        "nonhealing_stress_score",
        "inflammation_axis_score",
        "repair_readiness_index_score",
        "repair_remodeling_axis",
        "stress_inflammatory_axis",
        "repair_minus_stress_axis",
    ]
    stat_frames = []
    for dataset in OUTCOME_DATASETS:
        stat_frames.append(outcome_stats(fibro, dataset, "sample_id", "healing_status", metrics))
    fibro_stats = pd.concat(stat_frames, ignore_index=True)
    fibro_stats.to_csv(OUT / "fibroblast_stromal_pseudobulk_outcome_stats.csv", index=False)

    combined_rows = []
    for metric in metrics:
        hit = fisher_combined(fibro_stats, metric)
        if hit:
            combined_rows.append(hit)
    combined = pd.DataFrame(combined_rows)
    combined.to_csv(OUT / "fibroblast_stromal_combined_evidence.csv", index=False)
    return fibro, fibro_stats, combined


def make_cell_state_outputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Building fibroblast/stromal cell-state proportions")
    cells = pd.read_csv(CELL_SOURCE / "cell_level_broad_assignments_and_scores.csv")
    cells = cells[
        (cells["dataset"].isin(OUTCOME_DATASETS))
        & (cells["healing_status"].isin(["Healer", "Non-Healer"]))
        & (cells["cell_type_inferred"] == "Fibroblast_stromal")
    ].copy()
    cells["repair_remodeling_axis"] = cells[["repair_readiness_core_score", "ecm_remodeling_axis_score"]].mean(axis=1)
    cells["stress_inflammatory_axis"] = cells[["nonhealing_stress_score", "inflammation_axis_score"]].mean(axis=1)
    cells["repair_detected"] = (cells["repair_readiness_core_umi"] + cells["ecm_remodeling_axis_umi"]) > 0
    cells["stress_detected"] = (cells["nonhealing_stress_umi"] + cells["inflammation_axis_umi"]) > 0

    cells["repair_axis_z"] = np.nan
    cells["stress_axis_z"] = np.nan
    for dataset, idx in cells.groupby("dataset").groups.items():
        for source, target in [("repair_remodeling_axis", "repair_axis_z"), ("stress_inflammatory_axis", "stress_axis_z")]:
            vals = cells.loc[idx, source].astype(float)
            sd = vals.std(ddof=0)
            cells.loc[idx, target] = 0.0 if sd == 0 or not np.isfinite(sd) else (vals - vals.mean()) / sd

    cells["stromal_state"] = np.select(
        [
            (cells["repair_axis_z"] >= 0) & (cells["stress_axis_z"] < 0),
            (cells["repair_axis_z"] >= 0) & (cells["stress_axis_z"] >= 0),
            (cells["repair_axis_z"] < 0) & (cells["stress_axis_z"] >= 0),
            (cells["repair_axis_z"] < 0) & (cells["stress_axis_z"] < 0),
        ],
        [
            "Repair-dominant stromal",
            "Active remodeling/stress stromal",
            "Stress-dominant stromal",
            "Low-response stromal",
        ],
        default="Unclassified",
    )
    cells.to_csv(OUT / "fibroblast_stromal_cell_states.csv", index=False)

    prop = (
        cells.groupby(["dataset", "sample_id", "healing_status", "stromal_state"])
        .size()
        .reset_index(name="n_cells")
    )
    totals = prop.groupby(["dataset", "sample_id"])["n_cells"].transform("sum")
    prop["pct_stromal_cells"] = prop["n_cells"] / totals
    all_states = sorted(cells["stromal_state"].unique())
    sample_meta = cells[["dataset", "sample_id", "healing_status"]].drop_duplicates()
    full = []
    for rec in sample_meta.to_dict("records"):
        for state in all_states:
            full.append({**rec, "stromal_state": state})
    full = pd.DataFrame(full)
    prop = full.merge(prop, on=["dataset", "sample_id", "healing_status", "stromal_state"], how="left").fillna({"n_cells": 0, "pct_stromal_cells": 0.0})
    prop.to_csv(OUT / "fibroblast_stromal_state_proportions_by_sample.csv", index=False)

    stat_rows = []
    for dataset in OUTCOME_DATASETS:
        for state in all_states:
            sub = prop[(prop["dataset"] == dataset) & (prop["stromal_state"] == state)].copy()
            stat = outcome_stats(
                sub.rename(columns={"pct_stromal_cells": "state_fraction"}),
                dataset,
                "sample_id",
                "healing_status",
                ["state_fraction"],
            )
            if not stat.empty:
                stat["stromal_state"] = state
                stat_rows.append(stat)
    state_stats = pd.concat(stat_rows, ignore_index=True) if stat_rows else pd.DataFrame()
    state_stats.to_csv(OUT / "fibroblast_stromal_state_outcome_stats.csv", index=False)
    return prop, state_stats


def make_balance_model_outputs() -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Building two-dimensional repair-state balance model")
    frames = []

    celltype_scores = pd.read_csv(CELL_SOURCE / "module_scores_by_sample_celltype.csv")
    fibro = celltype_scores[
        (celltype_scores["dataset"].isin(OUTCOME_DATASETS))
        & (celltype_scores["healing_status"].isin(["Healer", "Non-Healer"]))
        & (celltype_scores["cell_type_inferred"] == "Fibroblast_stromal")
    ].copy()
    fibro["analysis_layer"] = "fibroblast_stromal_scRNA"
    fibro["cohort_unit"] = fibro["sample_id"]
    fibro["group_label"] = fibro["healing_status"]
    frames.append(fibro)

    gse134 = pd.read_csv(EXTERNAL / "gse134431_module_scores_by_sample.csv")
    gse134 = gse134[gse134["healing_status"].isin(["Healer", "Non-Healer"])].copy()
    gse134["dataset"] = "GSE134431_bulk"
    gse134["analysis_layer"] = "bulk_outcome"
    gse134["cohort_unit"] = gse134["sample_id"]
    gse134["group_label"] = gse134["healing_status"]
    frames.append(gse134)

    balance = pd.concat(frames, ignore_index=True, sort=False)
    balance = add_balance_axes(balance, dataset_col="dataset")
    balance.to_csv(OUT / "repair_state_balance_scores.csv", index=False)

    quadrant = (
        balance.groupby(["dataset", "analysis_layer", "group_label", "balance_quadrant"])
        .size()
        .reset_index(name="n_samples")
    )
    totals = quadrant.groupby(["dataset", "analysis_layer", "group_label"])["n_samples"].transform("sum")
    quadrant["pct_samples"] = quadrant["n_samples"] / totals
    quadrant.to_csv(OUT / "repair_state_balance_quadrant_distribution.csv", index=False)

    metrics = ["repair_remodeling_axis", "stress_inflammatory_axis", "repair_minus_stress_axis", "repair_axis_z", "stress_axis_z"]
    stat_rows = []
    for dataset in balance["dataset"].unique():
        stat_rows.append(outcome_stats(balance, dataset, "cohort_unit", "group_label", metrics))
    stats_all = pd.concat(stat_rows, ignore_index=True)
    stats_all.to_csv(OUT / "repair_state_balance_outcome_stats.csv", index=False)
    return balance, quadrant


def write_summary(fibro_stats: pd.DataFrame, combined: pd.DataFrame, state_stats: pd.DataFrame, quadrant: pd.DataFrame) -> None:
    def stat_line(dataset: str, metric: str) -> str:
        hit = fibro_stats[(fibro_stats["dataset"] == dataset) & (fibro_stats["metric"] == metric)]
        if hit.empty:
            return "NA"
        r = hit.iloc[0]
        return (
            f"diff={r.diff_healer_minus_nonhealer:.3f}, "
            f"perm p={r.permutation_p_two_sided:.4g}, "
            f"Cliff={r.cliffs_delta:.3f}, LODO={r.lodo_direction}"
        )

    def combined_line(metric: str) -> str:
        hit = combined[combined["metric"] == metric]
        if hit.empty:
            return "NA"
        r = hit.iloc[0]
        return f"Fisher p={r.fisher_p:.4g}; directions={r.dataset_diffs}"

    top_states = (
        state_stats[state_stats["metric"] == "state_fraction"]
        .sort_values(["stromal_state", "diff_healer_minus_nonhealer"], ascending=[True, False])
    )

    text = [
        "# Hard-evidence validation for DFU repair-state model",
        "",
        "Date: 2026-06-03",
        "",
        "## Decision",
        "",
        "The strongest supported manuscript route is a fibroblast/stromal repair-remodeling state model, not an HGF/MET target paper and not a one-dimensional biomarker score.",
        "",
        "## Fibroblast/Stromal Pseudobulk",
        "",
        "All statistics below are sample-level within inferred fibroblast/stromal compartments.",
        "",
        "### GSE231643",
        "",
        f"- Repair-remodeling axis: {stat_line('GSE231643_scRNA', 'repair_remodeling_axis')}",
        f"- ECM-remodeling axis: {stat_line('GSE231643_scRNA', 'ecm_remodeling_axis_score')}",
        f"- Repair minus stress axis: {stat_line('GSE231643_scRNA', 'repair_minus_stress_axis')}",
        "",
        "### GSE165816",
        "",
        f"- Repair-remodeling axis: {stat_line('GSE165816_scRNA', 'repair_remodeling_axis')}",
        f"- ECM-remodeling axis: {stat_line('GSE165816_scRNA', 'ecm_remodeling_axis_score')}",
        f"- Repair minus stress axis: {stat_line('GSE165816_scRNA', 'repair_minus_stress_axis')}",
        "",
        "### Combined Direction",
        "",
        f"- Repair-remodeling axis: {combined_line('repair_remodeling_axis')}",
        f"- ECM-remodeling axis: {combined_line('ecm_remodeling_axis_score')}",
        f"- Repair minus stress axis: {combined_line('repair_minus_stress_axis')}",
        "",
        "## Stromal Cell-State Proportions",
        "",
    ]
    for row in top_states.itertuples():
        if row.stromal_state in ("Repair-dominant stromal", "Active remodeling/stress stromal", "Stress-dominant stromal"):
            text.append(
                f"- {row.dataset} / {row.stromal_state}: diff={row.diff_healer_minus_nonhealer:.3f}, "
                f"perm p={row.permutation_p_two_sided:.4g}, LODO={row.lodo_direction}"
            )
    text.extend(
        [
            "",
            "## Two-Dimensional Balance Model",
            "",
            "The balance model stores repair-remodeling and stress-inflammatory axes separately. This is intended to explain why bulk data can show both repair and stress activation in Healers while a simple core-minus-stress index fails.",
            "",
            "Quadrant distributions are in `repair_state_balance_quadrant_distribution.csv`.",
            "",
            "## Interpretation Boundary",
            "",
            "- This supports a repair-state biology manuscript route.",
            "- It does not support HGF/MET as the main causal target.",
            "- It does not yet replace formal reference mapping or fibroblast subclustering.",
            "- The next step should focus on stromal subcluster definition and donor-level pseudobulk meta-analysis after formal annotation.",
        ]
    )
    (OUT / "hard_evidence_validation_summary.md").write_text("\n".join(text) + "\n", encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fibro, fibro_stats, combined = make_pseudobulk_outputs()
    prop, state_stats = make_cell_state_outputs()
    balance, quadrant = make_balance_model_outputs()
    write_summary(fibro_stats, combined, state_stats, quadrant)
    log(f"Done. Results written to {OUT}")


if __name__ == "__main__":
    main()
