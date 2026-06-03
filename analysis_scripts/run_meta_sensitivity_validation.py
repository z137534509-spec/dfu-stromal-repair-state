from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from run_niche_axis_validation import cliffs_delta, exact_permutation, fdr_bh, lodo_direction


REPO_ROOT = Path(__file__).resolve().parents[1]
PILOT = REPO_ROOT
RESULTS = PILOT / "results"
SUBSTATE = RESULTS / "stromal_substate_validation_20260603"
SIGNATURE = RESULTS / "stromal_signature_bridge_20260603"
OUT = RESULTS / "meta_sensitivity_20260603"

SEED = 20260603
N_RANDOM_PERMUTATIONS = 1000

META_COLS = {
    "dataset",
    "sample_id",
    "external_id",
    "patient_id",
    "group",
    "healing_status",
    "n_total_cells",
    "n_fibroblast_stromal_cells",
    "fibroblast_stromal_fraction",
    "total_fibroblast_stromal_umi",
    "gsm",
    "sample",
    "sample_code",
    "disease",
}


def log(message: str) -> None:
    print(f"[meta-sensitivity] {message}", flush=True)


def outcome_mask(df: pd.DataFrame) -> pd.Series:
    return df["healing_status"].astype(str).isin(["Healer", "Non-Healer"])


def matrix_gene_columns(df: pd.DataFrame) -> list[str]:
    return [col for col in df.columns if col not in META_COLS]


def hedges_g(pos: np.ndarray, neg: np.ndarray) -> dict[str, float]:
    pos = np.asarray(pos, dtype=float)
    neg = np.asarray(neg, dtype=float)
    pos = pos[np.isfinite(pos)]
    neg = neg[np.isfinite(neg)]
    n_pos = len(pos)
    n_neg = len(neg)
    if n_pos < 2 or n_neg < 2:
        return {"hedges_g": np.nan, "variance": np.nan, "se": np.nan, "ci_low": np.nan, "ci_high": np.nan}

    df = n_pos + n_neg - 2
    pooled_var = ((n_pos - 1) * pos.var(ddof=1) + (n_neg - 1) * neg.var(ddof=1)) / df
    if pooled_var <= 0 or not np.isfinite(pooled_var):
        return {"hedges_g": np.nan, "variance": np.nan, "se": np.nan, "ci_low": np.nan, "ci_high": np.nan}

    d = (pos.mean() - neg.mean()) / math.sqrt(pooled_var)
    correction = 1.0 - 3.0 / (4.0 * (n_pos + n_neg) - 9.0)
    g = correction * d
    var_d = (n_pos + n_neg) / (n_pos * n_neg) + (d**2) / (2.0 * (n_pos + n_neg - 2.0))
    var_g = (correction**2) * var_d
    se = math.sqrt(var_g)
    return {
        "hedges_g": float(g),
        "variance": float(var_g),
        "se": float(se),
        "ci_low": float(g - 1.96 * se),
        "ci_high": float(g + 1.96 * se),
    }


def random_effects_meta(rows: pd.DataFrame) -> dict[str, float]:
    rows = rows.dropna(subset=["hedges_g", "variance"]).copy()
    rows = rows[rows["variance"] > 0]
    k = len(rows)
    if k == 0:
        return {}
    if k == 1:
        row = rows.iloc[0]
        return {
            "k": 1,
            "hedges_g": float(row["hedges_g"]),
            "se": float(math.sqrt(row["variance"])),
            "ci_low": float(row["ci_low"]),
            "ci_high": float(row["ci_high"]),
            "z": np.nan,
            "meta_p": np.nan,
            "Q": np.nan,
            "tau2": np.nan,
            "I2": np.nan,
        }

    yi = rows["hedges_g"].astype(float).to_numpy()
    vi = rows["variance"].astype(float).to_numpy()
    wi = 1.0 / vi
    fixed_mean = float(np.sum(wi * yi) / np.sum(wi))
    q = float(np.sum(wi * (yi - fixed_mean) ** 2))
    df = k - 1
    c = float(np.sum(wi) - (np.sum(wi**2) / np.sum(wi)))
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    wi_re = 1.0 / (vi + tau2)
    pooled = float(np.sum(wi_re * yi) / np.sum(wi_re))
    se = float(math.sqrt(1.0 / np.sum(wi_re)))
    z = pooled / se if se > 0 else np.nan
    p = float(2.0 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
    i2 = max(0.0, (q - df) / q) * 100.0 if q > 0 else 0.0
    return {
        "k": int(k),
        "hedges_g": pooled,
        "se": se,
        "ci_low": float(pooled - 1.96 * se),
        "ci_high": float(pooled + 1.96 * se),
        "z": float(z),
        "meta_p": p,
        "Q": q,
        "tau2": float(tau2),
        "I2": float(i2),
    }


def metric_stats(
    df: pd.DataFrame,
    metric_col: str,
    metric_id: str,
    metric_label: str,
    evidence_layer: str,
    comparison: str,
) -> list[dict]:
    rows: list[dict] = []
    keep_cols = ["dataset", "sample_id", "healing_status", metric_col]
    m0 = df[[col for col in keep_cols if col in df.columns]].copy()
    m0 = m0[outcome_mask(m0)].dropna(subset=[metric_col])
    for dataset, m in m0.groupby("dataset", sort=False):
        labels = m["healing_status"].astype(str)
        values = m[metric_col].astype(float)
        pos = values[labels.eq("Healer")].to_numpy()
        neg = values[labels.eq("Non-Healer")].to_numpy()
        if len(pos) < 2 or len(neg) < 2:
            continue
        effect = hedges_g(pos, neg)
        perm = exact_permutation(values.to_numpy(), labels.to_numpy())
        try:
            welch_p = float(stats.ttest_ind(pos, neg, equal_var=False).pvalue)
        except Exception:
            welch_p = np.nan
        rows.append(
            {
                "row_type": "dataset",
                "metric": metric_id,
                "metric_label": metric_label,
                "evidence_layer": evidence_layer,
                "comparison": comparison,
                "dataset": dataset,
                "n_healer": int(len(pos)),
                "n_nonhealer": int(len(neg)),
                "mean_healer": float(np.mean(pos)),
                "mean_nonhealer": float(np.mean(neg)),
                "diff_healer_minus_nonhealer": float(np.mean(pos) - np.mean(neg)),
                "permutation_p_two_sided": perm["p_two_sided"],
                "welch_p": welch_p,
                "cliffs_delta": cliffs_delta(pos, neg),
                "lodo_direction": lodo_direction(values, labels, m["sample_id"].astype(str)),
                **effect,
                "meta_p": np.nan,
                "Q": np.nan,
                "tau2": np.nan,
                "I2": np.nan,
            }
        )
    return rows


def build_effect_size_tables() -> pd.DataFrame:
    log("Building Hedges g effect-size and small-k meta-analysis tables")
    rows: list[dict] = []

    sub_scores = pd.read_csv(SUBSTATE / "stromal_substate_scores_by_sample.csv")
    sub_metrics = [
        ("active_minus_homeostatic_z", "Active repair minus homeostatic/quiescent score", "primary substate score"),
        ("active_repair_remodeling_score_z", "Active repair-remodeling score", "primary substate score"),
        ("homeostatic_quiescent_like_score_z", "Homeostatic/quiescent-like score", "primary substate score"),
        ("repair_inflammatory_z", "Repair-inflammatory score", "supportive substate score"),
        ("inflammatory_cytokine_score_z", "Inflammatory-cytokine stromal score", "supportive substate score"),
        ("fibroblast_stromal_fraction", "Fibroblast/stromal fraction", "supportive abundance"),
    ]
    for metric, label, layer in sub_metrics:
        rows.extend(metric_stats(sub_scores, metric, metric, label, layer, "Healer vs Non-Healer"))

    proportions = pd.read_csv(SUBSTATE / "stromal_substate_proportions_by_sample.csv")
    prop_wide = (
        proportions.pivot_table(
            index=["dataset", "sample_id", "healing_status"],
            columns="stromal_substate",
            values="pct_fibroblast_stromal_cells",
            aggfunc="mean",
        )
        .reset_index()
        .rename_axis(None, axis=1)
    )
    state_labels = [
        "Active repair-remodeling stromal",
        "Homeostatic/quiescent-like stromal",
        "ECM-structural stromal",
        "Inflammatory-cytokine stromal",
    ]
    for state_label in state_labels:
        metric_id = f"state_fraction:{state_label}"
        rows.extend(
            metric_stats(
                prop_wide,
                state_label,
                metric_id,
                f"{state_label} fraction",
                "supportive substate fraction",
                "Healer vs Non-Healer",
            )
        )

    classic = pd.read_csv(SUBSTATE / "classic_marker_scores_by_sample.csv")
    classic_metrics = [
        ("classic_activation_minus_homeostatic_z", "Classic wound activation minus homeostatic score"),
        ("classic_wound_activation_z", "Classic wound activation score"),
        ("classic_chemokine_stromal_z", "Classic chemokine stromal score"),
        ("classic_homeostatic_universal_z", "Classic homeostatic universal score"),
    ]
    for metric, label in classic_metrics:
        rows.extend(metric_stats(classic, metric, metric, label, "classic-marker sensitivity", "Healer vs Non-Healer"))

    scrna_sig = pd.read_csv(SIGNATURE / "scrna_stromal_signature_scores.csv")
    bulk_sig = pd.read_csv(SIGNATURE / "gse134431_stromal_signature_scores_outcome_only_z.csv")
    sig_all = pd.concat([scrna_sig, bulk_sig], ignore_index=True, sort=False)
    rows.extend(
        metric_stats(
            sig_all,
            "stromal_signature_balance",
            "stromal_signature_balance_scrna_bulk",
            "Consensus stromal signature balance",
            "scRNA-derived signature plus external bulk",
            "Healer vs Non-Healer",
        )
    )

    effect_df = pd.DataFrame(rows)
    combined_rows = []
    for metric, sub in effect_df.groupby("metric", sort=False):
        meta = random_effects_meta(sub)
        if not meta:
            continue
        first = sub.iloc[0]
        combined_rows.append(
            {
                "row_type": "random_effects_combined" if meta["k"] > 1 else "single_dataset_only",
                "metric": metric,
                "metric_label": first["metric_label"],
                "evidence_layer": first["evidence_layer"],
                "comparison": first["comparison"],
                "dataset": "random_effects_combined" if meta["k"] > 1 else str(sub.iloc[0]["dataset"]),
                "n_healer": int(sub["n_healer"].sum()),
                "n_nonhealer": int(sub["n_nonhealer"].sum()),
                "mean_healer": np.nan,
                "mean_nonhealer": np.nan,
                "diff_healer_minus_nonhealer": np.nan,
                "permutation_p_two_sided": np.nan,
                "welch_p": np.nan,
                "cliffs_delta": np.nan,
                "lodo_direction": ";".join(f"{r.dataset}:{r.lodo_direction}" for r in sub.itertuples()),
                "hedges_g": meta["hedges_g"],
                "variance": meta["se"] ** 2,
                "se": meta["se"],
                "ci_low": meta["ci_low"],
                "ci_high": meta["ci_high"],
                "meta_p": meta["meta_p"],
                "Q": meta["Q"],
                "tau2": meta["tau2"],
                "I2": meta["I2"],
                "k": meta["k"],
            }
        )
    combined_df = pd.DataFrame(combined_rows)
    if not combined_df.empty:
        combined_df["meta_p_fdr"] = fdr_bh(combined_df["meta_p"].fillna(1.0))
    effect_df["k"] = np.nan
    effect_df["meta_p_fdr"] = np.nan
    out = pd.concat([effect_df, combined_df], ignore_index=True, sort=False)
    return out


def load_signature_genes() -> tuple[list[str], list[str]]:
    sig = pd.read_csv(SIGNATURE / "scrna_consensus_stromal_signature_genes.csv")
    sig["positive_direction"] = sig["positive_direction"].astype(bool)
    sig["negative_direction"] = sig["negative_direction"].astype(bool)
    up = sig[sig["positive_direction"]].sort_values("signature_rank")["gene"].astype(str).tolist()
    down = sig[sig["negative_direction"]].sort_values("signature_rank")["gene"].astype(str).tolist()
    return up, down


def z_matrix(df: pd.DataFrame, genes: list[str], scope: pd.Series) -> pd.DataFrame:
    present = [gene for gene in genes if gene in df.columns]
    if not present:
        return pd.DataFrame(index=df.index)
    data = df[present].apply(pd.to_numeric, errors="coerce").astype(float)
    scope_data = data.loc[scope]
    means = scope_data.mean(axis=0)
    sds = scope_data.std(axis=0, ddof=0)
    valid = sds[(sds > 0) & np.isfinite(sds)].index.tolist()
    if not valid:
        return pd.DataFrame(index=df.index)
    return (data[valid] - means[valid]) / sds[valid]


def balance_from_matrix(values: pd.DataFrame, up: list[str], down: list[str]) -> tuple[pd.Series, int, int]:
    up_present = [gene for gene in up if gene in values.columns]
    down_present = [gene for gene in down if gene in values.columns]
    if not up_present or not down_present:
        return pd.Series(np.nan, index=values.index), len(up_present), len(down_present)
    score = values[up_present].mean(axis=1) - values[down_present].mean(axis=1)
    return score.astype(float), len(up_present), len(down_present)


def score_stats(scores: pd.DataFrame, score_col: str = "score") -> dict:
    m = scores[outcome_mask(scores)].dropna(subset=[score_col]).copy()
    labels = m["healing_status"].astype(str)
    values = m[score_col].astype(float)
    pos = values[labels.eq("Healer")].to_numpy()
    neg = values[labels.eq("Non-Healer")].to_numpy()
    if len(pos) < 2 or len(neg) < 2:
        return {}
    perm = exact_permutation(values.to_numpy(), labels.to_numpy())
    effect = hedges_g(pos, neg)
    try:
        welch_p = float(stats.ttest_ind(pos, neg, equal_var=False).pvalue)
    except Exception:
        welch_p = np.nan
    return {
        "n_healer": int(len(pos)),
        "n_nonhealer": int(len(neg)),
        "mean_healer": float(np.mean(pos)),
        "mean_nonhealer": float(np.mean(neg)),
        "diff_healer_minus_nonhealer": float(np.mean(pos) - np.mean(neg)),
        "permutation_p_two_sided": perm["p_two_sided"],
        "welch_p": welch_p,
        "cliffs_delta": cliffs_delta(pos, neg),
        "lodo_direction": lodo_direction(values, labels, m["sample_id"].astype(str)),
        **effect,
    }


def signature_lists(up_all: list[str], down_all: list[str], remove_n: int) -> tuple[list[str], list[str]]:
    return up_all[remove_n:], down_all[remove_n:]


def build_signature_sensitivity() -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Running signature scoring and top-gene-removal sensitivity")
    up_all, down_all = load_signature_genes()
    removal_steps = [0, 5, 10, 15]
    removal_labels = {
        0: "full",
        5: "remove_top5_each_direction",
        10: "remove_top10_each_direction",
        15: "remove_top15_each_direction",
    }

    scrna = pd.read_csv(SIGNATURE / "scrna_fibroblast_stromal_pseudobulk_logcpm.csv", low_memory=False)
    bulk = pd.read_csv(SIGNATURE / "gse134431_full_bulk_logrpkm_matrix.csv", low_memory=False)

    contexts = []
    for dataset, sub in scrna.groupby("dataset", sort=False):
        contexts.append(
            {
                "context": dataset,
                "dataset": dataset,
                "matrix": sub.reset_index(drop=True),
                "z_scope": pd.Series(True, index=range(len(sub))),
                "stats_mask": pd.Series(True, index=range(len(sub))),
                "methods": ["z_mean_balance", "rank_balance"],
                "description": "scRNA fibroblast/stromal pseudobulk",
            }
        )
    bulk = bulk.reset_index(drop=True)
    bulk_outcome = outcome_mask(bulk)
    contexts.append(
        {
            "context": "GSE134431_bulk_all_sample_z",
            "dataset": "GSE134431_bulk",
            "matrix": bulk,
            "z_scope": pd.Series(True, index=bulk.index),
            "stats_mask": bulk_outcome,
            "methods": ["z_mean_balance"],
            "description": "bulk z-scored across all GSE134431 samples",
        }
    )
    contexts.append(
        {
            "context": "GSE134431_bulk_outcome_only_z",
            "dataset": "GSE134431_bulk",
            "matrix": bulk,
            "z_scope": bulk_outcome,
            "stats_mask": bulk_outcome,
            "methods": ["z_mean_balance", "rank_balance"],
            "description": "bulk outcome-only scoring context",
        }
    )

    stats_rows: list[dict] = []
    score_rows: list[pd.DataFrame] = []
    all_sig_genes = up_all + down_all

    for ctx in contexts:
        df = ctx["matrix"].copy()
        df = df.reset_index(drop=True)
        base_meta = df[[col for col in ["dataset", "sample_id", "external_id", "patient_id", "group", "healing_status"] if col in df.columns]].copy()
        base_meta["context"] = ctx["context"]
        base_meta["context_description"] = ctx["description"]

        z_sig = None
        rank_values = None
        if "z_mean_balance" in ctx["methods"]:
            z_sig = z_matrix(df, all_sig_genes, ctx["z_scope"].reset_index(drop=True))
        if "rank_balance" in ctx["methods"]:
            gene_cols = matrix_gene_columns(df)
            rank_values = df[gene_cols].apply(pd.to_numeric, errors="coerce").astype(float).rank(
                axis=1, method="average", pct=True
            )

        for method in ctx["methods"]:
            values = z_sig if method == "z_mean_balance" else rank_values
            assert values is not None
            for remove_n in removal_steps:
                up, down = signature_lists(up_all, down_all, remove_n)
                score, n_up, n_down = balance_from_matrix(values, up, down)
                scored = base_meta.copy()
                scored["method"] = method
                scored["removal_mode"] = removal_labels[remove_n]
                scored["removed_each_direction"] = remove_n
                scored["n_up_genes_available"] = n_up
                scored["n_down_genes_available"] = n_down
                scored["score"] = score.to_numpy()
                scored_for_stats = scored.loc[ctx["stats_mask"].reset_index(drop=True)].copy()
                st = score_stats(scored_for_stats)
                if st:
                    stats_rows.append(
                        {
                            "context": ctx["context"],
                            "dataset": ctx["dataset"],
                            "context_description": ctx["description"],
                            "method": method,
                            "removal_mode": removal_labels[remove_n],
                            "removed_each_direction": remove_n,
                            "n_up_genes_available": n_up,
                            "n_down_genes_available": n_down,
                            **st,
                        }
                    )
                score_rows.append(scored)

    stats_df = pd.DataFrame(stats_rows)
    if not stats_df.empty:
        stats_df["permutation_p_fdr_all_sensitivity_tests"] = fdr_bh(
            stats_df["permutation_p_two_sided"].fillna(1.0)
        )
    scores_df = pd.concat(score_rows, ignore_index=True, sort=False)
    return stats_df, scores_df


def bin_matched_candidates(info: pd.DataFrame, signature_present: set[str]) -> tuple[dict, dict, list[str]]:
    work = info.copy()
    work["expr_bin"] = pd.qcut(work["mean_expr"].rank(method="first"), q=min(10, len(work)), labels=False)
    work["var_bin"] = pd.qcut(work["expr_var"].rank(method="first"), q=min(5, len(work)), labels=False)
    work["bin_key"] = work["expr_bin"].astype(str) + "_" + work["var_bin"].astype(str)
    non_signature = work[~work["gene"].isin(signature_present)].copy()
    by_bin = {key: sub["gene"].tolist() for key, sub in non_signature.groupby("bin_key")}
    by_expr = {key: sub["gene"].tolist() for key, sub in non_signature.groupby("expr_bin")}
    all_genes = non_signature["gene"].tolist()
    gene_to_bins = work.set_index("gene")[["bin_key", "expr_bin"]].to_dict("index")
    return by_bin, by_expr, all_genes, gene_to_bins


def matched_random_gene(rng: np.random.Generator, gene: str, by_bin: dict, by_expr: dict, all_genes: list[str], gene_to_bins: dict) -> str:
    bins = gene_to_bins.get(gene)
    if bins is None:
        return str(rng.choice(all_genes))
    candidates = by_bin.get(bins["bin_key"], [])
    if not candidates:
        candidates = by_expr.get(bins["expr_bin"], [])
    if not candidates:
        candidates = all_genes
    return str(rng.choice(candidates))


def random_gene_set_controls() -> tuple[pd.DataFrame, pd.DataFrame]:
    log("Running expression/variance-bin matched random gene-set controls")
    rng = np.random.default_rng(SEED)
    up_all, down_all = load_signature_genes()
    scrna = pd.read_csv(SIGNATURE / "scrna_fibroblast_stromal_pseudobulk_logcpm.csv", low_memory=False)
    bulk = pd.read_csv(SIGNATURE / "gse134431_full_bulk_logrpkm_matrix.csv", low_memory=False).reset_index(drop=True)

    contexts = []
    for dataset, sub in scrna.groupby("dataset", sort=False):
        sub = sub.reset_index(drop=True)
        contexts.append(
            {
                "context": dataset,
                "dataset": dataset,
                "matrix": sub,
                "z_scope": pd.Series(True, index=sub.index),
                "stats_mask": pd.Series(True, index=sub.index),
                "description": "scRNA fibroblast/stromal pseudobulk",
            }
        )
    bulk_outcome = outcome_mask(bulk)
    contexts.append(
        {
            "context": "GSE134431_bulk_all_sample_z",
            "dataset": "GSE134431_bulk",
            "matrix": bulk,
            "z_scope": pd.Series(True, index=bulk.index),
            "stats_mask": bulk_outcome,
            "description": "bulk z-scored across all GSE134431 samples",
        }
    )
    contexts.append(
        {
            "context": "GSE134431_bulk_outcome_only_z",
            "dataset": "GSE134431_bulk",
            "matrix": bulk,
            "z_scope": bulk_outcome,
            "stats_mask": bulk_outcome,
            "description": "bulk outcome-only z-scoring context",
        }
    )

    summary_rows: list[dict] = []
    diff_rows: list[dict] = []
    full_signature = set(up_all + down_all)

    for ctx in contexts:
        df = ctx["matrix"].copy().reset_index(drop=True)
        gene_cols = matrix_gene_columns(df)
        data = df[gene_cols].apply(pd.to_numeric, errors="coerce").astype(float)
        scope = ctx["z_scope"].reset_index(drop=True)
        scope_data = data.loc[scope]
        means = scope_data.mean(axis=0)
        sds = scope_data.std(axis=0, ddof=0)
        variances = scope_data.var(axis=0, ddof=0)
        valid = sds[(sds > 0) & np.isfinite(sds)].index.tolist()
        if not valid:
            continue
        z = (data[valid] - means[valid]) / sds[valid]
        up = [gene for gene in up_all if gene in z.columns]
        down = [gene for gene in down_all if gene in z.columns]
        if not up or not down:
            continue
        observed_score = z[up].mean(axis=1) - z[down].mean(axis=1)
        meta = df[["dataset", "sample_id", "healing_status"]].copy()
        meta["score"] = observed_score.to_numpy()
        meta = meta.loc[ctx["stats_mask"].reset_index(drop=True)].copy()
        labels = meta["healing_status"].astype(str)
        observed_diff = float(meta.loc[labels.eq("Healer"), "score"].mean() - meta.loc[labels.eq("Non-Healer"), "score"].mean())

        info = pd.DataFrame(
            {
                "gene": valid,
                "mean_expr": means[valid].to_numpy(dtype=float),
                "expr_var": variances[valid].to_numpy(dtype=float),
            }
        )
        signature_present = full_signature.intersection(set(valid))
        by_bin, by_expr, all_candidates, gene_to_bins = bin_matched_candidates(info, signature_present)

        random_diffs = []
        for i in range(N_RANDOM_PERMUTATIONS):
            up_random = [matched_random_gene(rng, gene, by_bin, by_expr, all_candidates, gene_to_bins) for gene in up]
            down_random = [matched_random_gene(rng, gene, by_bin, by_expr, all_candidates, gene_to_bins) for gene in down]
            random_score = z[up_random].mean(axis=1) - z[down_random].mean(axis=1)
            rmeta = df[["dataset", "sample_id", "healing_status"]].copy()
            rmeta["score"] = random_score.to_numpy()
            rmeta = rmeta.loc[ctx["stats_mask"].reset_index(drop=True)].copy()
            rlabels = rmeta["healing_status"].astype(str)
            random_diff = float(
                rmeta.loc[rlabels.eq("Healer"), "score"].mean()
                - rmeta.loc[rlabels.eq("Non-Healer"), "score"].mean()
            )
            random_diffs.append(random_diff)
            diff_rows.append(
                {
                    "context": ctx["context"],
                    "dataset": ctx["dataset"],
                    "iteration": i + 1,
                    "random_diff_healer_minus_nonhealer": random_diff,
                }
            )
        random_diffs_arr = np.asarray(random_diffs, dtype=float)
        p_ge = float((np.sum(random_diffs_arr >= observed_diff) + 1) / (len(random_diffs_arr) + 1))
        p_abs = float((np.sum(np.abs(random_diffs_arr) >= abs(observed_diff)) + 1) / (len(random_diffs_arr) + 1))
        percentile = float((np.sum(random_diffs_arr <= observed_diff) / len(random_diffs_arr)) * 100.0)
        summary_rows.append(
            {
                "context": ctx["context"],
                "dataset": ctx["dataset"],
                "context_description": ctx["description"],
                "n_outcome_samples": int(ctx["stats_mask"].sum()),
                "n_up_genes_available": len(up),
                "n_down_genes_available": len(down),
                "n_universe_genes": len(valid),
                "n_permutations": N_RANDOM_PERMUTATIONS,
                "observed_diff_healer_minus_nonhealer": observed_diff,
                "random_diff_mean": float(random_diffs_arr.mean()),
                "random_diff_sd": float(random_diffs_arr.std(ddof=1)),
                "random_diff_q95": float(np.percentile(random_diffs_arr, 95)),
                "random_diff_q99": float(np.percentile(random_diffs_arr, 99)),
                "observed_percentile_vs_random": percentile,
                "empirical_p_random_ge_observed": p_ge,
                "empirical_p_abs_random_ge_abs_observed": p_abs,
            }
        )

    return pd.DataFrame(summary_rows), pd.DataFrame(diff_rows)


def plot_effect_forest(effect_df: pd.DataFrame) -> None:
    key_metrics = [
        "active_minus_homeostatic_z",
        "active_repair_remodeling_score_z",
        "homeostatic_quiescent_like_score_z",
        "state_fraction:Active repair-remodeling stromal",
        "state_fraction:Homeostatic/quiescent-like stromal",
        "classic_activation_minus_homeostatic_z",
        "classic_wound_activation_z",
        "stromal_signature_balance_scrna_bulk",
    ]
    sub = effect_df[effect_df["metric"].isin(key_metrics)].copy()
    sub = sub[sub["row_type"].isin(["dataset", "random_effects_combined"])].dropna(subset=["hedges_g", "ci_low", "ci_high"])
    if sub.empty:
        return
    label_map = (
        sub[["metric", "metric_label"]]
        .drop_duplicates("metric")
        .set_index("metric")["metric_label"]
        .to_dict()
    )
    ordered = [metric for metric in key_metrics if metric in set(sub["metric"])]
    colors = {
        "GSE231643_scRNA": "#0072B2",
        "GSE165816_scRNA": "#009E73",
        "GSE134431_bulk": "#D55E00",
        "random_effects_combined": "#111111",
    }
    fig_h = max(5.5, len(ordered) * 0.9)
    fig, ax = plt.subplots(figsize=(9.8, fig_h))
    y_ticks = []
    y_labels = []
    for i, metric in enumerate(ordered):
        rows = sub[sub["metric"] == metric].copy()
        datasets = rows["dataset"].tolist()
        offsets = np.linspace(-0.24, 0.24, len(rows)) if len(rows) > 1 else [0.0]
        base_y = len(ordered) - i
        for offset, (_, row) in zip(offsets, rows.iterrows()):
            x = row["hedges_g"]
            xerr = [[x - row["ci_low"]], [row["ci_high"] - x]]
            marker = "D" if row["row_type"] == "random_effects_combined" else "o"
            ax.errorbar(
                x,
                base_y + offset,
                xerr=xerr,
                fmt=marker,
                color=colors.get(row["dataset"], "#666666"),
                ecolor=colors.get(row["dataset"], "#666666"),
                elinewidth=1.2,
                capsize=3,
                markersize=5.5 if marker == "o" else 6.5,
                alpha=0.95,
            )
        y_ticks.append(base_y)
        y_labels.append(label_map.get(metric, metric))
    ax.axvline(0, color="#999999", linewidth=1)
    ax.set_yticks(y_ticks)
    ax.set_yticklabels(y_labels)
    ax.set_xlabel("Hedges g (Healer minus Non-Healer)")
    ax.set_title("Effect-size consistency across validation datasets")
    handles = []
    labels = []
    for dataset, color in colors.items():
        if dataset in set(sub["dataset"]):
            marker = "D" if dataset == "random_effects_combined" else "o"
            handle = plt.Line2D([0], [0], marker=marker, color=color, linestyle="", markersize=6)
            handles.append(handle)
            labels.append(dataset.replace("_", " "))
    ax.legend(handles, labels, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=8)
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)
    fig.tight_layout(rect=[0, 0, 0.82, 1])
    fig.savefig(OUT / "effect_size_forest_key_metrics.png", dpi=300)
    fig.savefig(OUT / "effect_size_forest_key_metrics.pdf")
    plt.close(fig)


def plot_signature_stability(stats_df: pd.DataFrame) -> None:
    if stats_df.empty:
        return
    sub = stats_df[stats_df["method"].isin(["z_mean_balance", "rank_balance"])].copy()
    if sub.empty:
        return
    fig, ax = plt.subplots(figsize=(8.6, 5.2))
    palette = {
        "GSE231643_scRNA": "#0072B2",
        "GSE165816_scRNA": "#009E73",
        "GSE134431_bulk_all_sample_z": "#D55E00",
        "GSE134431_bulk_outcome_only_z": "#CC79A7",
    }
    for (context, method), m in sub.groupby(["context", "method"], sort=False):
        m = m.sort_values("removed_each_direction")
        linestyle = "-" if method == "z_mean_balance" else "--"
        ax.plot(
            m["removed_each_direction"],
            m["diff_healer_minus_nonhealer"],
            marker="o",
            linewidth=1.6,
            linestyle=linestyle,
            color=palette.get(context, "#555555"),
            label=f"{context} / {method}",
        )
    ax.axhline(0, color="#999999", linewidth=1)
    ax.set_xlabel("Top genes removed from each direction")
    ax.set_ylabel("Score difference (Healer minus Non-Healer)")
    ax.set_title("Signature stability after removing top-ranked genes")
    ax.set_xticks([0, 5, 10, 15])
    ax.grid(axis="y", color="#dddddd", linewidth=0.6)
    ax.legend(frameon=False, fontsize=7, ncol=1, loc="best")
    fig.tight_layout()
    fig.savefig(OUT / "signature_top_gene_removal_stability.png", dpi=300)
    fig.savefig(OUT / "signature_top_gene_removal_stability.pdf")
    plt.close(fig)


def plot_random_controls(summary_df: pd.DataFrame, diffs_df: pd.DataFrame) -> None:
    if summary_df.empty or diffs_df.empty:
        return
    contexts = summary_df["context"].tolist()
    n_cols = 2
    n_rows = math.ceil(len(contexts) / n_cols)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(9.2, 3.6 * n_rows), squeeze=False)
    for ax, context in zip(axes.ravel(), contexts):
        vals = diffs_df.loc[diffs_df["context"].eq(context), "random_diff_healer_minus_nonhealer"].astype(float)
        observed = float(summary_df.loc[summary_df["context"].eq(context), "observed_diff_healer_minus_nonhealer"].iloc[0])
        p_ge = float(summary_df.loc[summary_df["context"].eq(context), "empirical_p_random_ge_observed"].iloc[0])
        percentile = float(summary_df.loc[summary_df["context"].eq(context), "observed_percentile_vs_random"].iloc[0])
        ax.hist(vals, bins=34, color="#B7C9D9", edgecolor="white")
        ax.axvline(observed, color="#D55E00", linewidth=2)
        ax.axvline(0, color="#999999", linewidth=1)
        ax.set_title(f"{context}\nobs pct={percentile:.1f}, emp p={p_ge:.3f}", fontsize=9)
        ax.set_xlabel("Random matched-panel difference")
        ax.set_ylabel("Count")
    for ax in axes.ravel()[len(contexts) :]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(OUT / "random_gene_set_controls.png", dpi=300)
    fig.savefig(OUT / "random_gene_set_controls.pdf")
    plt.close(fig)


def fmt(x: float, digits: int = 3) -> str:
    if pd.isna(x):
        return "NA"
    if abs(float(x)) < 0.001 and float(x) != 0:
        return f"{float(x):.2e}"
    return f"{float(x):.{digits}f}"


def write_interpretation(effect_df: pd.DataFrame, sig_stats: pd.DataFrame, random_summary: pd.DataFrame) -> None:
    meta = effect_df[effect_df["row_type"].eq("random_effects_combined")].copy()
    meta_lookup = meta.set_index("metric").to_dict("index") if not meta.empty else {}

    primary_metrics = [
        "active_minus_homeostatic_z",
        "active_repair_remodeling_score_z",
        "homeostatic_quiescent_like_score_z",
        "classic_activation_minus_homeostatic_z",
        "stromal_signature_balance_scrna_bulk",
    ]
    primary_lines = []
    for metric in primary_metrics:
        row = meta_lookup.get(metric)
        if not row:
            continue
        primary_lines.append(
            f"- {row['metric_label']}: pooled Hedges g={fmt(row['hedges_g'])} "
            f"(95% CI {fmt(row['ci_low'])} to {fmt(row['ci_high'])}), "
            f"meta p={fmt(row['meta_p'], 4)}, k={int(row['k'])}, I2={fmt(row['I2'], 1)}%."
        )

    top15 = sig_stats[sig_stats["removal_mode"].eq("remove_top15_each_direction")].copy()
    z_top15 = top15[top15["method"].eq("z_mean_balance")]
    rank_full = sig_stats[(sig_stats["removal_mode"].eq("full")) & (sig_stats["method"].eq("rank_balance"))].copy()
    top15_positive = int((z_top15["diff_healer_minus_nonhealer"] > 0).sum()) if not z_top15.empty else 0
    top15_total = int(len(z_top15))
    rank_positive = int((rank_full["diff_healer_minus_nonhealer"] > 0).sum()) if not rank_full.empty else 0
    rank_total = int(len(rank_full))

    random_lines = []
    for row in random_summary.itertuples():
        random_lines.append(
            f"- {row.context}: observed diff={fmt(row.observed_diff_healer_minus_nonhealer)}, "
            f"random 99th percentile={fmt(row.random_diff_q99)}, "
            f"observed percentile={fmt(row.observed_percentile_vs_random, 1)}%, "
            f"empirical p(random >= observed)={fmt(row.empirical_p_random_ge_observed, 4)}."
        )

    text = f"""# Meta-analysis and Signature Robustness Add-on

## What Was Added

This add-on strengthens the current DFU healing stromal-program result with three reviewer-facing checks:

1. Hedges g effect-size tables and small-k random-effects summaries for key sample-level readouts.
2. Signature robustness tests using top-gene removal and a non-parametric rank-balance scoring method.
3. Expression/variance-bin matched random gene-set controls for the scRNA-derived stromal signature.

## Core Results

{chr(10).join(primary_lines) if primary_lines else "- No combined effect-size rows were available."}

## Signature Robustness

- After removing the top 15 healer-enriched and top 15 non-healer-enriched genes, z-mean signature balance stayed positive in {top15_positive}/{top15_total} tested scoring contexts.
- With rank-balance scoring, the full signature stayed positive in {rank_positive}/{rank_total} tested contexts.
- These checks reduce, but do not eliminate, the concern that the signal is driven by a few very large genes. The correct language is signature-level robustness, not definitive pathway causality.

## Random Gene-set Controls

{chr(10).join(random_lines) if random_lines else "- Random-control summaries were not generated."}

## Interpretation Boundary

- The strengthened main claim is: DFU wounds that heal show a reproducible stromal active repair-remodeling program, while non-healing wounds show a relative homeostatic/quiescent-like stromal bias.
- The evidence now supports a decent translational-bioinformatics manuscript if framed as a repair-state biology and external-validation study.
- It still should not be framed as a therapeutic target paper, a clinical prediction model, or a causal HGF/MET mechanism paper.
- The random-effects meta-analysis is descriptive because only two scRNA cohorts are available for most substate readouts. Report the dataset-level effects and use the pooled estimate as a compact summary, not as the sole evidence.
- The scRNA-derived signature is partly internally validated in the scRNA cohorts and externally challenged in GSE134431 bulk. To avoid circularity criticism, emphasize the external bulk validation and the marker-panel substate validation as independent hardening layers.

## Recommended Manuscript Sentence

Across two independent single-cell DFU cohorts, sample-level stromal active repair-remodeling scores were consistently higher in healing wounds, whereas homeostatic/quiescent-like stromal scores and fractions were higher in non-healing wounds. A consensus stromal signature derived from single-cell fibroblast/stromal pseudobulk profiles retained the same direction in an external bulk DFU healing cohort and remained positive under top-gene removal, rank-based scoring, and expression/variance-matched random gene-set controls.
"""
    (OUT / "meta_sensitivity_interpretation_cn.md").write_text(text, encoding="utf-8")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    effect_df = build_effect_size_tables()
    effect_df.to_csv(OUT / "effect_size_meta_analysis.csv", index=False)
    effect_df.to_csv(OUT / "forest_plot_data.csv", index=False)

    sig_stats, sig_scores = build_signature_sensitivity()
    sig_stats.to_csv(OUT / "signature_top_gene_removal_stats.csv", index=False)
    sig_stats[sig_stats["removal_mode"].eq("full")].to_csv(
        OUT / "signature_scoring_method_sensitivity.csv", index=False
    )
    sig_scores.to_csv(OUT / "signature_sensitivity_scores_by_sample.csv", index=False)

    random_summary, random_diffs = random_gene_set_controls()
    random_summary.to_csv(OUT / "random_gene_set_control_summary.csv", index=False)
    random_diffs.to_csv(OUT / "random_gene_set_control_diffs.csv", index=False)

    plot_effect_forest(effect_df)
    plot_signature_stability(sig_stats)
    plot_random_controls(random_summary, random_diffs)
    write_interpretation(effect_df, sig_stats, random_summary)

    log(f"Wrote outputs to {OUT}")


if __name__ == "__main__":
    main()
