from __future__ import annotations

from pathlib import Path

import pandas as pd

from run_stromal_signature_bridge_validation import OUT, score_outcome_stats, score_signature


def main() -> None:
    signature = pd.read_csv(OUT / "scrna_consensus_stromal_signature_genes.csv")
    bulk_matrix = pd.read_csv(OUT / "gse134431_full_bulk_logrpkm_matrix.csv")

    outcome_scores = score_signature(
        bulk_matrix,
        signature,
        "GSE134431_bulk_outcome_only_z",
        restrict_to_outcome=True,
    )
    outcome_scores.to_csv(OUT / "gse134431_stromal_signature_scores_outcome_only_z.csv", index=False)

    outcome_stats = score_outcome_stats(
        outcome_scores,
        "GSE134431_bulk",
        ["healer_stromal_signature_score", "nonhealer_stromal_signature_score", "stromal_signature_balance"],
    )
    outcome_stats.to_csv(OUT / "gse134431_stromal_signature_outcome_only_z_stats.csv", index=False)

    lines = [
        "# GSE134431 outcome-only z-score sensitivity",
        "",
        "This sensitivity analysis recomputes stromal signature scores after restricting z-score scaling to DFU Healer and Non-Healer samples only.",
        "",
    ]
    for row in outcome_stats.itertuples():
        lines.append(
            f"- {row.metric}: diff={row.diff_healer_minus_nonhealer:.3f}, perm p={row.permutation_p_two_sided:.4g}, "
            f"Cliff={row.cliffs_delta:.3f}, LODO={row.lodo_direction}"
        )
    (OUT / "gse134431_outcome_only_z_sensitivity_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Done. Results written to {OUT}")


if __name__ == "__main__":
    main()
