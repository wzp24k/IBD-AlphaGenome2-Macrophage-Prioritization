from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
BASE = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
DOCKING = DRUG_DIR / "ruboxistaurin_analog_vina_meeko_docking.csv"
CONTACTS = (
    DRUG_DIR / "ruboxistaurin_analog_vina_meeko_pose_contacts.csv"
)
OUTPUT = DRUG_DIR / "ruboxistaurin_analog_meeko_integrated_ranking.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_analog_meeko_integration_audit.json"


def main() -> None:
    ranking = pd.read_csv(BASE).drop(
        columns=[
            "vina_flexible_affinity_kcal_mol",
            "flexible_torsions",
            "flexible_crystal_contact_overlap_fraction",
            "flexible_variable_hotspots_contacted",
            "flexible_docking_geometry_score",
            "docking_geometry_score",
        ],
        errors="ignore",
    )
    ranking = ranking.rename(
        columns={
            "maximum_fold_vs_other_pkc": (
                "prkcb_vs_highest_other_pkc_max_crossdoc_fold"
            )
        }
    )
    docking = pd.read_csv(DOCKING)
    contacts = pd.read_csv(CONTACTS)
    ranking = ranking.merge(
        docking[
            [
                "active_chembl_id",
                "vina_meeko_affinity_kcal_mol",
                "vina_pose_models",
                "meeko_pdbqt_atoms",
            ]
        ],
        on="active_chembl_id",
        how="left",
    ).merge(
        contacts,
        on="active_chembl_id",
        how="left",
    )
    affinity_score = (
        (-ranking["vina_meeko_affinity_kcal_mol"] - 6.0) / 4.0
    ).clip(0.0, 1.0)
    ranking["meeko_docking_geometry_score"] = (
        0.70 * affinity_score
        + 0.30 * ranking["meeko_crystal_contact_overlap_fraction"]
    )
    has_meeko = ranking["vina_meeko_affinity_kcal_mol"].notna()
    ranking["docking_only_score"] = np.where(
        has_meeko,
        0.55 * ranking["meeko_docking_geometry_score"]
        + 0.30 * ranking["admet_proxy_score"]
        + 0.15 * ranking["similarity"] / 100.0,
        np.nan,
    )
    measured = ranking["prkcb_max_pchembl"].notna()
    ranking["integrated_measured_score"] = (
        0.40 * ranking["activity_score_norm"]
        + 0.30 * ranking["selectivity_score_norm"]
        + 0.20 * ranking["meeko_docking_geometry_score"]
        + 0.10 * ranking["admet_proxy_score"]
    )
    ranking.loc[~measured, "integrated_measured_score"] = np.nan
    ranking["integrated_tier"] = np.select(
        [
            measured
            & ranking["integrated_measured_score"].ge(0.75)
            & ranking["meeko_docking_geometry_score"].ge(0.35)
            & ranking["ro5_pass"],
            measured & ranking["integrated_measured_score"].ge(0.55),
            measured,
        ],
        ["A_measured_lead", "B_measured_followup", "C_measured"],
        default="D_virtual_or_unmeasured",
    )
    ranking = ranking.sort_values(
        ["integrated_measured_score", "docking_only_score"],
        ascending=False,
        na_position="last",
    )
    ranking["canonical_docking_method"] = (
        "Meeko Vina preset; wild-type D427 receptor"
    )
    ranking.to_csv(OUTPUT, index=False)
    measured_table = ranking.loc[measured].reset_index(drop=True)
    rubox_rank = int(
        measured_table.index[
            measured_table["active_chembl_id"].eq("CHEMBL91829")
        ][0]
        + 1
    )
    audit = {
        "measured_candidates_reranked": int(measured.sum()),
        "ruboxistaurin_rank_among_measured": rubox_rank,
        "ruboxistaurin_integrated_score": float(
            measured_table.loc[
                measured_table["active_chembl_id"].eq("CHEMBL91829"),
                "integrated_measured_score",
            ].iloc[0]
        ),
        "CHEMBL311543_integrated_score": float(
            measured_table.loc[
                measured_table["active_chembl_id"].eq("CHEMBL311543"),
                "integrated_measured_score",
            ].iloc[0]
        ),
        "tier_a": measured_table.loc[
            measured_table["integrated_tier"].eq("A_measured_lead"),
            "active_chembl_id",
        ].tolist(),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(
        measured_table[
            [
                "active_chembl_id",
                "prkcb_max_pchembl",
                "minimum_matched_selectivity_fold",
                "vina_meeko_affinity_kcal_mol",
                "meeko_crystal_contact_overlap_fraction",
                "integrated_measured_score",
                "integrated_tier",
            ]
        ]
        .head(15)
        .to_string(index=False)
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

