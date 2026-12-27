from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DRUG_DIR = ROOT / "results" / "drug_design"
PRIORITIES = DRUG_DIR / "ruboxistaurin_chembl_analog_priorities.csv"
DOCKING = DRUG_DIR / "ruboxistaurin_analog_vina_docking.csv"
CONTACTS = DRUG_DIR / "ruboxistaurin_analog_pose_contacts.csv"
OUTPUT = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
AUDIT = DRUG_DIR / "ruboxistaurin_analog_integrated_audit.json"


def clip01(values: pd.Series) -> pd.Series:
    return values.clip(lower=0, upper=1)


def main() -> None:
    priorities = pd.read_csv(PRIORITIES)
    docking = pd.read_csv(DOCKING)
    contacts = pd.read_csv(CONTACTS)
    table = priorities.merge(
        docking[
            [
                "active_chembl_id",
                "vina_affinity_kcal_mol",
                "vina_returncode",
                "vina_pose_path",
            ]
        ],
        on="active_chembl_id",
        how="left",
    )
    table = table.merge(
        contacts[
            [
                "active_chembl_id",
                "crystal_contact_overlap_fraction",
                "variable_hotspots_contacted",
                "variable_hotspot_residues",
            ]
        ],
        on="active_chembl_id",
        how="left",
    )

    numeric_columns = [
        "alogp",
        "full_mwt",
        "hba",
        "hbd",
        "psa",
        "qed_weighted",
        "rtb",
        "ro5_violations",
        "prkcb_max_pchembl",
        "minimum_matched_selectivity_fold",
        "vina_affinity_kcal_mol",
        "crystal_contact_overlap_fraction",
        "variable_hotspots_contacted",
    ]
    for column in numeric_columns:
        table[column] = pd.to_numeric(table[column], errors="coerce")

    table["ro5_pass"] = (
        table["full_mwt"].le(500)
        & table["alogp"].le(5)
        & table["hbd"].le(5)
        & table["hba"].le(10)
    )
    table["veber_pass"] = (
        table["psa"].le(140)
        & table["rtb"].le(10)
    )
    table["acceptability_risk_flag"] = (
        table["full_mwt"].gt(500)
        | table["alogp"].gt(5)
        | table["hbd"].gt(5)
        | table["hba"].gt(10)
        | table["psa"].gt(140)
        | table["rtb"].gt(10)
        | table["qed_weighted"].lt(0.25)
    )
    table["admet_proxy_risk_count"] = (
        table["full_mwt"].gt(500).astype(int)
        + table["alogp"].gt(5).astype(int)
        + table["hbd"].gt(5).astype(int)
        + table["hba"].gt(10).astype(int)
        + table["psa"].gt(140).astype(int)
        + table["rtb"].gt(10).astype(int)
        + table["qed_weighted"].lt(0.25).astype(int)
    )
    table["admet_proxy_score"] = 1 - (
        table["admet_proxy_risk_count"] / 7
    )
    table["admet_proxy_class"] = np.select(
        [
            table["admet_proxy_risk_count"].eq(0),
            table["admet_proxy_risk_count"].eq(1),
            table["admet_proxy_risk_count"].ge(2),
        ],
        ["low", "moderate", "elevated"],
        default="unknown",
    )

    table["docking_score_norm"] = clip01(
        (-table["vina_affinity_kcal_mol"] - 6) / 4
    )
    table["docking_geometry_score"] = (
        0.70 * table["docking_score_norm"]
        + 0.30 * table["crystal_contact_overlap_fraction"]
    )
    table["activity_score_norm"] = clip01(
        (table["prkcb_max_pchembl"] - 6) / 2.5
    )
    table["selectivity_score_norm"] = clip01(
        np.log10(table["minimum_matched_selectivity_fold"]) / 2
    )
    table["integrated_measured_score"] = (
        0.40 * table["activity_score_norm"]
        + 0.30 * table["selectivity_score_norm"]
        + 0.20 * table["docking_geometry_score"]
        + 0.10 * table["admet_proxy_score"]
    )
    measured = table["prkcb_max_pchembl"].notna()
    table.loc[~measured, "integrated_measured_score"] = np.nan
    table["integrated_tier"] = np.select(
        [
            measured
            & table["integrated_measured_score"].ge(0.75)
            & table["vina_affinity_kcal_mol"].le(-7.5)
            & table["ro5_pass"],
            measured & table["integrated_measured_score"].ge(0.55),
            measured,
        ],
        ["A_measured_lead", "B_measured_followup", "C_measured"],
        default="D_virtual_or_unmeasured",
    )
    table["docking_only_score"] = (
        0.55 * table["docking_geometry_score"]
        + 0.30 * table["admet_proxy_score"]
        + 0.15 * table["similarity"] / 100
    )

    table = table.sort_values(
        ["integrated_measured_score", "docking_only_score"],
        ascending=False,
        na_position="last",
    )
    table.to_csv(OUTPUT, index=False)

    audit = {
        "analogs_total": len(table),
        "analogs_docked": int(
            table["vina_affinity_kcal_mol"].notna().sum()
        ),
        "analogs_with_prkcb_activity": int(measured.sum()),
        "low_admet_proxy_risk": int(
            table["admet_proxy_class"].eq("low").sum()
        ),
        "measured_tier_A": int(
            table["integrated_tier"].eq("A_measured_lead").sum()
        ),
        "measured_tier_B": int(
            table["integrated_tier"].eq("B_measured_followup").sum()
        ),
        "measured_tier_C": int(
            table["integrated_tier"].eq("C_measured").sum()
        ),
        "virtual_or_unmeasured": int(
            table["integrated_tier"].eq("D_virtual_or_unmeasured").sum()
        ),
        "ruboxistaurin_rank_among_measured": int(
            table.loc[measured]
            .reset_index(drop=True)["active_chembl_id"]
            .eq("CHEMBL91829")
            .idxmax()
            + 1
        ),
        "all_checks_pass": bool(
            len(table) == 39
            and table["vina_affinity_kcal_mol"].notna().sum() == 39
        ),
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(
        table.loc[measured]
        .head(20)[
            [
                "active_chembl_id",
                "pref_name",
                "prkcb_max_pchembl",
                "minimum_matched_selectivity_fold",
                "vina_affinity_kcal_mol",
                "ro5_pass",
                "veber_pass",
                "admet_proxy_class",
                "integrated_measured_score",
                "integrated_tier",
            ]
        ]
        .to_string(index=False)
    )
    print("\nDOCKING-ONLY OPPORTUNITIES")
    print(
        table.loc[~measured]
        .sort_values("docking_only_score", ascending=False)
        .head(15)[
            [
                "active_chembl_id",
                "similarity",
                "vina_affinity_kcal_mol",
                "full_mwt",
                "alogp",
                "psa",
                "qed_weighted",
                "ro5_pass",
                "veber_pass",
                "docking_only_score",
            ]
        ]
        .to_string(index=False)
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
