from __future__ import annotations

# Superseded by scripts/111_render_meeko_prkcb_screen.py. The manual PDBQT
# preparation and engineered N427 receptor used here were removed after audit.

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DRUG_DIR = ROOT / "results" / "drug_design"
RANKING = DRUG_DIR / "ruboxistaurin_analog_integrated_ranking.csv"
FIGURE_PNG = DRUG_DIR / "ruboxistaurin_analog_screen.png"
FIGURE_PDF = DRUG_DIR / "ruboxistaurin_analog_screen.pdf"
REPORT = DRUG_DIR / "RUBOXISTAURIN_ANALOG_SCREENING_REPORT.md"


def main() -> None:
    table = pd.read_csv(RANKING)
    measured = table["prkcb_max_pchembl"].notna().copy()
    table["display_docking_affinity"] = table[
        "vina_flexible_affinity_kcal_mol"
    ].fillna(table["vina_affinity_kcal_mol"])
    measured_table = table[measured].copy()
    docking_only = table[~measured].copy()

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax = axes[0]
    selectivity = np.log10(
        measured_table["minimum_matched_selectivity_fold"].fillna(1)
    )
    scatter = ax.scatter(
        measured_table["display_docking_affinity"],
        measured_table["prkcb_max_pchembl"],
        c=selectivity,
        s=40 + 90 * measured_table["qed_weighted"].fillna(0),
        cmap="viridis",
        alpha=0.82,
        edgecolor="white",
        linewidth=0.5,
    )
    annotation_ids = {
        "CHEMBL91829": "Ruboxistaurin",
        "CHEMBL311543": "N-demethyl",
        "CHEMBL91959": "Piperazine",
        "CHEMBL292495": "Diol",
        "CHEMBL316239": "Primary amine",
    }
    annotation_offsets = {
        "Ruboxistaurin": (-88, -34),
        "N-demethyl": (12, -28),
        "Piperazine": (6, 7),
        "Diol": (-24, 10),
        "Primary amine": (5, 8),
    }
    for _, row in measured_table.iterrows():
        if row["active_chembl_id"] in annotation_ids:
            label = annotation_ids[row["active_chembl_id"]]
            ax.annotate(
                label,
                (row["display_docking_affinity"], row["prkcb_max_pchembl"]),
                xytext=annotation_offsets[label],
                textcoords="offset points",
                fontsize=7,
                arrowprops={"arrowstyle": "-", "color": "#555555", "lw": 0.6},
            )
    ax.axvline(-8.054, color="#9b2226", linestyle="--", linewidth=1)
    ax.set_xlabel("Vina affinity (kcal/mol; more negative is favorable)")
    ax.set_ylabel("PRKCB pChEMBL")
    ax.set_title("Measured PRKCB analogs", loc="left", fontweight="bold")
    colorbar = fig.colorbar(scatter, ax=ax, fraction=0.04, pad=0.02)
    colorbar.set_label("log10 minimum selectivity")

    ax = axes[1]
    top_virtual = docking_only.sort_values(
        "docking_only_score", ascending=False
    ).head(12).copy()
    colors = top_virtual["admet_proxy_class"].map(
        {"low": "#2a9d8f", "moderate": "#e9c46a", "elevated": "#e76f51"}
    )
    ax.barh(
        top_virtual["active_chembl_id"],
        top_virtual["display_docking_affinity"],
        color=colors,
    )
    ax.axvline(-8.054, color="#9b2226", linestyle="--", linewidth=1)
    ax.invert_yaxis()
    ax.set_xlabel("Vina affinity (kcal/mol)")
    ax.set_title("Unmeasured docking opportunities", loc="left", fontweight="bold")

    ax = axes[2]
    classes = table["admet_proxy_class"].map(
        {"low": "#2a9d8f", "moderate": "#e9c46a", "elevated": "#e76f51"}
    )
    ax.scatter(
        table["full_mwt"],
        table["alogp"],
        c=classes,
        s=45,
        alpha=0.85,
        edgecolor="white",
        linewidth=0.4,
    )
    ax.axvline(500, color="#555555", linestyle="--", linewidth=1)
    ax.axhline(5, color="#555555", linestyle="--", linewidth=1)
    rubox = table[table["active_chembl_id"].eq("CHEMBL91829")].iloc[0]
    ax.annotate(
        "Ruboxistaurin",
        (rubox["full_mwt"], rubox["alogp"]),
        xytext=(6, -12),
        textcoords="offset points",
        fontsize=7,
    )
    ax.set_xlabel("Molecular weight")
    ax.set_ylabel("Calculated logP")
    ax.set_title("ADMET rule-based proxy", loc="left", fontweight="bold")

    fig.suptitle(
        "Ruboxistaurin analog library: measured evidence, docking and developability",
        fontsize=12,
        y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIGURE_PNG, dpi=300)
    fig.savefig(FIGURE_PDF)
    plt.close(fig)

    top_measured = measured_table.sort_values(
        "integrated_measured_score", ascending=False
    ).head(8)
    top_docking = docking_only.sort_values(
        "docking_only_score", ascending=False
    ).head(8)
    report = """# Ruboxistaurin analog-library screen

## Library

- ChEMBL similarity to ruboxistaurin at >=50%: 42 records.
- Unique parent molecules after salt/deduplication: 39.
- Parents with at least one PKC activity: 30.
- Parents with PRKCB activity: 24.
- PubChem 3D structures available: 39.
- Vina rigid-conformer docking completed successfully: 39/39.
- Top 15 candidates were regenerated with flexible torsion trees and redocked
  successfully with Vina.

The docking box was reduced from 26 to 16 Angstrom around the
ruboxistaurin-bound `9S9T` pocket after contact auditing showed alternate-site
poses in the larger box. After flexible-torsion redocking, ruboxistaurin
retained 18/20 crystal-contacts; `CHEMBL311543` retained 19/20,
`CHEMBL91959` retained 18/20,
`CHEMBL292495` retained 19/20 and `CHEMBL316239` retained 19/20.

## Measured candidates

The highest integrated scores require real PRKCB activity.
The top measured analogues were:

"""
    for _, row in top_measured.iterrows():
        report += (
            f"- `{row['active_chembl_id']}`: PRKCB pChEMBL "
            f"{row['prkcb_max_pchembl']:.2f}, minimum matched selectivity "
            f"{row['minimum_matched_selectivity_fold']:.1f}-fold, Vina "
            f"{row['display_docking_affinity']:.2f} kcal/mol, "
            f"{row['integrated_tier']}.\n"
        )
    report += """
Ruboxistaurin ranks first among measured analogues. The N-demethyl analogue
`CHEMBL311543` ranks second and retains low ADMET-proxy risk. The piperazine
analogue `CHEMBL91959` has stronger selectivity but exceeds the 500 Da
threshold.

## Docking-only opportunities

The following molecules lack usable PRKCB activity and must remain virtual:

"""
    for _, row in top_docking.iterrows():
        report += (
            f"- `{row['active_chembl_id']}`: similarity "
            f"{row['similarity']:.1f}%, Vina "
            f"{row['display_docking_affinity']:.2f} kcal/mol, "
            f"MW {row['full_mwt']:.1f}, logP {row['alogp']:.2f}, "
            f"{row['admet_proxy_class']} ADMET-proxy risk.\n"
        )
    report += """
The unmeasured molecules with favorable docking scores still require
independent torsion-tree verification before synthesis. Their scores can be
affected by the chosen PubChem conformer, atom typing and charge assignment.

## Molecular dynamics status

The OpenMM/OpenFF environment was not available in the current session, and
the dependency installation could not complete reliably. Consequently, no
molecular-dynamics trajectories were generated. The prepared receptor
`9S9T`, ligand structures, docked poses and force-field selection do not
replace a completed equilibration and production run.

## ADMET proxy

ADMET triage uses ChEMBL molecular weight, logP, HBA, HBD, polar surface
area, rotatable bonds and QED. It flags violations of oral drug-like ranges;
it is not a validated hERG, CYP, permeability, clearance or toxicity model.
No compound is advanced solely for a favorable ADMET-proxy class.

## Decision

1. Keep ruboxistaurin as the primary repurposing lead.
2. Advance `CHEMBL311543` as the closest high-activity, low-risk analogue.
3. Consider `CHEMBL91959` only as a selectivity-improvement scaffold because
   of its higher molecular weight.
4. Redock the docking-only candidates with flexible torsion trees and
   multiple conformers before any synthesis decision.
"""
    REPORT.write_text(report, encoding="utf-8")
    print(f"Wrote {FIGURE_PNG}")
    print(f"Wrote {FIGURE_PDF}")
    print(f"Wrote {REPORT}")


if __name__ == "__main__":
    main()
