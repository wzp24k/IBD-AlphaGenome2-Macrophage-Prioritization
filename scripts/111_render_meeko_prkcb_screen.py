from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
RANKING = DRUG_DIR / "ruboxistaurin_analog_meeko_integrated_ranking.csv"
FIGURE_PNG = DRUG_DIR / "ruboxistaurin_analog_screen.png"
FIGURE_PDF = DRUG_DIR / "ruboxistaurin_analog_screen.pdf"


def main() -> None:
    table = pd.read_csv(RANKING)
    measured = table["prkcb_max_pchembl"].notna()
    measured_table = table.loc[measured].copy()
    virtual = table.loc[~measured].copy()
    rubox_affinity = float(
        measured_table.loc[
            measured_table["active_chembl_id"].eq("CHEMBL91829"),
            "vina_meeko_affinity_kcal_mol",
        ].iloc[0]
    )

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ax = axes[0]
    selectivity = np.log10(
        measured_table["minimum_matched_selectivity_fold"].fillna(1)
    )
    scatter = ax.scatter(
        measured_table["vina_meeko_affinity_kcal_mol"],
        measured_table["prkcb_max_pchembl"],
        c=selectivity,
        s=40 + 90 * measured_table["qed_weighted"].fillna(0),
        cmap="viridis",
        alpha=0.82,
        edgecolor="white",
        linewidth=0.5,
    )
    for molecule_id, label, offset in [
        ("CHEMBL91829", "Ruboxistaurin", (-84, -32)),
        ("CHEMBL311543", "N-demethyl", (-22, -28)),
        ("CHEMBL91959", "Piperazine", (5, 8)),
        ("CHEMBL292495", "Diol", (-20, 10)),
    ]:
        row = measured_table.loc[
            measured_table["active_chembl_id"].eq(molecule_id)
        ].iloc[0]
        ax.annotate(
            label,
            (
                row["vina_meeko_affinity_kcal_mol"],
                row["prkcb_max_pchembl"],
            ),
            xytext=offset,
            textcoords="offset points",
            fontsize=7,
            arrowprops={"arrowstyle": "-", "color": "#555555", "lw": 0.6},
        )
    ax.axvline(
        rubox_affinity,
        color="#9b2226",
        linestyle="--",
        linewidth=1,
    )
    ax.set_xlabel("Meeko/Vina affinity (kcal/mol)")
    ax.set_ylabel("PRKCB pChEMBL")
    ax.set_title("Measured PRKCB analogs", loc="left", fontweight="bold")
    colorbar = fig.colorbar(scatter, ax=ax, fraction=0.04, pad=0.02)
    colorbar.set_label("log10 minimum selectivity")

    ax = axes[1]
    top_virtual = virtual.sort_values(
        "docking_only_score", ascending=False
    ).head(12)
    colors = top_virtual["admet_proxy_class"].map(
        {
            "low": "#2a9d8f",
            "moderate": "#e9c46a",
            "elevated": "#e76f51",
        }
    )
    ax.barh(
        top_virtual["active_chembl_id"],
        top_virtual["vina_meeko_affinity_kcal_mol"],
        color=colors,
    )
    ax.axvline(
        rubox_affinity,
        color="#9b2226",
        linestyle="--",
        linewidth=1,
    )
    ax.invert_yaxis()
    ax.set_xlabel("Meeko/Vina affinity (kcal/mol)")
    ax.set_title(
        "Unmeasured docking opportunities",
        loc="left",
        fontweight="bold",
    )

    ax = axes[2]
    classes = table["admet_proxy_class"].map(
        {
            "low": "#2a9d8f",
            "moderate": "#e9c46a",
            "elevated": "#e76f51",
        }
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
    rubox = table.loc[
        table["active_chembl_id"].eq("CHEMBL91829")
    ].iloc[0]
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
        "Wild-type PRKCB: Meeko/Vina docking and developability triage",
        fontsize=12,
        y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(FIGURE_PNG, dpi=300)
    fig.savefig(FIGURE_PDF)
    plt.close(fig)
    print(FIGURE_PNG)
    print(FIGURE_PDF)


if __name__ == "__main__":
    main()

