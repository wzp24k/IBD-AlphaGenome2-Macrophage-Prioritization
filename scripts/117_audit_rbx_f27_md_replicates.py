from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DRUG_DIR = ROOT / "results" / "drug_design"
MD_DIR = DRUG_DIR / "rbx_f27_md"
AUDIT_OUTPUT = DRUG_DIR / "RBX_F27_md_replicate_audit.json"


def main() -> None:
    spec = importlib.util.spec_from_file_location(
        "audit109",
        ROOT / "scripts" / "109_audit_prkcb_drug_computations.py",
    )
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    trajectories = [
        module.audit_trajectory("RBX-F27", MD_DIR, "rep1"),
        module.audit_trajectory("RBX-F27", MD_DIR, "rep2"),
    ]
    summaries = [
        json.loads((MD_DIR / f"rep{index}_summary.json").read_text())
        for index in (1, 2)
    ]
    frame = pd.DataFrame(
        [
            {
                "replicate": summary["replicate"],
                "mean_ligand_rmsd_nm": summary[
                    "mean_ligand_heavy_rmsd_nm"
                ],
                "final_ligand_rmsd_nm": summary[
                    "final_ligand_heavy_rmsd_nm"
                ],
                "mean_protein_rmsd_nm": summary[
                    "mean_protein_ca_rmsd_nm"
                ],
                "mean_crystal_contact_fraction": summary[
                    "mean_crystal_contact_fraction"
                ],
            }
            for summary in summaries
        ]
    )
    audit = {
        "trajectories": trajectories,
        "replicate_summary": frame.to_dict(orient="records"),
        "across_replicate": {
            column: {
                "mean": float(frame[column].mean()),
                "min": float(frame[column].min()),
                "max": float(frame[column].max()),
            }
            for column in frame.columns
            if column != "replicate"
        },
        "all_checks_pass": bool(
            all(
                trajectory[
                    "contact_fraction_max_abs_difference_vs_reporter"
                ]
                == 0
                and trajectory[
                    "ligand_rmsd_max_abs_difference_vs_reporter_nm"
                ]
                < 0.001
                and trajectory[
                    "protein_rmsd_max_abs_difference_vs_reporter_nm"
                ]
                < 0.001
                for trajectory in trajectories
            )
        ),
    }
    AUDIT_OUTPUT.write_text(
        json.dumps(audit, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()

