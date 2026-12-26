from __future__ import annotations

import concurrent.futures
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DRUG_DIR = ROOT / "results" / "drug_design"
DRUG_DIR.mkdir(parents=True, exist_ok=True)
CHEMBL_URL = "https://www.ebi.ac.uk/chembl/api/data"
MAX_WORKERS = 8
SIMILARITY_THRESHOLD = 50
RUBOXISTAURIN_SMILES = (
    "CN(C)C[C@@H]1CCn2cc(c3ccccc32)C2=C(C(=O)NC2=O)"
    "c2cn(c3ccccc23)CCO1"
)
TARGETS = {
    "CHEMBL3045": "PRKCB",
    "CHEMBL299": "PRKCA",
    "CHEMBL2213": "PRKCA_ALT",
    "CHEMBL2938": "PRKCG",
    "CHEMBL2996": "PRKCD",
    "CHEMBL3582": "PRKCE",
    "CHEMBL3438": "PRKCZ",
    "CHEMBL2598": "PRKCI",
    "CHEMBL3920": "PRKCQ",
}
EXCLUDE_ASSAY_TERMS = (
    "cell growth",
    "cell viability",
    "cytotox",
    "resistant human",
    "cell line",
)
ENZYME_TERMS = (
    "kinase",
    "protein kinase c",
    "inhibition",
    "inhibitor",
    "phosphoryl",
)
BINDING_TERMS = ("binding", "kinobead")


def assay_basis(description: str) -> str:
    text = description.lower()
    if any(term in text for term in BINDING_TERMS):
        return "binding"
    if any(term in text for term in ENZYME_TERMS):
        return "enzyme"
    return "other"


def get_json(
    session: requests.Session,
    url: str,
    params: dict | None = None,
    *,
    attempts: int = 4,
    timeout: int = 90,
) -> dict:
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            response = session.get(url, params=params, timeout=timeout)
            response.raise_for_status()
            return response.json()
        except (requests.RequestException, ValueError) as error:
            last_error = error
            if attempt + 1 < attempts:
                time.sleep(2**attempt)
    raise RuntimeError(f"Request failed: {last_error}")


def fetch_activities(item: tuple[str, str]) -> tuple[str, list[dict]]:
    label, molecule_id = item
    session = requests.Session()
    session.trust_env = False
    payload = get_json(
        session,
        f"{CHEMBL_URL}/activity.json",
        {
            "molecule_chembl_id": molecule_id,
            "target_chembl_id__in": ",".join(TARGETS),
            "standard_type__in": "IC50,Ki,Kd",
            "limit": 1000,
        },
        timeout=120,
    )
    rows = []
    for row in payload.get("activities") or []:
        row["analog_label"] = label
        rows.append(row)
    return molecule_id, rows


def main() -> None:
    session = requests.Session()
    session.trust_env = False
    similarity_url = (
        f"{CHEMBL_URL}/similarity/"
        f"{requests.utils.quote(RUBOXISTAURIN_SMILES, safe='')}/"
        f"{SIMILARITY_THRESHOLD}.json"
    )
    similarity = get_json(session, similarity_url, {"limit": 1000}, timeout=120)
    raw_molecules = similarity.get("molecules") or []

    molecule_rows = []
    for molecule in raw_molecules:
        properties = molecule.get("molecule_properties") or {}
        structure = molecule.get("molecule_structures") or {}
        hierarchy = molecule.get("molecule_hierarchy") or {}
        molecule_rows.append(
            {
                "molecule_chembl_id": molecule.get("molecule_chembl_id"),
                "active_chembl_id": hierarchy.get("active_chembl_id"),
                "parent_chembl_id": hierarchy.get("parent_chembl_id"),
                "pref_name": molecule.get("pref_name"),
                "max_phase": molecule.get("max_phase"),
                "oral": molecule.get("oral"),
                "similarity": molecule.get("similarity"),
                "canonical_smiles": structure.get("canonical_smiles"),
                "molfile": structure.get("molfile"),
                "alogp": properties.get("alogp"),
                "aromatic_rings": properties.get("aromatic_rings"),
                "full_molformula": properties.get("full_molformula"),
                "full_mwt": properties.get("full_mwt"),
                "hba": properties.get("hba"),
                "hbd": properties.get("hbd"),
                "psa": properties.get("psa"),
                "qed_weighted": properties.get("qed_weighted"),
                "rtb": properties.get("rtb"),
                "ro5_violations": properties.get("num_ro5_violations"),
            }
        )
    library = pd.DataFrame(molecule_rows)
    library["similarity"] = pd.to_numeric(
        library["similarity"], errors="coerce"
    )
    library["is_active_molecule"] = (
        library["molecule_chembl_id"] == library["active_chembl_id"]
    )
    parent_library = (
        library.sort_values(
            ["is_active_molecule", "similarity"],
            ascending=[False, False],
        )
        .drop_duplicates("active_chembl_id")
        .reset_index(drop=True)
    )
    parent_library.to_csv(
        DRUG_DIR / "ruboxistaurin_chembl_analog_library.csv",
        index=False,
    )

    active_ids = parent_library["active_chembl_id"].dropna().unique().tolist()
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        activity_results = list(
            executor.map(
                fetch_activities,
                [(molecule_id, molecule_id) for molecule_id in active_ids],
            )
        )
    activity_rows = []
    for _, rows in activity_results:
        activity_rows.extend(rows)
    activity = pd.DataFrame(activity_rows)
    activity["pchembl_value"] = pd.to_numeric(
        activity.get("pchembl_value"), errors="coerce"
    )
    activity["target_symbol"] = activity["target_chembl_id"].map(TARGETS)
    activity["assay_description"] = activity["assay_description"].fillna("")
    activity["assay_basis"] = activity["assay_description"].map(assay_basis)
    activity["is_cell_phenotype"] = activity["assay_description"].str.lower().apply(
        lambda value: any(term in value for term in EXCLUDE_ASSAY_TERMS)
    )
    activity.to_csv(
        DRUG_DIR / "ruboxistaurin_analog_pkc_activities.csv",
        index=False,
    )

    usable = activity[
        activity["pchembl_value"].notna()
        & activity["target_symbol"].notna()
        & ~activity["is_cell_phenotype"]
    ].copy()
    per_target = (
        usable.groupby(["analog_label", "target_symbol"])
        .agg(
            max_pchembl=("pchembl_value", "max"),
            median_pchembl=("pchembl_value", "median"),
            records=("pchembl_value", "count"),
        )
        .reset_index()
    )
    beta = per_target[per_target["target_symbol"].eq("PRKCB")].set_index(
        "analog_label"
    )
    other = per_target[~per_target["target_symbol"].eq("PRKCB")].copy()
    other_best = (
        other.sort_values("max_pchembl", ascending=False)
        .groupby("analog_label")
        .first()
    )
    matched_rows = []
    for (molecule_id, document_id, basis), group in usable.groupby(
        ["analog_label", "document_chembl_id", "assay_basis"]
    ):
        beta_group = group[group["target_symbol"].eq("PRKCB")]
        if beta_group.empty:
            continue
        beta_pchembl = float(beta_group["pchembl_value"].median())
        for target, target_group in group[
            ~group["target_symbol"].eq("PRKCB")
        ].groupby("target_symbol"):
            other_pchembl = float(target_group["pchembl_value"].median())
            matched_rows.append(
                {
                    "active_chembl_id": molecule_id,
                    "document_chembl_id": document_id,
                    "assay_basis": basis,
                    "off_target": target,
                    "prkcb_median_pchembl": beta_pchembl,
                    "off_target_median_pchembl": other_pchembl,
                    "selectivity_fold": 10
                    ** (beta_pchembl - other_pchembl),
                }
            )
    matched = pd.DataFrame(matched_rows)
    if not matched.empty:
        matched.to_csv(
            DRUG_DIR / "ruboxistaurin_analog_matched_selectivity.csv",
            index=False,
        )
        matched_enzyme = matched[matched["assay_basis"].eq("enzyme")]
        matched_for_summary = (
            matched_enzyme if not matched_enzyme.empty else matched
        )
        matched_summary = (
            matched_for_summary.groupby("active_chembl_id")
            .agg(
                matched_document_count=("document_chembl_id", "nunique"),
                minimum_matched_selectivity_fold=(
                    "selectivity_fold",
                    "min",
                ),
                median_matched_selectivity_fold=(
                    "selectivity_fold",
                    "median",
                ),
            )
            .reset_index()
        )
    else:
        matched_summary = pd.DataFrame()

    annotations = []
    for _, molecule in parent_library.iterrows():
        molecule_id = molecule["active_chembl_id"]
        beta_row = beta.loc[molecule_id] if molecule_id in beta.index else None
        other_row = (
            other_best.loc[molecule_id]
            if molecule_id in other_best.index
            else None
        )
        annotations.append(
            {
                "active_chembl_id": molecule_id,
                "pref_name": molecule["pref_name"],
                "similarity": molecule["similarity"],
                "max_phase": molecule["max_phase"],
                "prkcb_max_pchembl": (
                    float(beta_row["max_pchembl"])
                    if beta_row is not None
                    else np.nan
                ),
                "prkcb_records": (
                    int(beta_row["records"])
                    if beta_row is not None
                    else 0
                ),
                "most_active_other_pkc": (
                    other_row["target_symbol"]
                    if other_row is not None
                    else None
                ),
                "other_pkc_max_pchembl": (
                    float(other_row["max_pchembl"])
                    if other_row is not None
                    else np.nan
                ),
                "maximum_fold_vs_other_pkc": (
                    10
                    ** (
                        float(beta_row["max_pchembl"])
                        - float(other_row["max_pchembl"])
                    )
                    if beta_row is not None and other_row is not None
                    else np.nan
                ),
            }
        )
    annotation_table = pd.DataFrame(annotations).merge(
        parent_library[
            [
                "active_chembl_id",
                "canonical_smiles",
                "alogp",
                "full_mwt",
                "hba",
                "hbd",
                "psa",
                "qed_weighted",
                "rtb",
                "ro5_violations",
            ]
        ],
        on="active_chembl_id",
        how="left",
    )
    if not matched_summary.empty:
        annotation_table = annotation_table.merge(
            matched_summary,
            on="active_chembl_id",
            how="left",
        )
    annotation_table = annotation_table.sort_values(
        ["prkcb_max_pchembl", "similarity"],
        ascending=False,
        na_position="last",
    )
    annotation_table.to_csv(
        DRUG_DIR / "ruboxistaurin_chembl_analog_priorities.csv",
        index=False,
    )

    audit = {
        "similarity_threshold": SIMILARITY_THRESHOLD,
        "raw_similar_molecules": len(library),
        "unique_parent_molecules": len(parent_library),
        "parent_molecules_with_pkc_activity": int(
            usable["analog_label"].nunique()
        ),
        "parents_with_prkcb_activity": int(len(beta)),
        "all_checks_pass": bool(
            len(library) >= 20
            and len(parent_library) >= 10
            and len(beta) >= 1
        ),
    }
    (DRUG_DIR / "ruboxistaurin_analog_library_audit.json").write_text(
        json.dumps(audit, indent=2),
        encoding="utf-8",
    )
    print(annotation_table.head(40).to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
