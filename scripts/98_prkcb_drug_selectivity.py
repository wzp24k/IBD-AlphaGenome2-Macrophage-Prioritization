from __future__ import annotations

import concurrent.futures
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


TABLE_DIR = ROOT / "results" / "tables"
DRUG_DIR = ROOT / "results" / "drug_design"
DRUG_DIR.mkdir(parents=True, exist_ok=True)
CHEMBL_URL = "https://www.ebi.ac.uk/chembl/api/data"
RCSB_SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTRY_URL = "https://data.rcsb.org/rest/v1/core/entry"
MAX_WORKERS = 8

MOLECULES = {
    "Ruboxistaurin": "CHEMBL91829",
    "Enzastaurin": "CHEMBL300138",
    "Sotrastaurin": "CHEMBL565612",
    "Midostaurin": "CHEMBL608533",
    "GSK-690693": "CHEMBL494089",
    "UCN-01": "CHEMBL574737",
    "CEP-2563": "CHEMBL6069183",
}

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


def request_json_get(
    session: requests.Session,
    url: str,
    params: dict | None = None,
    *,
    timeout: int = 90,
    attempts: int = 4,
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
    raise RuntimeError(f"Request failed after {attempts} attempts: {last_error}")


def request_json_post(
    session: requests.Session,
    url: str,
    payload: dict,
    *,
    timeout: int = 90,
    attempts: int = 4,
) -> dict:
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            response = session.post(url, json=payload, timeout=timeout)
            response.raise_for_status()
            return response.json()
        except (requests.RequestException, ValueError) as error:
            last_error = error
            if attempt + 1 < attempts:
                time.sleep(2**attempt)
    raise RuntimeError(f"Request failed after {attempts} attempts: {last_error}")


def fetch_molecule(item: tuple[str, str]) -> dict:
    drug, molecule_id = item
    session = requests.Session()
    session.trust_env = False
    payload = request_json_get(
        session,
        f"{CHEMBL_URL}/molecule/{molecule_id}.json",
    )
    structure = payload.get("molecule_structures") or {}
    return {
        "drug": drug,
        "molecule_chembl_id": molecule_id,
        "pref_name": payload.get("pref_name"),
        "max_phase": payload.get("max_phase"),
        "first_approval": payload.get("first_approval"),
        "molecule_type": payload.get("molecule_type"),
        "canonical_smiles": structure.get("canonical_smiles"),
    }


def fetch_activities(item: tuple[str, str]) -> tuple[str, list[dict]]:
    drug, molecule_id = item
    session = requests.Session()
    session.trust_env = False
    payload = request_json_get(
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
    records = []
    for activity in payload.get("activities") or []:
        activity["drug"] = drug
        activity["target_symbol"] = TARGETS.get(
            activity.get("target_chembl_id")
        )
        records.append(activity)
    return drug, records


def assay_basis(description: str) -> str:
    text = description.lower()
    if any(term in text for term in BINDING_TERMS):
        return "binding"
    if any(term in text for term in ENZYME_TERMS):
        return "enzyme"
    return "other"


def fetch_prkcb_structure(entry_id: str) -> dict:
    session = requests.Session()
    session.trust_env = False
    payload = request_json_get(session, f"{RCSB_ENTRY_URL}/{entry_id}")
    cell = payload.get("rcsb_entry_info") or {}
    return {
        "entry_id": entry_id,
        "title": payload.get("struct", {}).get("title"),
        "resolution_angstrom": cell.get("resolution_combined", [np.nan])[0],
        "experimental_method": "; ".join(
            cell.get("experimental_methods") or []
        ),
        "polymer_entity_count": cell.get("polymer_entity_count"),
        "nonpolymer_entity_count": cell.get("nonpolymer_entity_count"),
        "deposited_date": payload.get("rcsb_accession_info", {}).get(
            "deposit_date"
        ),
        "release_date": payload.get("rcsb_accession_info", {}).get(
            "initial_release_date"
        ),
    }


def main() -> None:
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        molecules = list(executor.map(fetch_molecule, MOLECULES.items()))
        activity_results = list(
            executor.map(fetch_activities, MOLECULES.items())
        )

    molecule_table = pd.DataFrame(molecules)
    molecule_table.to_csv(DRUG_DIR / "prkcb_candidate_molecules.csv", index=False)

    activity_rows = []
    for _, rows in activity_results:
        activity_rows.extend(rows)
    activity_table = pd.DataFrame(activity_rows)
    activity_table["pchembl_value"] = pd.to_numeric(
        activity_table["pchembl_value"], errors="coerce"
    )
    activity_table["standard_value_nm"] = pd.to_numeric(
        activity_table["standard_value"], errors="coerce"
    )
    activity_table["assay_description"] = activity_table[
        "assay_description"
    ].fillna("")
    activity_table["assay_basis"] = activity_table[
        "assay_description"
    ].map(assay_basis)
    activity_table["is_cell_phenotype"] = activity_table[
        "assay_description"
    ].str.lower().apply(
        lambda value: any(term in value for term in EXCLUDE_ASSAY_TERMS)
    )
    activity_table.to_csv(
        DRUG_DIR / "prkcb_candidate_raw_activities.csv",
        index=False,
    )

    usable = activity_table[
        activity_table["pchembl_value"].notna()
        & ~activity_table["is_cell_phenotype"]
        & activity_table["target_symbol"].notna()
    ].copy()
    target_summary = (
        usable.groupby(["drug", "target_symbol", "assay_basis"])
        .agg(
            max_pchembl=("pchembl_value", "max"),
            median_pchembl=("pchembl_value", "median"),
            min_pchembl=("pchembl_value", "min"),
            records=("pchembl_value", "count"),
            documents=("document_chembl_id", "nunique"),
        )
        .reset_index()
    )
    target_summary.to_csv(
        DRUG_DIR / "prkcb_candidate_target_activity.csv",
        index=False,
    )

    matched_rows = []
    for (drug, document_id, basis), group in usable.groupby(
        ["drug", "document_chembl_id", "assay_basis"]
    ):
        beta = group[group["target_symbol"].eq("PRKCB")]
        if beta.empty:
            continue
        beta_pchembl = float(beta["pchembl_value"].median())
        off_target = group[
            ~group["target_symbol"].eq("PRKCB")
            & group["pchembl_value"].notna()
        ]
        for target, target_group in off_target.groupby("target_symbol"):
            other_pchembl = float(target_group["pchembl_value"].median())
            matched_rows.append(
                {
                    "drug": drug,
                    "document_chembl_id": document_id,
                    "assay_basis": basis,
                    "off_target": target,
                    "prkcb_median_pchembl": beta_pchembl,
                    "off_target_median_pchembl": other_pchembl,
                    "selectivity_fold": 10
                    ** (beta_pchembl - other_pchembl),
                    "prkcb_records": len(beta),
                    "off_target_records": len(target_group),
                }
            )
    matched = pd.DataFrame(matched_rows)
    matched.to_csv(
        DRUG_DIR / "prkcb_candidate_matched_selectivity.csv",
        index=False,
    )

    summary_rows = []
    for drug in MOLECULES:
        molecule_row = molecule_table[molecule_table["drug"].eq(drug)].iloc[0]
        drug_matched = matched[matched["drug"].eq(drug)]
        enzyme_matched = drug_matched[
            drug_matched["assay_basis"].eq("enzyme")
        ]
        beta_enzyme = target_summary[
            target_summary["drug"].eq(drug)
            & target_summary["target_symbol"].eq("PRKCB")
            & target_summary["assay_basis"].eq("enzyme")
        ]
        enzyme_matched_pool = (
            enzyme_matched if not enzyme_matched.empty else drug_matched
        )
        worst_target = None
        worst_pchembl = np.nan
        if not enzyme_matched_pool.empty:
            row = enzyme_matched_pool.sort_values(
                "selectivity_fold"
            ).iloc[0]
            worst_target = row["off_target"]
            worst_pchembl = float(row["off_target_median_pchembl"])
        summary_rows.append(
            {
                "drug": drug,
                "molecule_chembl_id": molecule_row["molecule_chembl_id"],
                "max_phase": molecule_row["max_phase"],
                "prkcb_enzyme_max_pchembl": (
                    float(beta_enzyme["max_pchembl"].max())
                    if not beta_enzyme.empty
                    else np.nan
                ),
                "matched_documents": int(
                    enzyme_matched_pool["document_chembl_id"].nunique()
                )
                if not enzyme_matched_pool.empty
                else 0,
                "worst_off_target": worst_target,
                "worst_off_target_pchembl": worst_pchembl,
                "minimum_matched_selectivity_fold": (
                    float(enzyme_matched_pool["selectivity_fold"].min())
                    if not enzyme_matched_pool.empty
                    else np.nan
                ),
                "median_matched_selectivity_fold": (
                    float(enzyme_matched_pool["selectivity_fold"].median())
                    if not enzyme_matched_pool.empty
                    else np.nan
                ),
            }
        )
    summary = pd.DataFrame(summary_rows).sort_values(
        ["matched_documents", "prkcb_enzyme_max_pchembl"],
        ascending=False,
        na_position="last",
    )
    summary.to_csv(
        DRUG_DIR / "prkcb_candidate_selectivity_summary.csv",
        index=False,
    )

    rcsb_payload = {
        "query": {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_entity_source_organism.rcsb_gene_name.value",
                "operator": "exact_match",
                "value": "PRKCB",
            },
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": 50},
            "results_verbosity": "compact",
        },
    }
    session = requests.Session()
    session.trust_env = False
    search = request_json_post(session, RCSB_SEARCH_URL, rcsb_payload)
    entry_ids = search.get("result_set") or []
    with concurrent.futures.ThreadPoolExecutor(
        max_workers=MAX_WORKERS
    ) as executor:
        structures = list(executor.map(fetch_prkcb_structure, entry_ids))
    structure_table = pd.DataFrame(structures).sort_values(
        "resolution_angstrom", na_position="last"
    )
    structure_table.to_csv(
        DRUG_DIR / "prkcb_rcsb_structures.csv", index=False
    )

    lead_rows = summary[
        summary["drug"].isin(["Ruboxistaurin", "Enzastaurin", "Sotrastaurin"])
    ]
    audit = {
        "molecules": len(molecule_table),
        "raw_activity_rows": len(activity_table),
        "usable_activity_rows": len(usable),
        "matched_selectivity_pairs": len(matched),
        "all_lead_molecules_have_prkcb_data": bool(
            lead_rows["prkcb_enzyme_max_pchembl"].notna().all()
        ),
        "structure_count": len(structure_table),
        "best_structure": (
            structure_table.iloc[0]["entry_id"]
            if not structure_table.empty
            else None
        ),
        "all_checks_pass": bool(
            len(summary) == len(MOLECULES)
            and len(structure_table) > 0
            and lead_rows["prkcb_enzyme_max_pchembl"].notna().all()
        ),
    }
    (DRUG_DIR / "prkcb_drug_selectivity_audit.json").write_text(
        json.dumps(audit, indent=2),
        encoding="utf-8",
    )
    print("SELECTIVITY SUMMARY")
    print(summary.to_string(index=False))
    print("\nSTRUCTURES")
    print(structure_table.to_string(index=False))
    print("\nAUDIT")
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
