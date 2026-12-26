from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


TABLE_DIR = ROOT / "results" / "tables"
OUTPUT_DIR = TABLE_DIR
SOURCE_WORKBOOK = TABLE_DIR.parent / "IBD_AlphaGenome2_supplementary_tables.xlsx"
GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"
PAGE_SIZE = 250
SUPPORT_THRESHOLD = 0.50
HIGH_CONFIDENCE_THRESHOLD = 0.80

STUDIES = [
    {
        "label": "RA_Ishigaki_2022",
        "study_id": "GCST90132222",
        "disease": "Rheumatoid arthritis",
        "disease_group": "RA",
        "cohort": "Ishigaki 2022 multi-ancestry",
        "validation_scope": "cross_disease",
    },
    {
        "label": "RA_FinnGen_R12",
        "study_id": "FINNGEN_R12_M13_RHEUMA",
        "disease": "Rheumatoid arthritis",
        "disease_group": "RA",
        "cohort": "FinnGen R12",
        "validation_scope": "cross_disease",
    },
    {
        "label": "SLE_Yin_2020",
        "study_id": "GCST011956",
        "disease": "Systemic lupus erythematosus",
        "disease_group": "SLE",
        "cohort": "Yin 2020 East Asian",
        "validation_scope": "cross_disease",
    },
    {
        "label": "CAD_Aragam_2022",
        "study_id": "GCST90132315",
        "disease": "Coronary artery disease",
        "disease_group": "CAD",
        "cohort": "Aragam 2022 multi-ancestry",
        "validation_scope": "cross_disease",
    },
    {
        "label": "IBD_FinnGen_R12_strict",
        "study_id": "FINNGEN_R12_K11_IBD_STRICT",
        "disease": "Inflammatory bowel disease",
        "disease_group": "IBD",
        "cohort": "FinnGen R12 strict IBD",
        "validation_scope": "external_IBD",
    },
]

STUDY_METADATA_QUERY = """
query StudyMetadata($id: String!) {
  study(studyId: $id) {
    id
    traitFromSource
    publicationFirstAuthor
    publicationDate
    publicationJournal
    nSamples
    nCases
    nControls
    discoverySamples {
      ancestry
      sampleSize
    }
  }
}
"""

CREDIBLE_SET_QUERY = """
query CrossDiseaseCredibleSets($studyIds: [String!]!, $page: Pagination) {
  credibleSets(studyIds: $studyIds, page: $page) {
    count
    rows {
      studyLocusId
      studyId
      pValueMantissa
      pValueExponent
      l2GPredictions {
        count
        rows {
          score
          target {
            id
            approvedSymbol
            approvedName
          }
        }
      }
      locus {
        count
        rows {
          posteriorProbability
          is95CredibleSet
          is99CredibleSet
          variant {
            id
            chromosome
            position
            referenceAllele
            alternateAllele
            rsIds
          }
        }
      }
    }
  }
}
"""


def post_graphql(
    session: requests.Session,
    query: str,
    variables: dict,
    *,
    attempts: int = 4,
    timeout: int = 90,
) -> dict:
    last_error: Exception | None = None
    for attempt in range(attempts):
        try:
            response = session.post(
                GRAPHQL_URL,
                json={"query": query, "variables": variables},
                timeout=timeout,
            )
            response.raise_for_status()
            payload = response.json()
            if payload.get("errors"):
                messages = (
                    "; ".join(
                        error.get("message", "") for error in payload["errors"]
                    )
                )
                raise RuntimeError(messages)
            return payload["data"]
        except (requests.RequestException, ValueError, RuntimeError) as error:
            last_error = error
            if attempt + 1 < attempts:
                time.sleep(2**attempt)
    raise RuntimeError(
        f"Open Targets GraphQL request failed after {attempts} attempts: "
        f"{last_error}"
    )


def fetch_study(study: dict) -> tuple[dict, list[dict], list[dict], list[dict]]:
    session = requests.Session()
    session.trust_env = False
    metadata_payload = post_graphql(
        session,
        STUDY_METADATA_QUERY,
        {"id": study["study_id"]},
    )
    metadata = metadata_payload["study"]
    ancestry_rows = metadata.get("discoverySamples") or []
    ancestry_text = "; ".join(
        f'{row.get("ancestry") or "NR"}:{row.get("sampleSize") or "NR"}'
        for row in ancestry_rows
    )

    rows: list[dict] = []
    page_index = 0
    total = None
    while total is None or page_index * PAGE_SIZE < total:
        payload = post_graphql(
            session,
            CREDIBLE_SET_QUERY,
            {
                "studyIds": [study["study_id"]],
                "page": {"index": page_index, "size": PAGE_SIZE},
            },
        )
        result = payload["credibleSets"]
        total = int(result["count"])
        page_rows = result.get("rows") or []
        rows.extend(page_rows)
        if not page_rows:
            break
        page_index += 1

    target_records: list[dict] = []
    variant_records: list[dict] = []
    for locus in rows:
        l2g_rows = (locus.get("l2GPredictions") or {}).get("rows") or []
        top_l2g = max(
            l2g_rows,
            key=lambda row: float(row.get("score") or 0),
            default={},
        )
        top_target = top_l2g.get("target") or {}
        p_value = np.nan
        try:
            p_value = float(locus["pValueMantissa"]) * 10 ** int(
                locus["pValueExponent"]
            )
        except (KeyError, TypeError, ValueError):
            pass
        for l2g in l2g_rows:
            target = l2g.get("target") or {}
            target_records.append(
                {
                    "label": study["label"],
                    "study_id": study["study_id"],
                    "disease": study["disease"],
                    "disease_group": study["disease_group"],
                    "cohort": study["cohort"],
                    "validation_scope": study["validation_scope"],
                    "studyLocusId": locus.get("studyLocusId"),
                    "p_value": p_value,
                    "l2g_score": float(l2g.get("score") or np.nan),
                    "target_id": target.get("id"),
                    "target_symbol": target.get("approvedSymbol"),
                    "target_name": target.get("approvedName"),
                    "is_top_l2g_target": target.get("id")
                    == top_target.get("id"),
                }
            )
        for variant_row in (locus.get("locus") or {}).get("rows") or []:
            variant = variant_row.get("variant") or {}
            for rsid in variant.get("rsIds") or []:
                variant_records.append(
                    {
                        "label": study["label"],
                        "study_id": study["study_id"],
                        "disease": study["disease"],
                        "disease_group": study["disease_group"],
                        "cohort": study["cohort"],
                        "validation_scope": study["validation_scope"],
                        "studyLocusId": locus.get("studyLocusId"),
                        "top_l2g_target_id": top_target.get("id"),
                        "top_l2g_target_symbol": top_target.get("approvedSymbol"),
                        "top_l2g_score": float(top_l2g.get("score") or np.nan),
                        "variant_id": variant.get("id"),
                        "chromosome": variant.get("chromosome"),
                        "position": variant.get("position"),
                        "reference_allele": variant.get("referenceAllele"),
                        "alternate_allele": variant.get("alternateAllele"),
                        "rsid": rsid,
                        "posterior_probability": variant_row.get(
                            "posteriorProbability"
                        ),
                        "is95": bool(variant_row.get("is95CredibleSet")),
                        "is99": bool(variant_row.get("is99CredibleSet")),
                    }
                )

    metadata_record = {
        "label": study["label"],
        "study_id": study["study_id"],
        "disease": study["disease"],
        "disease_group": study["disease_group"],
        "cohort": study["cohort"],
        "validation_scope": study["validation_scope"],
        "trait_from_source": metadata.get("traitFromSource"),
        "publication_first_author": metadata.get("publicationFirstAuthor"),
        "publication_date": metadata.get("publicationDate"),
        "publication_journal": metadata.get("publicationJournal"),
        "n_samples": metadata.get("nSamples"),
        "n_cases": metadata.get("nCases"),
        "n_controls": metadata.get("nControls"),
        "ancestry_samples": ancestry_text,
        "credible_sets": total or 0,
        "l2g_rows": len(target_records),
        "credible_set_variant_rsid_rows": len(variant_records),
    }
    return metadata_record, target_records, variant_records, rows


def enrich_target_group(
    support: pd.DataFrame,
    member_targets: set[str],
    group_name: str,
    study_label: str,
    disease_group: str,
) -> dict:
    frame = support.loc[support["label"].eq(study_label)].copy()
    frame["in_group"] = frame["target_symbol"].isin(member_targets)
    grouped = (
        frame.groupby("in_group")["supported"]
        .agg(["sum", "count"])
        .reindex([True, False])
        .fillna(0)
    )
    a = int(grouped.loc[True, "sum"])
    b = int(grouped.loc[True, "count"] - a)
    c = int(grouped.loc[False, "sum"])
    d = int(grouped.loc[False, "count"] - c)
    odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    return {
        "study_label": study_label,
        "disease_group": disease_group,
        "target_group": group_name,
        "group_supported": a,
        "group_unsupported": b,
        "other_supported": c,
        "other_unsupported": d,
        "odds_ratio": float(odds_ratio) if np.isfinite(odds_ratio) else np.inf,
        "fisher_p": float(p_value),
    }


def expected_rsids(value: object) -> set[str]:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return set()
    return {
        item.strip()
        for item in str(value).replace(";", ",").split(",")
        if item.strip() and item.strip().lower() != "nan"
    }


def main() -> None:
    all_pairs = pd.read_csv(TABLE_DIR / "all_variant_l2g_pairs.csv")
    top = pd.read_csv(TABLE_DIR / "top10_clinical_translation_annotation.csv")
    candidates = pd.read_csv(
        TABLE_DIR / "ranked_variant_gene_candidates_final.csv"
    )
    top10_targets = set(top["target"])
    target_metadata = (
        all_pairs.groupby("target_symbol", as_index=False)
        .agg(
            active_disease_multicohort_supported=(
                "active_disease_multicohort_supported",
                "max",
            ),
            ibd_target_credible_sets=("studyLocusId", "nunique"),
            ibd_target_max_l2g=("l2g_score", "max"),
        )
        .sort_values("target_symbol")
    )
    target_metadata["active_disease_multicohort_supported"] = (
        target_metadata["active_disease_multicohort_supported"]
        .astype(str)
        .str.lower()
        .eq("true")
    )
    macrophage_targets = set(
        target_metadata.loc[
            target_metadata["active_disease_multicohort_supported"],
            "target_symbol",
        ]
    )
    top10_rows = candidates[
        candidates["canonical_variant"].isin(set(top["variant"]))
        & candidates["l2g_target_symbol"].isin(top10_targets)
    ].copy()
    top10_rows = top10_rows.drop_duplicates(
        ["canonical_variant", "l2g_target_symbol"]
    )
    top10_variant_map = []
    for _, row in top10_rows.iterrows():
        for rsid in expected_rsids(row.get("rsIds")):
            top10_variant_map.append(
                {
                    "target_symbol": row["l2g_target_symbol"],
                    "canonical_variant": row["canonical_variant"],
                    "rsid": rsid,
                }
            )
    top10_variant_map = pd.DataFrame(top10_variant_map).drop_duplicates()

    metadata_records: list[dict] = []
    all_target_records: list[dict] = []
    all_variant_records: list[dict] = []
    with ThreadPoolExecutor(max_workers=len(STUDIES)) as executor:
        results = list(executor.map(fetch_study, STUDIES))
    for metadata, targets, variants, _ in results:
        metadata_records.append(metadata)
        all_target_records.extend(targets)
        all_variant_records.extend(variants)

    metadata = pd.DataFrame(metadata_records)
    target_records = pd.DataFrame(all_target_records)
    variant_records = pd.DataFrame(all_variant_records)
    metadata.to_csv(
        OUTPUT_DIR / "cross_disease_study_metadata.csv",
        index=False,
    )
    target_records.to_csv(
        OUTPUT_DIR / "cross_disease_credible_set_targets.csv",
        index=False,
    )
    variant_records.to_csv(
        OUTPUT_DIR / "cross_disease_credible_set_variants.csv",
        index=False,
    )

    support_rows = []
    for study in STUDIES:
        study_targets = target_records.loc[
            target_records["label"].eq(study["label"])
        ]
        for target in target_metadata["target_symbol"]:
            target_rows = study_targets.loc[
                study_targets["target_symbol"].eq(target)
            ]
            supported_loci = target_rows.loc[
                target_rows["l2g_score"].ge(SUPPORT_THRESHOLD),
                "studyLocusId",
            ].nunique()
            support_rows.append(
                {
                    **study,
                    "target_symbol": target,
                    "max_l2g_score": (
                        target_rows["l2g_score"].max()
                        if not target_rows.empty
                        else np.nan
                    ),
                    "supported_credible_sets": int(supported_loci),
                    "supported": bool(supported_loci > 0),
                    "high_confidence": bool(
                        not target_rows.empty
                        and target_rows["l2g_score"].max()
                        >= HIGH_CONFIDENCE_THRESHOLD
                    ),
                }
            )
    support = pd.DataFrame(support_rows).merge(
        target_metadata,
        on="target_symbol",
        how="left",
    )
    support.to_csv(
        OUTPUT_DIR / "cross_disease_ibd_target_support.csv",
        index=False,
    )

    top10_support = (
        support.loc[support["target_symbol"].isin(top10_targets)]
        .merge(
            top[["priority_rank", "target"]].rename(
                columns={"target": "target_symbol"}
            ),
            on="target_symbol",
            how="left",
        )
        .sort_values(["priority_rank", "label"])
    )
    top10_support.to_csv(
        OUTPUT_DIR / "cross_disease_top10_support.csv",
        index=False,
    )

    enrichment_rows = []
    for study in STUDIES:
        enrichment_rows.append(
            enrich_target_group(
                support,
                top10_targets,
                "Top 10 IBD macrophage targets",
                study["label"],
                study["disease_group"],
            )
        )
        enrichment_rows.append(
            enrich_target_group(
                support,
                macrophage_targets,
                "Active-disease macrophage-state positive targets",
                study["label"],
                study["disease_group"],
            )
        )
    enrichment = pd.DataFrame(enrichment_rows)
    enrichment["fdr_bh"] = multipletests(
        enrichment["fisher_p"],
        method="fdr_bh",
    )[1]
    enrichment.to_csv(
        OUTPUT_DIR / "cross_disease_target_enrichment.csv",
        index=False,
    )

    overlap = top10_variant_map.merge(
        variant_records.loc[variant_records["is99"]],
        on="rsid",
        how="inner",
    )
    overlap.to_csv(
        OUTPUT_DIR / "cross_disease_top10_exact_variant_overlap.csv",
        index=False,
    )

    ra_support = (
        support.loc[
            support["disease_group"].eq("RA")
            & support["validation_scope"].eq("cross_disease")
        ]
        .groupby("target_symbol")["supported"]
        .agg(["sum", "count"])
        .reset_index()
    )
    ra_replicated_targets = set(
        ra_support.loc[ra_support["sum"].eq(2), "target_symbol"]
    )
    disease_counts = (
        support.loc[support["validation_scope"].eq("cross_disease")]
        .groupby(["target_symbol", "disease_group"])["supported"]
        .max()
        .groupby("target_symbol")
        .sum()
    )
    target_metadata["ra_both_cohorts"] = target_metadata[
        "target_symbol"
    ].isin(ra_replicated_targets)
    target_metadata["cross_disease_groups_supported"] = target_metadata[
        "target_symbol"
    ].map(disease_counts).fillna(0).astype(int)
    target_metadata["shared_macrophage_disease_support"] = target_metadata[
        "cross_disease_groups_supported"
    ].ge(2)
    target_metadata.to_csv(
        OUTPUT_DIR / "cross_disease_target_validation_metadata.csv",
        index=False,
    )

    summary = {
        "generated": datetime.now().astimezone().isoformat(),
        "studies": metadata.to_dict(orient="records"),
        "ibd_targets_tested": int(len(target_metadata)),
        "active_disease_macrophage_targets": int(len(macrophage_targets)),
        "top10_targets": sorted(top10_targets),
        "l2g_support_threshold": SUPPORT_THRESHOLD,
        "high_confidence_threshold": HIGH_CONFIDENCE_THRESHOLD,
        "top10_supported_counts": {
            study["label"]: int(
                top10_support.loc[
                    top10_support["label"].eq(study["label"]), "supported"
                ].sum()
            )
            for study in STUDIES
        },
        "top10_exact_variant_overlaps_by_study": {
            study["label"]: int(
                overlap.loc[overlap["label"].eq(study["label"])]
                .drop_duplicates(
                    ["target_symbol", "canonical_variant", "studyLocusId"]
                )
                .shape[0]
            )
            for study in STUDIES
        },
        "ra_both_cohorts_targets": int(len(ra_replicated_targets)),
        "shared_macrophage_disease_targets": int(
            target_metadata["shared_macrophage_disease_support"].sum()
        ),
        "top10_enrichment": enrichment.loc[
            enrichment["target_group"].eq(
                "Top 10 IBD macrophage targets"
            )
        ].to_dict(orient="records"),
        "macrophage_state_enrichment": enrichment.loc[
            enrichment["target_group"].eq(
                "Active-disease macrophage-state positive targets"
            )
        ].to_dict(orient="records"),
    }
    (OUTPUT_DIR / "cross_disease_validation_summary.json").write_text(
        json.dumps(summary, indent=2),
        encoding="utf-8",
    )
    with pd.ExcelWriter(
        SOURCE_WORKBOOK,
        mode="a",
        engine="openpyxl",
        if_sheet_exists="replace",
    ) as writer:
        metadata.to_excel(
            writer,
            sheet_name="Cross_disease_study_metadata",
            index=False,
        )
        support.to_excel(
            writer,
            sheet_name="Cross_disease_target_support",
            index=False,
        )
        top10_support.to_excel(
            writer,
            sheet_name="Cross_disease_top10_support",
            index=False,
        )
        enrichment.to_excel(
            writer,
            sheet_name="Cross_disease_enrichment",
            index=False,
        )
        overlap.to_excel(
            writer,
            sheet_name="Cross_disease_exact_overlap",
            index=False,
        )
        target_metadata.to_excel(
            writer,
            sheet_name="Cross_disease_target_metadata",
            index=False,
        )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
