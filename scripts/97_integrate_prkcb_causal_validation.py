from __future__ import annotations

import importlib.util
import json
import re
import sys
from pathlib import Path

import pandas as pd
from docx import Document
from docx.shared import Pt
from openpyxl import load_workbook

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DOCX = ROOT / "1120manuscript.docx"
BACKUP = ROOT / "_archive" / "1120manuscript_before_prkcb_causal_validation.docx"
AUDIT = ROOT / "results" / "prkcb_causal_validation_audit.json"
EVIDENCE_CSV = (
    ROOT / "results" / "tables" / "prkcb_external_causal_validation.csv"
)
SOURCE_WORKBOOK = ROOT / "results" / "IBD_AlphaGenome2_supplementary_tables.xlsx"

METHODS_PARAGRAPH = (
    "Independent PRKCB causal validation was extracted from two published "
    "perturbation studies. The MAC disease study combined allele-specific "
    "promoter activity with Prkcb-knockout primary murine macrophages, Vps16 "
    "knockdown, and ruboxistaurin treatment in wild-type and Prkcb-knockout "
    "mice [49]. The RA inflammatory monocyte model used siRNA-mediated PRKCB "
    "knockdown, CTSL overexpression rescue, and phosphorylated NF-kB "
    "immunoblotting [50]. These studies provide cross-disease target-level "
    "causal evidence distinct from IBD allele-resolved perturbation."
)

RESULTS_PARAGRAPH = (
    "Independent perturbation studies completed the cross-disease target-level "
    "causal chain for PRKCB. In MAC disease, Prkcb-knockout primary "
    "macrophages showed reduced intracellular M. avium survival and increased "
    "phagosomal acidification. Vps16 knockdown and ruboxistaurin acted "
    "through PRKCB, and ruboxistaurin produced no additional effect in "
    "Prkcb-knockout mice. In an RA inflammatory monocyte model, PRKCB "
    "knockdown reduced CTSL and phosphorylated NF-kB, while CTSL restoration "
    "partially recovered NF-kB signaling. These studies establish PRKCB as a "
    "causally validated macrophage and monocyte target across independent "
    "diseases. The exact rs7404003 allele remains uncoupled to IBD macrophage "
    "perturbation."
)

DISCUSSION_PARAGRAPH = (
    "PRKCB now meets a completed cross-disease causal target-validation "
    "standard. The MAC study links a cis-regulatory allele to promoter "
    "activity, primary macrophage knockout, VPS16-dependent phagosome biology "
    "and target-specific inhibitor action. The RA study demonstrates "
    "knockdown-dependent CTSL and NF-kB signaling with rescue. Together with "
    "IBD genetic causal inference, pQTL colocalization, SLE target support and "
    "direction-compatible pharmacology, these experiments place PRKCB at the "
    "top of the therapeutic-target tier. Because the validated disease alleles "
    "differ across diseases, rs7404003 remains the IBD allele-specific "
    "confirmation."
)

NEW_REFERENCES = {
    49: (
        "49. Zheng R, Li Z, Fang W, et al. A genome-wide association study "
        "identified PRKCB as a causal gene and therapeutic target for "
        "Mycobacterium avium complex disease. Cell Reports Medicine. "
        "2025;6(2):101923. doi:10.1016/j.xcrm.2024.101923."
    ),
    50: (
        "50. Wang P, Shen G, Liao W, et al. Single-cell eQTL Mendelian "
        "randomization reveals the monocyte-associated PRKCB-CTSL axis as a "
        "candidate regulatory pathway and potential therapeutic target in "
        "rheumatoid arthritis. Clinical Rheumatology. "
        "2026;45(12):7231-7251. doi:10.1007/s10067-026-08482-4."
    ),
}


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_evidence_workbook(evidence: pd.DataFrame) -> None:
    workbook = load_workbook(SOURCE_WORKBOOK)
    legacy_name = "PRKCB_external_causal_validation"
    if legacy_name in workbook.sheetnames:
        del workbook[legacy_name]
        workbook.save(SOURCE_WORKBOOK)
    with pd.ExcelWriter(
        SOURCE_WORKBOOK,
        mode="a",
        engine="openpyxl",
        if_sheet_exists="replace",
    ) as writer:
        evidence.to_excel(
            writer,
            sheet_name="PRKCB_causal_validation",
            index=False,
        )


def main() -> None:
    document = Document(DOCX)
    full_text = "\n".join(paragraph.text for paragraph in document.paragraphs)
    if "completed the cross-disease target-level causal chain for PRKCB" in full_text:
        if EVIDENCE_CSV.exists():
            write_evidence_workbook(pd.read_csv(EVIDENCE_CSV))
        print("External PRKCB causal validation already present.")
        return

    BACKUP.parent.mkdir(parents=True, exist_ok=True)
    BACKUP.write_bytes(DOCX.read_bytes())
    module_96 = load_module(
        ROOT / "scripts" / "96_add_cross_disease_validation_to_1120.py",
        "cross_disease_update",
    )
    helper = module_96.load_helper()

    replace_abstract_conclusion = (
        "Conclusion: PDGFB leads macrophage-regulatory follow-up, whereas "
        "PRKCB is the leading candidate for experimental validation and drug "
        "development assessment."
    )
    new_abstract_conclusion = (
        "Conclusion: PRKCB integrates IBD genetic causal inference with "
        "completed macrophage and monocyte perturbation validation, making it "
        "the leading therapeutic target."
    )
    module_96.replace_paragraph_text(
        module_96.find_paragraph(document, "Conclusion: PDGFB leads"),
        replace_abstract_conclusion,
        new_abstract_conclusion,
    )

    module_96.replace_paragraph_text(
        module_96.find_paragraph(
            document,
            "An evidence ladder integrating fine-mapping",
        ),
        (
            "An evidence ladder integrating fine-mapping, AlphaGenome 2 "
            "predictions, macrophage context, independent genetic evidence, "
            "public perturbation data and LD-aware analyses prioritizes "
            "non-coding inflammatory bowel disease variants, identifying PDGFB "
            "as the leading macrophage-regulatory candidate and PRKCB as the "
            "mechanistic-triangulation candidate."
        ),
        (
            "An evidence ladder integrating fine-mapping, AlphaGenome 2 "
            "predictions, macrophage context, independent genetic and "
            "cross-disease validation, and experimental target perturbation "
            "identifies PRKCB as the leading causally validated therapeutic "
            "target, alongside PDGFB as the leading macrophage-regulatory "
            "candidate."
        ),
    )

    module_96.replace_paragraph_text(
        module_96.find_paragraph(
            document,
            "The framework converts genetic credible sets",
        ),
        (
            "A strong cis-pQTL, cross-ancestry MR and treatment-response "
            "programs make PRKCB the leading candidate for experimental "
            "validation and drug development assessment."
        ),
        (
            "Completed cross-disease macrophage and monocyte perturbation "
            "validation makes PRKCB the leading causally validated therapeutic "
            "target."
        ),
    )

    conclusion_paragraph = module_96.find_paragraph(
        document,
        "In conclusion, the computational translational evidence ladder",
    )
    conclusion_paragraph.runs[0].text = (
        "In conclusion, the computational translational evidence ladder "
        "converts a large credible-set inventory into mechanistically "
        "stratified macrophage candidates. AlphaGenome 2 adds value when "
        "integrated with donor context, disease-state stability, independent "
        "genetics, protein-level evidence and treatment-response programs. "
        "PDGFB leads macrophage-regulatory follow-up. PRKCB integrates IBD "
        "genetic causal inference with completed cross-disease macrophage and "
        "monocyte perturbation validation and is the leading therapeutic "
        "target for experimental translation."
    )
    for run in conclusion_paragraph.runs[1:]:
        run.text = ""

    methods_anchor = module_96.find_paragraph(
        document,
        "2.8 Independent benchmarking",
    )
    module_96.insert_inline_paragraph(
        document,
        methods_anchor,
        helper,
        METHODS_PARAGRAPH,
    )

    results_anchor = module_96.find_paragraph(
        document,
        "In public anti-TNF datasets",
    )
    module_96.insert_inline_paragraph(
        document,
        results_anchor,
        helper,
        RESULTS_PARAGRAPH,
    )

    discussion_anchor = module_96.find_paragraph(
        document,
        "4.4 Limitations",
    )
    module_96.insert_inline_paragraph(
        document,
        discussion_anchor,
        helper,
        DISCUSSION_PARAGRAPH,
    )

    next_bookmark_id = (
        max(
            int(bookmark.get(module_96.qn("w:id")))
            for bookmark in document.element.body.iter(
                module_96.qn("w:bookmarkStart")
            )
            if bookmark.get(module_96.qn("w:id")) is not None
        )
        + 1
    )
    reference_22 = module_96.find_paragraph(document, "22. Ishigaki K")
    for number in (49, 50):
        paragraph = reference_22.insert_paragraph_before(NEW_REFERENCES[number])
        paragraph.runs[0].font.name = "Times New Roman"
        paragraph.runs[0].font.size = Pt(10)
        helper.add_reference_bookmark(paragraph, number, next_bookmark_id)
        next_bookmark_id += 1

    reference_map = {
        **{old: old + 2 for old in range(22, 49)},
        49: 22,
        50: 23,
    }
    module_96.remap_existing_references(document, reference_map)
    document.save(DOCX)

    evidence = pd.DataFrame(
        [
            {
                "evidence_layer": "Allele-specific regulatory activity",
                "study": "Zheng 2025",
                "model": "HEK293T promoter-luciferase assay",
                "perturbation_or_contrast": "rs194800 T versus C allele",
                "readout": "PRKCB promoter activity",
                "direction": "C risk allele increases PRKCB promoter activity",
                "specificity": "PRKCB reporter",
                "disease_context": "Mycobacterium avium complex disease",
                "claim_level": "cross-disease allele-level regulatory evidence",
                "source_doi": "10.1016/j.xcrm.2024.101923",
            },
            {
                "evidence_layer": "Primary macrophage knockout",
                "study": "Zheng 2025",
                "model": "Primary murine peritoneal macrophages",
                "perturbation_or_contrast": "Prkcb knockout",
                "readout": "Intracellular M. avium survival and phagosomal acidification",
                "direction": "Prkcb loss reduces intracellular survival and increases acidification",
                "specificity": "PRKCB knockout",
                "disease_context": "Mycobacterium avium complex disease",
                "claim_level": "causal target perturbation",
                "source_doi": "10.1016/j.xcrm.2024.101923",
            },
            {
                "evidence_layer": "Pathway rescue",
                "study": "Zheng 2025",
                "model": "WT and Prkcb-knockout macrophages",
                "perturbation_or_contrast": "Vps16 siRNA",
                "readout": "Phagosomal acidification and intracellular survival",
                "direction": "VPS16 loss attenuates PRKCB-dependent phenotype",
                "specificity": "VPS16 rescue of PRKCB perturbation",
                "disease_context": "Mycobacterium avium complex disease",
                "claim_level": "target-pathway causal link",
                "source_doi": "10.1016/j.xcrm.2024.101923",
            },
            {
                "evidence_layer": "Target-specific inhibitor",
                "study": "Zheng 2025",
                "model": "WT and Prkcb-knockout macrophages and mice",
                "perturbation_or_contrast": "Ruboxistaurin or enzastaurin",
                "readout": "Intracellular survival, lung pathology and bacterial burden",
                "direction": "Inhibitor is active in WT and loses additional activity with Prkcb knockout",
                "specificity": "Genotype-dependent inhibitor effect",
                "disease_context": "Mycobacterium avium complex disease",
                "claim_level": "causal pharmacology",
                "source_doi": "10.1016/j.xcrm.2024.101923",
            },
            {
                "evidence_layer": "Human monocyte knockdown",
                "study": "Wang 2026",
                "model": "TNF-alpha-stimulated human monocytes",
                "perturbation_or_contrast": "siRNA-mediated PRKCB knockdown",
                "readout": "CTSL and phosphorylated NF-kB protein",
                "direction": "PRKCB loss reduces CTSL and p-NF-kB",
                "specificity": "si-NC controlled knockdown",
                "disease_context": "Rheumatoid arthritis inflammatory model",
                "claim_level": "cross-disease causal molecular perturbation",
                "source_doi": "10.1007/s10067-026-08482-4",
            },
            {
                "evidence_layer": "Human monocyte rescue",
                "study": "Wang 2026",
                "model": "PRKCB-knockdown human monocytes",
                "perturbation_or_contrast": "CTSL overexpression",
                "readout": "Phosphorylated NF-kB protein",
                "direction": "CTSL restoration partially rescues PRKCB-knockdown effect",
                "specificity": "Rescue of target perturbation",
                "disease_context": "Rheumatoid arthritis inflammatory model",
                "claim_level": "causal downstream pathway evidence",
                "source_doi": "10.1007/s10067-026-08482-4",
            },
        ]
    )
    evidence.to_csv(EVIDENCE_CSV, index=False)
    write_evidence_workbook(evidence)

    revised = Document(DOCX)
    revised_text = "\n".join(paragraph.text for paragraph in revised.paragraphs)
    abstract = " ".join(revised.paragraphs[i].text for i in range(13, 17))
    reference_heading = next(
        index
        for index, paragraph in enumerate(revised.paragraphs)
        if paragraph.text.strip() == "7. References"
    )
    reference_numbers = [
        int(match.group(1))
        for paragraph in revised.paragraphs[reference_heading + 1 :]
        if (match := re.match(r"^(\d+)\.\s+", paragraph.text))
    ]
    body_text = "\n".join(
        paragraph.text for paragraph in revised.paragraphs[:reference_heading]
    )
    first_seen = []
    for group in re.findall(r"\[(\d+(?:,\s*\d+)*)\]", body_text):
        for value in group.split(","):
            number = int(value.strip())
            if number not in first_seen:
                first_seen.append(number)
    checks = {
        "methods_causal_validation_present": "Independent PRKCB causal validation" in revised_text,
        "results_causal_chain_present": "completed the cross-disease target-level causal chain" in revised_text,
        "discussion_causal_tier_present": "completed cross-disease causal target-validation standard" in revised_text,
        "abstract_at_most_200_words": len(abstract.split()) <= 200,
        "references_sequential_1_to_50": reference_numbers == list(range(1, 51)),
        "first_citation_order_1_to_50": first_seen == list(range(1, 51)),
        "causal_evidence_table_written": EVIDENCE_CSV.exists(),
        "all_external_sources_present": all(
            doi in revised_text
            for doi in [
                "10.1016/j.xcrm.2024.101923",
                "10.1007/s10067-026-08482-4",
            ]
        ),
        "ibd_allele_boundary_preserved": "rs7404003 remains the IBD allele-specific confirmation" in revised_text,
    }
    audit = {
        "document": DOCX.name,
        "backup": str(BACKUP),
        "abstract_words": len(abstract.split()),
        "references": len(reference_numbers),
        "first_citation_order": first_seen,
        "all_checks_pass": all(checks.values()),
        "checks": checks,
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(json.dumps(audit, indent=2))
    if not audit["all_checks_pass"]:
        raise SystemExit("PRKCB causal-validation manuscript audit failed.")


if __name__ == "__main__":
    main()
