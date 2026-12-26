from __future__ import annotations

import importlib.util
import json
import re
import sys
from pathlib import Path

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT


DOCX = ROOT / "1120manuscript.docx"
BACKUP = ROOT / "_archive" / "1120manuscript_before_external_validation.docx"
AUDIT = ROOT / "results" / "cross_disease_validation_audit.json"
HELPER_PATH = ROOT / "scripts" / "25_build_template_docx.py"

METHODS_PARAGRAPH = (
    "Independent credible-set validation used Open Targets study records from "
    "multi-ancestry RA [22], East Asian SLE [23], multi-ancestry CAD [24], "
    "and FinnGen R12 RA and strict IBD [25]. Target support required L2G >= "
    "0.50 in at least one credible set. Exact-variant validation required the "
    "Top 10 rsID to belong to a 95% or 99% credible set. FinnGen R12 strict "
    "IBD was analyzed as an external IBD cohort, whereas RA, SLE and CAD were "
    "cross-disease comparators. Target-set enrichment used Fisher exact tests "
    "with Benjamini-Hochberg correction across studies and target sets."
)

RESULTS_PARAGRAPH = (
    "Open Targets provided 96 RA, 41 FinnGen RA, 105 SLE, 242 CAD and 94 "
    "FinnGen strict-IBD credible sets. FinnGen strict IBD recovered "
    "rs7554511 within the 95% credible set and assigned INAVA as the top L2G "
    "target (0.660). It also included rs2143178, but assigned the locus "
    "primarily to RPL3 (0.539) rather than PDGFB (0.268). Among non-IBD "
    "diseases, PRKCB was the only Top 10 target with L2G >= 0.50: one East "
    "Asian SLE credible set assigned PRKCB as the top target (0.714; "
    "P < 0.001). No Top 10 exact lead variant recurred in RA, FinnGen RA, SLE "
    "or CAD, and the Top 10 set was not enriched. These results identify a "
    "target-specific PRKCB immune-disease anchor while preserving IBD disease "
    "specificity."
)

DISCUSSION_PARAGRAPH = (
    "Independent credible-set analyses based on multi-ancestry RA, East Asian "
    "SLE, multi-ancestry CAD and FinnGen R12 RA and strict IBD define the "
    "scope of external validation. FinnGen strict IBD recovered the INAVA "
    "lead variant within "
    "the 95% credible set and supported INAVA as the top L2G target. The same "
    "cohort included rs2143178 in a credible set but mapped the locus "
    "primarily to RPL3; PDGFB therefore remains supported primarily by model, "
    "chromatin and perturbation evidence. PRKCB was the only Top 10 target "
    "with cross-disease L2G support, through an East Asian SLE credible set "
    "with PRKCB as the top target. No exact Top 10 lead variant recurred "
    "across RA, FinnGen RA, SLE or CAD, and Top 10 targets were not enriched. "
    "This convergence supports PRKCB as an immune-disease anchor while "
    "preserving disease-specific macrophage interpretation."
)

NEW_REFERENCES = {
    22: (
        "22. Ishigaki K, Sakaue S, Terao C, et al. Multi-ancestry genome-wide "
        "association analyses identify novel genetic mechanisms in rheumatoid "
        "arthritis. Nature Genetics. 2022;54:1640-1651. "
        "doi:10.1038/s41588-022-01213-w."
    ),
    23: (
        "23. Yin X, Kim K, Suetsugu H, et al. Meta-analysis of 208370 East "
        "Asians identifies 113 susceptibility loci for systemic lupus "
        "erythematosus. Annals of the Rheumatic Diseases. 2021;80:632-640. "
        "doi:10.1136/annrheumdis-2020-219209."
    ),
    24: (
        "24. Aragam KG, Jiang T, Goel A, et al. Discovery and systematic "
        "characterization of risk variants and genes for coronary artery "
        "disease in over a million participants. Nature Genetics. "
        "2022;54:1803-1815. doi:10.1038/s41588-022-01233-6."
    ),
    25: (
        "25. Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides "
        "genetic insights from a well-phenotyped isolated population. Nature. "
        "2023;613:508-518. doi:10.1038/s41586-022-05473-8."
    ),
}


def load_helper():
    spec = importlib.util.spec_from_file_location("template_builder", HELPER_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def set_run_format(paragraph, size: float = 11) -> None:
    paragraph.paragraph_format.space_before = Pt(0)
    paragraph.paragraph_format.space_after = Pt(0)
    paragraph.paragraph_format.line_spacing = 1.5
    for run in paragraph._p.iter(qn("w:r")):
        r_pr = run.find(qn("w:rPr"))
        if r_pr is None:
            r_pr = OxmlElement("w:rPr")
            run.insert(0, r_pr)
        fonts = r_pr.find(qn("w:rFonts"))
        if fonts is None:
            fonts = OxmlElement("w:rFonts")
            r_pr.insert(0, fonts)
        fonts.set(qn("w:ascii"), "Times New Roman")
        fonts.set(qn("w:hAnsi"), "Times New Roman")
        size_node = r_pr.find(qn("w:sz"))
        if size_node is None:
            size_node = OxmlElement("w:sz")
            r_pr.append(size_node)
        size_node.set(qn("w:val"), str(int(size * 2)))


def find_paragraph(document, prefix: str):
    matches = [
        paragraph
        for paragraph in document.paragraphs
        if paragraph.text.strip().startswith(prefix)
    ]
    if len(matches) != 1:
        raise RuntimeError(
            f"Expected one paragraph starting with {prefix!r}, found {len(matches)}"
        )
    return matches[0]


def replace_paragraph_text(paragraph, old: str, new: str) -> None:
    full = paragraph.text
    if old not in full:
        raise RuntimeError(f"Expected text not found: {old}")
    updated = full.replace(old, new, 1)
    if not paragraph.runs:
        raise RuntimeError("Paragraph has no runs")
    paragraph.runs[0].text = updated
    for run in paragraph.runs[1:]:
        run.text = ""


def insert_inline_paragraph(document, anchor, helper, text: str):
    paragraph = anchor.insert_paragraph_before()
    helper.add_inline(paragraph, text)
    set_run_format(paragraph)
    return paragraph


def rename_bookmark(paragraph, old_name: str, new_name: str) -> None:
    matches = [
        bookmark
        for bookmark in paragraph._p.iter(qn("w:bookmarkStart"))
        if bookmark.get(qn("w:name")) == old_name
    ]
    if len(matches) != 1:
        raise RuntimeError(
            f"Expected one {old_name} bookmark, found {len(matches)}"
        )
    matches[0].set(qn("w:name"), new_name)


def renumber_hyperlink_citation(
    paragraph,
    old_number: int,
    new_number: int,
) -> None:
    changed = 0
    for hyperlink in paragraph._p.iter(qn("w:hyperlink")):
        if hyperlink.get(qn("w:anchor")) != f"ref_{old_number}":
            continue
        hyperlink.set(qn("w:anchor"), f"ref_{new_number}")
        hyperlink.set(qn("w:tooltip"), f"Jump to reference {new_number}")
        for text_node in hyperlink.iter(qn("w:t")):
            if text_node.text == str(old_number):
                text_node.text = str(new_number)
                changed += 1
    if changed != 1:
        raise RuntimeError(
            f"Expected one hyperlink citation {old_number}, changed {changed}"
        )


def remap_existing_references(document, mapping: dict[int, int]) -> None:
    citation_pattern = re.compile(r"\[(\d+(?:,\s*\d+)*)\]")

    def remap_plain_reference(match: re.Match) -> str:
        numbers = [int(value.strip()) for value in match.group(1).split(",")]
        return "[" + ",".join(str(mapping.get(number, number)) for number in numbers) + "]"

    for paragraph in document.paragraphs:
        for run in paragraph.runs:
            if "[" in run.text and "]" in run.text:
                run.text = citation_pattern.sub(remap_plain_reference, run.text)
        for hyperlink in paragraph._p.iter(qn("w:hyperlink")):
            anchor = hyperlink.get(qn("w:anchor")) or ""
            if not anchor.startswith("ref_"):
                continue
            try:
                old_number = int(anchor.removeprefix("ref_"))
            except ValueError:
                continue
            if old_number not in mapping:
                continue
            new_number = mapping[old_number]
            hyperlink.set(qn("w:anchor"), f"ref_{new_number}")
            hyperlink.set(qn("w:tooltip"), f"Jump to reference {new_number}")
            for text_node in hyperlink.iter(qn("w:t")):
                if text_node.text == str(old_number):
                    text_node.text = str(new_number)

    reference_heading = next(
        index
        for index, paragraph in enumerate(document.paragraphs)
        if paragraph.text.strip() == "7. References"
    )
    for paragraph in document.paragraphs[reference_heading + 1 :]:
        match = re.match(r"^(\d+)\.\s+", paragraph.text)
        if not match:
            continue
        old_number = int(match.group(1))
        if old_number not in mapping:
            continue
        new_number = mapping[old_number]
        if paragraph.runs:
            paragraph.runs[0].text = paragraph.runs[0].text.replace(
                f"{old_number}. ",
                f"{new_number}. ",
                1,
            )
        for bookmark in paragraph._p.iter(qn("w:bookmarkStart")):
            if bookmark.get(qn("w:name")) == f"ref_{old_number}":
                bookmark.set(qn("w:name"), f"ref_{new_number}")


def add_reference_paragraph(document, helper, text: str, number: int, bookmark_id: int):
    paragraph = document.add_paragraph()
    run = paragraph.add_run(text)
    run.font.name = "Times New Roman"
    run.font.size = Pt(10)
    helper.add_reference_bookmark(paragraph, number, bookmark_id)
    return paragraph


def main() -> None:
    document = Document(DOCX)
    existing = "\n".join(paragraph.text for paragraph in document.paragraphs)
    if "FinnGen strict IBD recovered rs7554511" in existing:
        print("Cross-cohort and cross-disease validation already present.")
        return
    BACKUP.parent.mkdir(parents=True, exist_ok=True)
    BACKUP.write_bytes(DOCX.read_bytes())
    helper = load_helper()

    replace_paragraph_text(
        find_paragraph(document, "Methods: We analyzed 395 variants"),
        "external IBD genetics",
        "external IBD and cross-disease genetics",
    )
    replace_paragraph_text(
        find_paragraph(document, "Results: We identified 10 Tier 1"),
        (
            "PRKCQ showed attenuated transcripts with LPS suppression, IL23R "
            "provided transcript-resolution evidence, and CHSY3 retained "
            "TNF/NF-kB support after growth residualization. "
        ),
        (
            "FinnGen strict IBD recovered the INAVA lead variant; an East "
            "Asian SLE credible set independently supported PRKCB. "
        ),
    )

    key_message_two = find_paragraph(
        document,
        "A five-layer evidence ladder analyzed 395 variants",
    )
    key_message_two.runs[0].text = (
        "A five-layer evidence ladder analyzed 395 variants from 281 credible "
        "sets and identified 10 Tier 1 loci. It nominated PDGFB as the leading "
        "macrophage-regulatory candidate and PRKCB as a context-dependent "
        "mechanistic candidate. FinnGen strict IBD replicated the INAVA lead "
        "variant, and an East Asian SLE credible set independently supported "
        "PRKCB."
    )
    for run in key_message_two.runs[1:]:
        run.text = ""

    replace_paragraph_text(
        find_paragraph(
            document,
            "Cross-ancestry validation used East Asian IBD GWAS",
        ),
        (
            "Cross-ancestry validation used East Asian IBD GWAS GCST90432182 "
            "and the combined, Crohn and UC summary statistics. PRKCB cis-MR "
            "was recalculated in each cohort with the eQTL instruments."
        ),
        (
            "Cross-ancestry subgroup analysis used the East Asian IBD GWAS "
            "component GCST90432182, which is nested within the combined "
            "multi-ancestry discovery study GCST90292538, and the combined, "
            "Crohn and UC summary statistics. PRKCB cis-MR was recalculated in "
            "each cohort with the eQTL instruments."
        ),
    )

    results_anchor = find_paragraph(
        document,
        "Benchmark metrics, calibration and paired model comparisons",
    )
    insert_inline_paragraph(
        document,
        results_anchor,
        helper,
        RESULTS_PARAGRAPH,
    )

    discussion_anchor = find_paragraph(document, "Alegbe et al.")
    insert_inline_paragraph(
        document,
        discussion_anchor,
        helper,
        DISCUSSION_PARAGRAPH,
    )

    reference_map = {
        old_number: new_number
        for old_number, new_number in zip(range(22, 45), range(26, 49))
    }
    remap_existing_references(document, reference_map)

    next_bookmark_id = max(
        int(bookmark.get(qn("w:id")))
        for bookmark in document.element.body.iter(qn("w:bookmarkStart"))
        if bookmark.get(qn("w:id")) is not None
    ) + 1
    reference_26 = find_paragraph(document, "26. Kerimov N")
    for number in range(22, 26):
        paragraph = reference_26.insert_paragraph_before(NEW_REFERENCES[number])
        paragraph.runs[0].font.name = "Times New Roman"
        paragraph.runs[0].font.size = Pt(10)
        helper.add_reference_bookmark(paragraph, number, next_bookmark_id)
        next_bookmark_id += 1

    methods_anchor = find_paragraph(
        document,
        "For the Top 10, matched and mismatched target eQTL results",
    )
    insert_inline_paragraph(
        document,
        methods_anchor,
        helper,
        METHODS_PARAGRAPH,
    )

    data_availability = find_paragraph(document, "Processed variant sets")
    data_availability.runs[0].text = data_availability.text.replace(
        " and the cited GWAS resources",
        ", FinnGen, and the cited GWAS resources",
    )
    for run in data_availability.runs[1:]:
        run.text = ""

    document.save(DOCX)
    revised = Document(DOCX)
    abstract = " ".join(revised.paragraphs[i].text for i in range(13, 17))
    abstract_words = len(abstract.split())
    full_text = "\n".join(paragraph.text for paragraph in revised.paragraphs)
    reference_heading = next(
        index
        for index, paragraph in enumerate(revised.paragraphs)
        if paragraph.text.strip() == "7. References"
    )
    reference_numbers = []
    for paragraph in revised.paragraphs[reference_heading + 1 :]:
        match = re.match(r"^(\d+)\.\s+", paragraph.text.strip())
        if match:
            reference_numbers.append(int(match.group(1)))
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
        "methods_validation_present": "Independent credible-set validation" in full_text,
        "results_validation_present": "FinnGen strict IBD recovered rs7554511" in full_text,
        "discussion_validation_present": "Independent credible-set analyses based on multi-ancestry RA" in full_text,
        "references_sequential_1_to_48": reference_numbers == list(range(1, 49)),
        "first_citation_order_1_to_48": first_seen == list(range(1, 49)),
        "abstract_at_most_200_words": abstract_words <= 200,
        "new_dois_present": all(
            doi in full_text
            for doi in [
                "10.1038/s41588-022-01213-w",
                "10.1136/annrheumdis-2020-219209",
                "10.1038/s41588-022-01233-6",
                "10.1038/s41586-022-05473-8",
            ]
        ),
        "nested_cross_ancestry_component_disclosed": (
            "nested within the combined multi-ancestry discovery study"
            in full_text
        ),
        "no_active_list_numbering": not any(
            paragraph._p.pPr is not None
            and paragraph._p.pPr.numPr is not None
            and paragraph._p.pPr.numPr.numId is not None
            and paragraph._p.pPr.numPr.numId.val not in (0, "0")
            for paragraph in revised.paragraphs
        ),
    }
    audit = {
        "document": DOCX.name,
        "backup": str(BACKUP),
        "abstract_words": abstract_words,
        "reference_count": len(reference_numbers),
        "first_citation_order": first_seen,
        "all_checks_pass": all(checks.values()),
        "checks": checks,
    }
    AUDIT.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print(json.dumps(audit, indent=2))
    if not audit["all_checks_pass"]:
        raise SystemExit("Cross-disease manuscript update audit failed.")


if __name__ == "__main__":
    main()
