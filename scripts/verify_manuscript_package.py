"""Automated quality-assurance verification for the NAR CentAtom manuscript package."""

from __future__ import annotations

import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import openpyxl
from PIL import Image

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from style_utils import (
    MAIN_FIG_DIR,
    MANUSCRIPT_ROOT,
    SUPP_FIG_DIR,
    TABLE_DIR,
    validate_svg_file,
)

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"

MAIN_STEMS = [
    "Graphical_Abstract",
    "Fig1_Framework_and_LocusSignature",
    "Fig2_WholeChrom_Peer_Benchmark",
    "Fig3_Arabidopsis_Pangenome_Validation",
    "Fig4_Rice_T2T_Pangenome",
    "Fig5_Wheat_168_Pangenome",
    "Fig6_Soybean_Repositioning_and_FISH",
]

SUPP_STEMS = [
    "FigS1_CrossSpecies_Signature_and_Purity",
    "FigS2_Localization_Ablation_173Panel",
    "FigS3_Shared27_and_CentroMiner_Diagnosis",
    "FigS4_WholeChrom_42Panel_Signature",
    "FigS5_Arabidopsis_All5Chr_Barcodes",
    "FigS6_Arabidopsis_All5Chr_Divergence_and_Tree",
    "FigS7_Rice_All12Chr_Refinement_and_Spillover",
    "FigS8_Rice_All12Chr_Pangenome_Barcodes",
    "FigS9_Wheat_All14Chr_Barcodes",
    "FigS10_Wheat_All14Chr_Divergence_Spectra",
    "FigS11_Wheat_All14Chr_Turnover_Flux",
    "FigS12_Wheat_CentAtomPlot_Suite",
    "FigS13_Soybean_All20Chr_Pangenome_Barcodes",
    "FigS14_Soybean_Repositioned_Locus_Portraits",
]

TABLE_FILES = [
    "Supplementary_Tables_S1_to_S9.xlsx",
    "Table_S1_Datasets_and_References.xlsx",
    "Table_S2_CrossSpecies_Composition_and_Gradients.xlsx",
    "Table_S3_Localization_Ablation_173_and_42Panel.xlsx",
    "Table_S4_Uncropped_WholeChrom_Peer_Benchmark.xlsx",
    "Table_S5_Shared27_Peer_Panel_and_Provenance.xlsx",
    "Table_S6_Arabidopsis_40Chr_Pangenome.xlsx",
    "Table_S7_Rice_72Chr_T2T_Pangenome.xlsx",
    "Table_S8_Wheat_168_Pangenome_Centromeres.xlsx",
    "Table_S9_Soybean_80Chr_and_Repositioned_ENCs.xlsx",
]

BANNED_AI_WORDS = [
    "delve",
    "pivotal",
    "testament",
    "tapestry",
    "underscore",
    "realm",
    "paradigm shift",
    "shed light on",
    "crucial role",
    "it is worth noting",
]


def check_figures() -> None:
    for folder, stems in [(MAIN_FIG_DIR, MAIN_STEMS), (SUPP_FIG_DIR, SUPP_STEMS)]:
        for stem in stems:
            for ext in ("pdf", "svg", "png"):
                p = folder / f"{stem}.{ext}"
                if not p.exists() or p.stat().st_size == 0:
                    raise AssertionError(f"Missing or empty figure asset: {p}")
            validate_svg_file(folder / f"{stem}.svg")

    ga_png = MAIN_FIG_DIR / "Graphical_Abstract.png"
    with Image.open(ga_png) as im:
        ratio = im.size[0] / im.size[1]
        if abs(ratio - 2.5) > 0.05:
            raise AssertionError(f"Graphical Abstract aspect ratio {ratio:.3f} deviates from NAR 5:2 (2.50)")
    print(
        f"OK: Graphical Abstract (5:2) + 6 Main + {len(SUPP_STEMS)} Supplementary figure trios (.pdf/.svg/.png) exist and passed Arial >=6pt SVG validation."
    )


def _expand_citation_group(grp: str) -> list[int]:
    nums: list[int] = []
    for part in grp.split(","):
        part = part.strip()
        if "–" in part:
            a, b = part.split("–", 1)
            nums.extend(range(int(a), int(b) + 1))
        else:
            nums.append(int(part))
    return nums


def check_nar_structure_and_citations(text: str) -> None:
    # 1. Abstract <= 200 words
    m_abs = re.search(r"## Abstract\s+(.+?)\s+## Introduction", text, flags=re.S)
    if not m_abs:
        raise AssertionError("Could not locate Abstract section.")
    abs_words = m_abs.group(1).strip().split()
    if len(abs_words) > 200:
        raise AssertionError(f"NAR Abstract exceeds 200 words: {len(abs_words)} words.")
    print(f"OK: NAR Abstract length = {len(abs_words)} words (<= 200 limit).")

    # 2. NAR Section order (Materials and Methods BEFORE Results)
    required_headings = [
        "## Abstract",
        "## Introduction",
        "## Materials and Methods",
        "## Results",
        "## Discussion",
        "## Data Availability",
        "## Supplementary Data",
        "## Acknowledgements",
        "## Funding",
        "## Conflict of Interest Disclosure",
        "## References",
        "## Figure Legends",
        "## Supplementary Figure Legends",
    ]
    positions = [text.find(h) for h in required_headings]
    if any(p < 0 for p in positions) or positions != sorted(positions):
        raise AssertionError(f"NAR section headings missing or out of order: {list(zip(required_headings, positions))}")
    print("OK: NAR section order verified (Materials and Methods precedes Results).")

    # 3. Monotonic reference numbering (1..34)
    pre_ref_text = text[: text.index("## References")]
    cite_matches = re.findall(r"\((\d+(?:[–,]\s*\d+)*)\)", pre_ref_text)
    seen_refs: list[int] = []
    for cm in cite_matches:
        for n in _expand_citation_group(cm):
            if n not in seen_refs:
                seen_refs.append(n)
    expected_refs = list(range(1, 35))
    if seen_refs != expected_refs:
        raise AssertionError(f"References not cited in strict sequential order 1..34! Got first-appearance order: {seen_refs}")
    print(f"OK: All {len(expected_refs)} references cited in strict sequential order 1..{len(expected_refs)}.")

    # 4. Sequential citation order of Main Figures (1..6), Supplementary Figures (S1..S14), and Supplementary Tables (S1..S9)
    body_text = text[text.index("## Introduction") : text.index("## References")]

    seen_figs: list[int] = []
    for m in re.finditer(r"(?<!Supplementary )Figure\s+(\d+)", body_text):
        fn = int(m.group(1))
        if fn not in seen_figs:
            seen_figs.append(fn)
    if seen_figs != [1, 2, 3, 4, 5, 6]:
        raise AssertionError(f"Main Figures not cited in order 1..6: {seen_figs}")

    seen_sfigs: list[int] = []
    for m in re.finditer(r"Supplementary Figures?\s+S(\d+)(?:\s*[–,]\s*S(\d+))?", body_text):
        a = int(m.group(1))
        b = int(m.group(2)) if m.group(2) else a
        rng = [a, b] if "," in m.group(0) else list(range(a, b + 1))
        for sfn in rng:
            if sfn not in seen_sfigs:
                seen_sfigs.append(sfn)
    if seen_sfigs != list(range(1, 15)):
        raise AssertionError(f"Supplementary Figures not cited in strict order S1..S14: {seen_sfigs}")

    seen_stabs: list[int] = []
    for m in re.finditer(r"Supplementary Tables?\s+S(\d+)", body_text):
        stn = int(m.group(1))
        if stn not in seen_stabs:
            seen_stabs.append(stn)
    if seen_stabs != list(range(1, 10)):
        raise AssertionError(f"Supplementary Tables not cited in strict order S1..S9: {seen_stabs}")
    print("OK: Main Figures 1..6, Supplementary Figures S1..S14, and Supplementary Tables S1..S9 all appear in strict ascending order.")


def check_docx_and_prose() -> None:
    md_path = MANUSCRIPT_ROOT / "Manuscript_CentAtom_NAR.md"
    docx_path = MANUSCRIPT_ROOT / "Manuscript_CentAtom_NAR.docx"
    supp_docx_path = MANUSCRIPT_ROOT / "Supplementary_Data_CentAtom_NAR.docx"

    text = md_path.read_text(encoding="utf-8")
    low = text.lower()
    for word in BANNED_AI_WORDS:
        if word in low:
            raise AssertionError(f"Found banned AI cliché '{word}' in manuscript.")
    for forbidden in ("`", "Conelg", "10 um", "+/-", "Supplemental Fig", "Supplemental Table", "17 active native", "XXXXXXX"):
        if forbidden in text:
            raise AssertionError(f"Found uncleaned artifact or inconsistency '{forbidden}' in manuscript markdown.")

    for req in (
        "Congle Zhu",
        "10 μm",
        "10.6084/m9.figshare.35187055",
        "16 pan-cohort conserved native chromosomes in ZH13",
        "Yi, C., Liu, Q., Shen, L., Zhang, J., Zhu, C., Wang, T., et al. (2026)",
        "2960–2971",
        "Liu, Y., He, W., Wang, C., Yi, C., Guo, T., Zhu, C., et al. (2026)",
        "e70155",
        "Melters, D.P., Bradnam, K.R., Young, H.A., Telis, N., May, M.R., Ruby, J.G., et al. (2013)",
        "Tsukahara, S., Bousios, A., Perez-Roman, E., Yamaguchi, S., Leduque, B., Nakano, A., et al. (2025)",
        "Dong, X., Jiao, W.-B., Goldkuhle, L., Rabanal, F., Amar, S., Parker, M.T., et al. (2026)",
        "Macas, J., Ávila Robledillo, L., Kreplak, J., Novák, P., Koblížková, A., Vrbová, I., et al. (2023)",
    ):
        if req not in text:
            raise AssertionError(f"Missing required verified string '{req}' in manuscript.")

    check_nar_structure_and_citations(text)

    with zipfile.ZipFile(docx_path, "r") as zf:
        doc_xml = zf.read("word/document.xml")
    root = ET.fromstring(doc_xml)

    if root.findall(f".//{{{W_NS}}}drawing") or root.findall(f".//{{{W_NS}}}tbl"):
        raise AssertionError("Main NAR DOCX must be pure text (found drawing or table).")

    paras = root.findall(f".//{{{W_NS}}}p")
    if len(paras) < 40:
        raise AssertionError(f"Unexpectedly few paragraphs in DOCX: {len(paras)}")

    bold_paras = 0
    all_docx_text_chunks: list[str] = []
    for p in paras:
        ppr = p.find(f"{{{W_NS}}}pPr")
        jc = ppr.find(f"{{{W_NS}}}jc") if ppr is not None else None
        if jc is None or jc.attrib.get(f"{{{W_NS}}}val") != "both":
            raise AssertionError("Paragraph missing justified alignment (w:jc val='both').")

        runs = p.findall(f"{{{W_NS}}}r")
        has_bold = False
        for r in runs:
            rpr = r.find(f"{{{W_NS}}}rPr")
            if rpr is None:
                raise AssertionError("Run missing rPr.")
            rfonts = rpr.find(f"{{{W_NS}}}rFonts")
            sz = rpr.find(f"{{{W_NS}}}sz")
            if rfonts is None or rfonts.attrib.get(f"{{{W_NS}}}ascii") != "Times New Roman":
                raise AssertionError("Run missing Times New Roman font.")
            if sz is None or sz.attrib.get(f"{{{W_NS}}}val") != "28":
                raise AssertionError("Run missing size 14 pt (sz val='28' / 四号).")
            if rpr.find(f"{{{W_NS}}}b") is not None:
                has_bold = True
            t_el = r.find(f"{{{W_NS}}}t")
            if t_el is not None and t_el.text:
                all_docx_text_chunks.append(t_el.text)
        if has_bold:
            bold_paras += 1

    joined_docx = "".join(all_docx_text_chunks).replace("** P < 0.01", "")
    for bad_tok in ("*Figure", "*Supplementary", "`", "**", "10 um", "+/-", "Conelg"):
        if bad_tok in joined_docx:
            raise AssertionError(f"Leaked raw markdown or typo '{bad_tok}' inside DOCX XML runs!")

    if not supp_docx_path.exists() or supp_docx_path.stat().st_size < 1_000_000:
        raise AssertionError("Supplementary_Data_CentAtom_NAR.docx missing or unexpectedly small.")

    print(
        f"OK: NAR DOCX pure-text & Supplementary DOCX checks passed ({len(paras)} paragraphs, 100% Times New Roman 14pt justified, {bold_paras} bold blocks, 0 leaked Markdown tokens)."
    )


def check_tables() -> None:
    combined = openpyxl.load_workbook(TABLE_DIR / TABLE_FILES[0], read_only=True)
    if combined.sheetnames != [f"Table S{number}" for number in range(1, 10)]:
        raise AssertionError("Combined workbook must contain S1–S9 in order")
    for fn in TABLE_FILES:
        p = TABLE_DIR / fn
        if not p.exists():
            raise AssertionError(f"Missing table file: {p}")
        wb = openpyxl.load_workbook(p, read_only=True)
        if fn != TABLE_FILES[0]:
            expected = f"Table S{TABLE_FILES.index(fn)}"
            if wb.sheetnames != [expected] or list(wb[expected].values) != list(combined[expected].values):
                raise AssertionError(f"{fn} does not match {expected}")
        for sname in wb.sheetnames:
            ws = wb[sname]
            title_cell = ws.cell(row=1, column=1)
            if not title_cell.value or not title_cell.font.bold:
                raise AssertionError(f"{fn}:{sname} Row 1 title must be bold.")
            header_rows_found = 0
            for row in ws.iter_rows():
                row_has_bold = False
                for cell in row:
                    if cell.value is not None and cell.value != "":
                        if isinstance(cell.value, str) and any(prefix in cell.value for prefix in ("/Volumes/", "/Users/", "<WORKSPACE_ROOT>")):
                            raise AssertionError(f"Local path in {fn}:{sname} {cell.coordinate}")
                        if cell.font.name != "Times New Roman":
                            raise AssertionError(f"{fn}:{sname} cell {cell.coordinate} font {cell.font.name} != Times New Roman")
                        if cell.font.size != 12:
                            raise AssertionError(f"{fn}:{sname} cell {cell.coordinate} size {cell.font.size} != 12")
                        if cell.font.bold:
                            row_has_bold = True
                if row_has_bold and row[0].row > 3:
                    header_rows_found += 1
            if header_rows_found == 0:
                raise AssertionError(f"{fn}:{sname} missing bold column header rows.")
        wb.close()
    combined.close()
    print("OK: S1–S9 agree cell-for-cell with the combined workbook; no local paths.")
    print(f"OK: All {len(TABLE_FILES)} Excel workbooks passed Times New Roman 12pt (小四) + bold title/header checks.")


def main() -> None:
    check_figures()
    check_docx_and_prose()
    check_tables()
    print("ALL NAR PACKAGE CHECKS PASSED")


if __name__ == "__main__":
    main()
