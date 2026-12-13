"""Pure-Python OOXML (.docx) builder for the Nucleic Acids Research (NAR) manuscript and Supplementary Data.

Enforces exact typography requirements on the main manuscript:
- Pure text only (zero embedded figures, zero Word tables in Main Manuscript DOCX)
- Font: Times New Roman everywhere
- Size: 四号 = 14 pt (28 half-points) on EVERY paragraph and run
- Alignment: 两端对齐 = justified (w:jc w:val="both") on EVERY paragraph
- Bold: Title (#), Section headings (##), Subsection headings (###), and **bold** inline spans
- Italic: *italic* inline spans, including *italic* nested inside **bold** figure legend titles
- Escaped characters (\*) rendered cleanly without raw Markdown leakage
Also builds Supplementary_Data_CentAtom_NAR.docx embedding 300-DPI Supplementary Figures S1-S14 with their legends.
"""

from __future__ import annotations

import shutil
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

from PIL import Image

from style_utils import MANUSCRIPT_ROOT
NAR_MD_PATH = MANUSCRIPT_ROOT / "Manuscript_CentAtom_NAR.md"
LEGACY_MD_PATH = MANUSCRIPT_ROOT / "Manuscript_CentAtom_GenomeResearch.md"
NAR_DOCX_PATH = MANUSCRIPT_ROOT / "Manuscript_CentAtom_NAR.docx"
LEGACY_DOCX_PATH = MANUSCRIPT_ROOT / "Manuscript_CentAtom_GenomeResearch.docx"
SUPP_DOCX_PATH = MANUSCRIPT_ROOT / "Supplementary_Data_CentAtom_NAR.docx"
COVER_MD_PATH = MANUSCRIPT_ROOT / "Cover_Letter_CentAtom_NAR.md"
COVER_DOCX_PATH = MANUSCRIPT_ROOT / "Cover_Letter_CentAtom_NAR.docx"
SUPP_FIG_DIR = MANUSCRIPT_ROOT / "figures" / "supplementary"

W_NS = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
WP_NS = "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing"
A_NS = "http://schemas.openxmlformats.org/drawingml/2006/main"
PIC_NS = "http://schemas.openxmlformats.org/drawingml/2006/picture"

SUPP_STEMS = [
    ("Supplementary Figure S1", "FigS1_CrossSpecies_Signature_and_Purity"),
    ("Supplementary Figure S2", "FigS2_Localization_Ablation_173Panel"),
    ("Supplementary Figure S3", "FigS3_Shared27_and_CentroMiner_Diagnosis"),
    ("Supplementary Figure S4", "FigS4_WholeChrom_42Panel_Signature"),
    ("Supplementary Figure S5", "FigS5_Arabidopsis_All5Chr_Barcodes"),
    ("Supplementary Figure S6", "FigS6_Arabidopsis_All5Chr_Divergence_and_Tree"),
    ("Supplementary Figure S7", "FigS7_Rice_All12Chr_Refinement_and_Spillover"),
    ("Supplementary Figure S8", "FigS8_Rice_All12Chr_Pangenome_Barcodes"),
    ("Supplementary Figure S9", "FigS9_Wheat_All14Chr_Barcodes"),
    ("Supplementary Figure S10", "FigS10_Wheat_All14Chr_Divergence_Spectra"),
    ("Supplementary Figure S11", "FigS11_Wheat_All14Chr_Turnover_Flux"),
    ("Supplementary Figure S12", "FigS12_Wheat_CentAtomPlot_Suite"),
    ("Supplementary Figure S13", "FigS13_Soybean_All20Chr_Pangenome_Barcodes"),
    ("Supplementary Figure S14", "FigS14_Soybean_Repositioned_Locus_Portraits"),
]

CONTENT_TYPES_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
  <Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
</Types>
"""

CONTENT_TYPES_PNG_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Default Extension="png" ContentType="image/png"/>
  <Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/>
  <Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.styles+xml"/>
</Types>
"""

RELS_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/>
</Relationships>
"""

DOC_RELS_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>
"""

STYLES_XML = f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<w:styles xmlns:w="{W_NS}">
  <w:docDefaults>
    <w:rPrDefault>
      <w:rPr>
        <w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Times New Roman"/>
        <w:sz w:val="28"/>
        <w:szCs w:val="28"/>
      </w:rPr>
    </w:rPrDefault>
    <w:pPrDefault>
      <w:pPr>
        <w:spacing w:before="0" w:after="120" w:line="360" w:lineRule="auto"/>
        <w:jc w:val="both"/>
      </w:pPr>
    </w:pPrDefault>
  </w:docDefaults>
  <w:style w:type="paragraph" w:default="1" w:styleId="Normal">
    <w:name w:val="Normal"/>
    <w:qFormat/>
    <w:pPr>
      <w:spacing w:before="0" w:after="120" w:line="360" w:lineRule="auto"/>
      <w:jc w:val="both"/>
    </w:pPr>
    <w:rPr>
      <w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Times New Roman"/>
      <w:sz w:val="28"/>
      <w:szCs w:val="28"/>
    </w:rPr>
  </w:style>
</w:styles>
"""


def parse_inline_spans(text: str, force_bold: bool = False) -> list[tuple[str, bool, bool, str | None]]:
    """State-machine parser supporting nested *italic* inside **bold**, ^sup^, ~sub~, `code`, and \\* escapes."""
    runs: list[tuple[str, bool, bool, str | None]] = []
    buf: list[str] = []
    bold = False
    italic = False
    vert: str | None = None
    in_code = False

    def flush() -> None:
        if buf:
            runs.append(("".join(buf), force_bold or bold, italic, vert))
            buf.clear()

    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch == "\\" and i + 1 < n and text[i + 1] in ("*", "^", "~", "`", "\\"):
            buf.append(text[i + 1])
            i += 2
            continue
        if in_code:
            if ch == "`":
                flush()
                in_code = False
            else:
                buf.append(ch)
            i += 1
            continue
        if ch == "`":
            flush()
            in_code = True
            i += 1
            continue
        if text.startswith("**", i):
            flush()
            bold = not bold
            i += 2
            continue
        if ch == "*":
            flush()
            italic = not italic
            i += 1
            continue
        if ch == "^":
            end_sup = text.find("^", i + 1)
            if vert == "superscript":
                flush()
                vert = None
                i += 1
                continue
            if vert is None and 0 < end_sup - (i + 1) <= 14 and " " not in text[i + 1 : end_sup]:
                flush()
                vert = "superscript"
                i += 1
                continue
        if ch == "~":
            end_sub = text.find("~", i + 1)
            if vert == "subscript":
                flush()
                vert = None
                i += 1
                continue
            if vert is None and 0 < end_sub - (i + 1) <= 14 and " " not in text[i + 1 : end_sub]:
                flush()
                vert = "subscript"
                i += 1
                continue
        buf.append(ch)
        i += 1

    flush()
    if bold or italic or vert is not None or in_code:
        raise ValueError(f"Unbalanced inline markdown in paragraph: {text!r}")
    return runs


def build_run_xml(txt: str, bold: bool, italic: bool, vert: str | None = None, sz_half_pt: int = 28) -> str:
    b_xml = "<w:b/><w:bCs/>" if bold else ""
    i_xml = "<w:i/><w:iCs/>" if italic else ""
    v_xml = f'<w:vertAlign w:val="{vert}"/>' if vert else ""
    rpr = (
        "<w:rPr>"
        '<w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman" w:eastAsia="Times New Roman"/>'
        f"{b_xml}{i_xml}{v_xml}"
        f'<w:sz w:val="{sz_half_pt}"/><w:szCs w:val="{sz_half_pt}"/>'
        "</w:rPr>"
    )
    return f'<w:r>{rpr}<w:t xml:space="preserve">{escape(txt)}</w:t></w:r>'


def build_paragraph_xml(line: str, sz_half_pt: int = 28) -> str:
    """Convert a single logical markdown block line into OOXML <w:p>."""
    if line.startswith("# "):
        title_txt = line[2:].strip()
        runs = "".join(build_run_xml(t, True, i, s, sz_half_pt) for t, _, i, s in parse_inline_spans(title_txt, force_bold=True))
        ppr = '<w:pPr><w:spacing w:before="0" w:after="200" w:line="360" w:lineRule="auto"/><w:jc w:val="both"/></w:pPr>'
        return f"<w:p>{ppr}{runs}</w:p>"

    if line.startswith("## "):
        sec_txt = line[3:].strip()
        runs = "".join(build_run_xml(t, True, i, s, sz_half_pt) for t, _, i, s in parse_inline_spans(sec_txt, force_bold=True))
        ppr = '<w:pPr><w:spacing w:before="240" w:after="120" w:line="360" w:lineRule="auto"/><w:jc w:val="both"/></w:pPr>'
        return f"<w:p>{ppr}{runs}</w:p>"

    if line.startswith("### "):
        sub_txt = line[4:].strip()
        runs = "".join(build_run_xml(t, True, i, s, sz_half_pt) for t, _, i, s in parse_inline_spans(sub_txt, force_bold=True))
        ppr = '<w:pPr><w:spacing w:before="180" w:after="80" w:line="360" w:lineRule="auto"/><w:jc w:val="both"/></w:pPr>'
        return f"<w:p>{ppr}{runs}</w:p>"

    runs = "".join(build_run_xml(t, b, i, s, sz_half_pt) for t, b, i, s in parse_inline_spans(line, force_bold=False))
    ppr = '<w:pPr><w:spacing w:before="0" w:after="120" w:line="360" w:lineRule="auto"/><w:jc w:val="both"/></w:pPr>'
    return f"<w:p>{ppr}{runs}</w:p>"


def parse_markdown_blocks(md_path: Path) -> list[str]:
    raw_lines = md_path.read_text(encoding="utf-8").splitlines()
    blocks: list[str] = []
    buf: list[str] = []
    for raw in raw_lines:
        s = raw.strip()
        if not s:
            if buf:
                blocks.append(" ".join(buf))
                buf.clear()
            continue
        if s.startswith("# ") or s.startswith("## ") or s.startswith("### "):
            if buf:
                blocks.append(" ".join(buf))
                buf.clear()
            blocks.append(s)
        else:
            buf.append(s)
    if buf:
        blocks.append(" ".join(buf))
    return blocks


def markdown_to_docx(md_path: Path, docx_path: Path, *, exclude_supp_legends: bool = False, sz_half_pt: int = 28) -> None:
    blocks = parse_markdown_blocks(md_path)
    if exclude_supp_legends and "## Supplementary Figure Legends" in blocks:
        blocks = blocks[: blocks.index("## Supplementary Figure Legends")]
    paragraphs_xml = "\n".join(build_paragraph_xml(b, sz_half_pt=sz_half_pt) for b in blocks)
    sect_pr = (
        "<w:sectPr>"
        '<w:pgSz w:w="11906" w:h="16838"/>'
        '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440" w:header="720" w:footer="720" w:gutter="0"/>'
        "</w:sectPr>"
    )
    document_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<w:document xmlns:w="{W_NS}">'
        f"<w:body>{paragraphs_xml}{sect_pr}</w:body>"
        "</w:document>"
    )

    docx_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(docx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", CONTENT_TYPES_XML)
        zf.writestr("_rels/.rels", RELS_XML)
        zf.writestr("word/_rels/document.xml.rels", DOC_RELS_XML)
        zf.writestr("word/styles.xml", STYLES_XML)
        zf.writestr("word/document.xml", document_xml)


def _image_paragraph_xml(rel_id: str, doc_pr_id: int, name: str, cx_emu: int, cy_emu: int) -> str:
    return (
        f'<w:p><w:pPr><w:spacing w:before="60" w:after="100"/><w:jc w:val="center"/></w:pPr>'
        f"<w:r><w:drawing>"
        f'<wp:inline distT="0" distB="0" distL="0" distR="0" xmlns:wp="{WP_NS}">'
        f'<wp:extent cx="{cx_emu}" cy="{cy_emu}"/>'
        f'<wp:docPr id="{doc_pr_id}" name="{escape(name)}"/>'
        f'<a:graphic xmlns:a="{A_NS}">'
        f'<a:graphicData uri="{PIC_NS}">'
        f'<pic:pic xmlns:pic="{PIC_NS}">'
        f'<pic:nvPicPr><pic:cNvPr id="{doc_pr_id}" name="{escape(name)}"/><pic:cNvPicPr/></pic:nvPicPr>'
        f'<pic:blipFill><a:blip r:embed="{rel_id}" xmlns:r="{R_NS}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
        f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx_emu}" cy="{cy_emu}"/></a:xfrm>'
        f'<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>'
        f"</pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>"
    )


def build_supplementary_docx(md_path: Path, supp_docx_path: Path) -> None:
    """Build NAR Supplementary Data DOCX containing Supplementary Figures S1-S14 + Legends + Table Index."""
    blocks = parse_markdown_blocks(md_path)
    title_block = blocks[0]
    authors_block = blocks[1]

    supp_legends: dict[str, str] = {}
    in_supp = False
    for b in blocks:
        if b == "## Supplementary Figure Legends":
            in_supp = True
            continue
        if in_supp and b.startswith("**Supplementary Figure S"):
            key = b.split(".", 1)[0].replace("**", "").strip()
            supp_legends[key] = b

    body_parts: list[str] = [
        build_paragraph_xml("# Supplementary Data", sz_half_pt=28),
        build_paragraph_xml(f"**{title_block[2:].strip()}**", sz_half_pt=24),
        build_paragraph_xml(authors_block, sz_half_pt=24),
        build_paragraph_xml("## Inventory of Supplementary Material", sz_half_pt=26),
        build_paragraph_xml("**Supplementary Figures S1–S14** (embedded below with full legends).", sz_half_pt=24),
        build_paragraph_xml(
            "**Supplementary Tables S1–S9** (provided in the accompanying Excel workbook Supplementary_Tables_S1_to_S9.xlsx): "
            "Supplementary Table S1 (public genome assemblies, SHA256 verification receipts, and reference centromere intervals); "
            "Supplementary Table S2 (cross-species repeat composition, divergence gradients, and unsupervised channel validation); "
            "Supplementary Table S3 (173-centromere localization ablation and 42-chromosome uncropped evaluation); "
            "Supplementary Table S4 (uncropped full-chromosome six-tool benchmark and controlled single-worker timing); "
            "Supplementary Table S5 (shared 27-sequence multi-species benchmark and multi-worker throughput); "
            "Supplementary Table S6 (*Arabidopsis* 40-chromosome pan-centromere summary); "
            "Supplementary Table S7 (gapless rice T2T 72-chromosome pan-centromere summary); "
            "Supplementary Table S8 (tetraploid wheat 168-centromere pan-centromere summary); and "
            "Supplementary Table S9 (soybean repeat architecture, sequencing libraries and CENH3 enrichment across 60 chromosomes).",
            sz_half_pt=24,
        ),
    ]

    rels_entries = [
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
    ]
    media_files: list[tuple[str, Path]] = []

    max_w_emu = int(6.25 * 914400)
    max_h_emu = int(7.40 * 914400)

    for idx, (fig_key, stem) in enumerate(SUPP_STEMS, start=1):
        png_path = SUPP_FIG_DIR / f"{stem}.png"
        if not png_path.exists():
            raise FileNotFoundError(f"Missing Supplementary Figure PNG: {png_path}")
        with Image.open(png_path) as im:
            w_px, h_px = im.size
        # Keep the long S1 legend on the same page as its image.
        height_limit = int(6.38 * 914400) if fig_key == "Supplementary Figure S1" else max_h_emu
        scale = min(max_w_emu / w_px, height_limit / h_px)
        cx = int(round(w_px * scale))
        cy = int(round(h_px * scale))
        rel_id = f"rIdImg{idx}"
        media_target = f"media/{stem}.png"
        rels_entries.append(
            f'<Relationship Id="{rel_id}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="{media_target}"/>'
        )
        media_files.append((f"word/{media_target}", png_path))

        body_parts.append('<w:p><w:r><w:br w:type="page"/></w:r></w:p>')
        body_parts.append(_image_paragraph_xml(rel_id, idx, stem, cx, cy))
        legend_md = supp_legends[fig_key]
        body_parts.append(build_paragraph_xml(legend_md, sz_half_pt=22))

    sect_pr = (
        "<w:sectPr>"
        '<w:pgSz w:w="11906" w:h="16838"/>'
        '<w:pgMar w:top="1080" w:right="1080" w:bottom="1080" w:left="1080" w:header="720" w:footer="720" w:gutter="0"/>'
        "</w:sectPr>"
    )
    doc_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<w:document xmlns:w="{W_NS}" xmlns:r="{R_NS}">'
        f"<w:body>{''.join(body_parts)}{sect_pr}</w:body>"
        "</w:document>"
    )
    doc_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">\n  '
        + "\n  ".join(rels_entries)
        + "\n</Relationships>\n"
    )

    with zipfile.ZipFile(supp_docx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("[Content_Types].xml", CONTENT_TYPES_PNG_XML)
        zf.writestr("_rels/.rels", RELS_XML)
        zf.writestr("word/_rels/document.xml.rels", doc_rels)
        zf.writestr("word/styles.xml", STYLES_XML)
        zf.writestr("word/document.xml", doc_xml)
        for arc_name, disk_path in media_files:
            zf.write(disk_path, arc_name)


def main() -> None:
    if not NAR_MD_PATH.exists():
        raise FileNotFoundError(f"Missing NAR manuscript markdown: {NAR_MD_PATH}")
    shutil.copyfile(NAR_MD_PATH, LEGACY_MD_PATH)
    # NAR Main Document excludes Supplementary Figure Legends (placed in Supplementary_Data_CentAtom_NAR.docx)
    markdown_to_docx(NAR_MD_PATH, NAR_DOCX_PATH, exclude_supp_legends=True)
    markdown_to_docx(NAR_MD_PATH, LEGACY_DOCX_PATH, exclude_supp_legends=True)
    build_supplementary_docx(NAR_MD_PATH, SUPP_DOCX_PATH)
    if COVER_MD_PATH.exists():
        markdown_to_docx(COVER_MD_PATH, COVER_DOCX_PATH, sz_half_pt=24)
        print(f"Built NAR Cover Letter DOCX at {COVER_DOCX_PATH}")
    print(f"Built pure-text NAR Manuscript DOCX at {NAR_DOCX_PATH}")
    print(f"Built NAR Supplementary Data DOCX at {SUPP_DOCX_PATH}")


if __name__ == "__main__":
    main()
