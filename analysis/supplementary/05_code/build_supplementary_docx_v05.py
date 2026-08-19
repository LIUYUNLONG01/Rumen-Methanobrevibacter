#!/usr/bin/env python3
"""Build the submission-style Supplementary Figures S1-S10 DOCX."""

from __future__ import annotations

import math
import re
from pathlib import Path

from PIL import Image
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
READY = ROOT / "01_submission_ready"
LEGENDS = ROOT / "06_legends_registry/SUPPLEMENTARY_FIGURE_LEGENDS_EN_v05.md"
OUTPUT = ROOT / "Supplementary_Figures_TopJournal_v05.docx"

INK = RGBColor(36, 50, 61)
MUTED = RGBColor(101, 117, 128)
TEAL = RGBColor(18, 143, 131)

FILES = {
    1: "SupplementaryFigureS1_pangenome_robustness_v05.png",
    2: "SupplementaryFigureS2_MCRII_association_diagnostics_v05.png",
    3: "SupplementaryFigureS3_corrected_MCR_assemblies_F430_shell_v05.png",
    4: "SupplementaryFigureS4_corrected_static_channel_v05.png",
    5: "SupplementaryFigureS5_F430_local_refinement_v05.png",
    6: "SupplementaryFigureS6_corrected_F430_3NOP_pocket_atlas_v05.png",
    7: "SupplementaryFigureS7_residue_level_gating_v05.png",
    8: "SupplementaryFigureS8_REP04_correction_release_audit_v05.png",
    9: "SupplementaryFigureS9_Pitta_recruitment_estimability_diagnostics_v05.png",
    10: "SupplementaryFigureS10_Pitta_fine_state_identifiability_v05.png",
}


def set_font(run, size: float, bold: bool = False, italic: bool = False, color=INK) -> None:
    run.font.name = "Arial"
    run._element.get_or_add_rPr().rFonts.set(qn("w:ascii"), "Arial")
    run._element.get_or_add_rPr().rFonts.set(qn("w:hAnsi"), "Arial")
    run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Arial")
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    run.font.color.rgb = color


def add_page_field(paragraph) -> None:
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = " PAGE "
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t")
    text.text = "1"
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instr, separate, text, end])
    set_font(run, 8, color=MUTED)


def parse_legends() -> dict[int, tuple[str, str]]:
    text = LEGENDS.read_text()
    pattern = re.compile(
        r"^## Supplementary Figure S(\d+) \| (.+?)\n\n(.+?)(?=\n\n## Supplementary Figure S|\Z)",
        flags=re.MULTILINE | re.DOTALL,
    )
    result = {}
    for match in pattern.finditer(text):
        result[int(match.group(1))] = (match.group(2).strip(), " ".join(match.group(3).split()))
    if sorted(result) != list(range(1, 11)):
        raise RuntimeError(f"Expected legends S1-S10, found {sorted(result)}")
    return result


def add_markdown_runs(paragraph, text: str) -> None:
    for token in re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*)", text):
        if not token:
            continue
        bold = token.startswith("**") and token.endswith("**")
        italic = not bold and token.startswith("*") and token.endswith("*")
        clean = token[2:-2] if bold else token[1:-1] if italic else token
        set_font(paragraph.add_run(clean), 8.35, bold=bold, italic=italic, color=INK)


def add_alt_text(inline_shape, title: str, description: str) -> None:
    doc_pr = inline_shape._inline.docPr
    doc_pr.set("title", title)
    doc_pr.set("descr", description[:900])


def configure_document(document: Document) -> None:
    section = document.sections[0]
    section.page_width = Inches(8.2677)
    section.page_height = Inches(11.6929)
    section.top_margin = Inches(0.62)
    section.bottom_margin = Inches(0.62)
    section.left_margin = Inches(0.65)
    section.right_margin = Inches(0.65)
    section.header_distance = Inches(0.25)
    section.footer_distance = Inches(0.25)

    normal = document.styles["Normal"]
    normal.font.name = "Arial"
    normal._element.rPr.rFonts.set(qn("w:ascii"), "Arial")
    normal._element.rPr.rFonts.set(qn("w:hAnsi"), "Arial")
    normal.font.size = Pt(9)
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.line_spacing = 1.1

    header = section.header.paragraphs[0]
    header.alignment = WD_ALIGN_PARAGRAPH.LEFT
    set_font(header.add_run("SUPPLEMENTARY FIGURES  |  METHANOBREVIBACTER MCR"), 7.5, bold=True, color=MUTED)
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    set_font(footer.add_run("Supplementary Figures  |  "), 8, color=MUTED)
    add_page_field(footer)

    settings = document.settings._element
    if settings.find(qn("w:doNotCompressPictures")) is None:
        settings.append(OxmlElement("w:doNotCompressPictures"))


def add_cover(document: Document) -> None:
    spacer = document.add_paragraph()
    spacer.paragraph_format.space_before = Pt(110)
    spacer.paragraph_format.space_after = Pt(0)

    title = document.add_paragraph()
    title.alignment = WD_ALIGN_PARAGRAPH.LEFT
    title.paragraph_format.space_after = Pt(8)
    set_font(title.add_run("Supplementary Figures"), 28, bold=True, color=INK)

    subtitle = document.add_paragraph()
    subtitle.paragraph_format.space_after = Pt(18)
    set_font(
        subtitle.add_run("Methanobrevibacter population genomics, MCR structural states and 3-NOP validation"),
        14,
        bold=True,
        color=TEAL,
    )

    meta = document.add_paragraph()
    meta.paragraph_format.space_after = Pt(34)
    set_font(meta.add_run("Supplementary Figures S1-S10"), 10, bold=True, color=MUTED)

    note = document.add_paragraph()
    note.paragraph_format.left_indent = Inches(0.22)
    note.paragraph_format.right_indent = Inches(0.55)
    note.paragraph_format.space_before = Pt(14)
    note.paragraph_format.space_after = Pt(0)
    note.paragraph_format.line_spacing = 1.25
    set_font(
        note.add_run(
            "The supplementary sequence follows the evidence flow from pangenome robustness and MCR-state architecture to static 3-NOP accommodation and independent Pitta in vivo validation."
        ),
        10.5,
        color=MUTED,
    )


def add_figure_page(document: Document, number: int, title: str, legend: str, filename: str) -> None:
    document.add_page_break()

    heading = document.add_paragraph()
    heading.paragraph_format.space_before = Pt(0)
    heading.paragraph_format.space_after = Pt(5)
    heading.paragraph_format.keep_with_next = True
    set_font(heading.add_run(f"Supplementary Figure S{number}. "), 11.5, bold=True, color=INK)
    set_font(heading.add_run(title), 11.5, bold=True, color=INK)

    image_path = READY / filename
    with Image.open(image_path) as image:
        aspect = image.width / image.height

    # Compact-reference-guide named override: 8.35-pt legends and A4 journal geometry.
    estimated_lines = max(3, math.ceil(len(re.sub(r"[*]", "", legend)) / 106))
    estimated_caption_height = 0.18 + estimated_lines * 0.155
    max_width = 6.93
    max_height = max(6.20, 10.20 - 0.45 - estimated_caption_height)
    width = min(max_width, max_height * aspect)
    height = width / aspect
    if height > max_height:
        height = max_height
        width = height * aspect

    picture_paragraph = document.add_paragraph()
    picture_paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    picture_paragraph.paragraph_format.space_before = Pt(0)
    picture_paragraph.paragraph_format.space_after = Pt(5)
    picture_paragraph.paragraph_format.keep_with_next = True
    inline_shape = picture_paragraph.add_run().add_picture(str(image_path), width=Inches(width), height=Inches(height))
    add_alt_text(inline_shape, f"Supplementary Figure S{number}", title)

    caption = document.add_paragraph()
    caption.paragraph_format.space_before = Pt(0)
    caption.paragraph_format.space_after = Pt(0)
    caption.paragraph_format.line_spacing = 1.08
    caption.paragraph_format.keep_together = True
    add_markdown_runs(caption, legend)


def main() -> None:
    legends = parse_legends()
    document = Document()
    configure_document(document)
    document.core_properties.title = "Supplementary Figures S1-S10"
    document.core_properties.subject = "Methanobrevibacter MCR structural states and 3-NOP validation"
    document.core_properties.keywords = "Methanobrevibacter; MCR; 3-NOP; pangenome; Pitta"
    document.core_properties.author = ""
    add_cover(document)
    for number in range(1, 11):
        title, legend = legends[number]
        add_figure_page(document, number, title, legend, FILES[number])
    document.save(OUTPUT)
    print(OUTPUT)


if __name__ == "__main__":
    main()
