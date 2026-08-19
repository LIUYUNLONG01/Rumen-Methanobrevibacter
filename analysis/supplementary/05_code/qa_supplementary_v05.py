#!/usr/bin/env python3
"""Build compact contact sheets and report image dimensions for visual QA."""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from matplotlib import font_manager


PACKAGE = Path(__file__).resolve().parents[1]
READY = PACKAGE / "01_submission_ready"
QA = PACKAGE / "07_QA"
QA.mkdir(parents=True, exist_ok=True)


def figure_number(path: Path) -> int:
    token = path.name.split("SupplementaryFigureS", 1)[1].split("_", 1)[0]
    return int(token)


paths = sorted(
    [p for p in READY.glob("SupplementaryFigureS*_v05.png") if "preview" not in p.name],
    key=figure_number,
)

font = ImageFont.truetype(font_manager.findfont("DejaVu Sans"), 26)
thumb_w, thumb_h = 720, 540
label_h = 48
margin = 24
cols = 2
rows = (len(paths) + cols - 1) // cols
sheet = Image.new(
    "RGB",
    (margin + cols * (thumb_w + margin), margin + rows * (thumb_h + label_h + margin)),
    "white",
)
draw = ImageDraw.Draw(sheet)

rows_out = ["figure\twidth_px\theight_px\taspect_ratio"]
for index, path in enumerate(paths):
    with Image.open(path) as src:
        image = src.convert("RGB")
        rows_out.append(f"S{figure_number(path)}\t{image.width}\t{image.height}\t{image.width / image.height:.4f}")
        image.thumbnail((thumb_w, thumb_h), Image.Resampling.LANCZOS)
        x0 = margin + (index % cols) * (thumb_w + margin)
        y0 = margin + (index // cols) * (thumb_h + label_h + margin)
        x = x0 + (thumb_w - image.width) // 2
        y = y0 + (thumb_h - image.height) // 2
        sheet.paste(image, (x, y))
        draw.text((x0, y0 + thumb_h + 6), f"Supplementary Figure S{figure_number(path)}", fill="#1f2933", font=font)

sheet.save(QA / "supplementary_figures_contact_sheet_v05.jpg", quality=94, subsampling=0)
(QA / "supplementary_figure_dimensions_v05.tsv").write_text("\n".join(rows_out) + "\n")

panel_paths = sorted(
    (PACKAGE / "03_single_panels").glob("SupplementaryFigureS*/SupplementaryFigureS*_panel_*_v05.png"),
    key=lambda p: (int(p.parent.name.removeprefix("SupplementaryFigureS")), p.stem.split("_panel_", 1)[1]),
)
panel_font = ImageFont.truetype(font_manager.findfont("DejaVu Sans"), 18)
panel_w, panel_h, panel_label_h = 300, 235, 34
panel_cols = 4
panel_rows = (len(panel_paths) + panel_cols - 1) // panel_cols
panel_sheet = Image.new(
    "RGB",
    (margin + panel_cols * (panel_w + margin), margin + panel_rows * (panel_h + panel_label_h + margin)),
    "white",
)
panel_draw = ImageDraw.Draw(panel_sheet)
for index, path in enumerate(panel_paths):
    with Image.open(path) as src:
        panel = src.convert("RGB")
        panel.thumbnail((panel_w, panel_h), Image.Resampling.LANCZOS)
        x0 = margin + (index % panel_cols) * (panel_w + margin)
        y0 = margin + (index // panel_cols) * (panel_h + panel_label_h + margin)
        x = x0 + (panel_w - panel.width) // 2
        y = y0 + (panel_h - panel.height) // 2
        panel_sheet.paste(panel, (x, y))
        figure = path.parent.name.replace("SupplementaryFigure", "")
        panel_id = path.stem.split("_panel_", 1)[1].split("_", 1)[0]
        panel_draw.text((x0, y0 + panel_h + 4), f"{figure}{panel_id}", fill="#1f2933", font=panel_font)
panel_sheet.save(QA / "single_panels_contact_sheet_v05.jpg", quality=92, subsampling=0)

docx_pages = sorted(
    (QA / "docx_render_v05").glob("page-*.png"),
    key=lambda p: int(p.stem.split("-")[1]),
)
if docx_pages:
    page_w, page_h = 340, 480
    page_cols = 3
    page_rows = (len(docx_pages) + page_cols - 1) // page_cols
    page_sheet = Image.new(
        "RGB",
        (margin + page_cols * (page_w + margin), margin + page_rows * (page_h + label_h + margin)),
        "white",
    )
    page_draw = ImageDraw.Draw(page_sheet)
    for index, path in enumerate(docx_pages):
        with Image.open(path) as src:
            page = src.convert("RGB")
            page.thumbnail((page_w, page_h), Image.Resampling.LANCZOS)
            x0 = margin + (index % page_cols) * (page_w + margin)
            y0 = margin + (index // page_cols) * (page_h + label_h + margin)
            x = x0 + (page_w - page.width) // 2
            y = y0 + (page_h - page.height) // 2
            page_sheet.paste(page, (x, y))
            page_draw.text((x0, y0 + page_h + 4), path.stem, fill="#1f2933", font=panel_font)
    page_sheet.save(QA / "docx_pages_contact_sheet_v05.jpg", quality=92, subsampling=0)
print(QA / "supplementary_figures_contact_sheet_v05.jpg")
