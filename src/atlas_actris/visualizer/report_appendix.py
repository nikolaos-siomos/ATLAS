"""Reproduce the two appendix pages from CARS QA report template v0.1.2."""

import base64
from pathlib import Path


_ASSETS = Path(__file__).with_name("report_assets")
APPENDIX_PAGES = (
    (_ASSETS / "cars_appendix_01.png", "Appendix, page 1. Channel Name Nomenclature."),
    (_ASSETS / "cars_appendix_02.png", "Appendix, page 2. Definition of variables and Acronyms."),
)

APPENDIX_CSS = """
@page cars-appendix { size: A4 portrait; margin: 0.25in; }
.cars-appendix-page { margin: 0 auto; max-width: 7.72in; }
.cars-appendix-page img { display: block; width: 100%; }
@media print {
    .cars-appendix-page {
        page: cars-appendix;
        break-before: page;
        break-inside: avoid;
    }
}
"""


def write_html_appendix(file):
    file.write('<section class="cars-appendix" aria-label="Appendix">\n')
    for path, description in APPENDIX_PAGES:
        image = base64.b64encode(path.read_bytes()).decode("ascii")
        file.write(
            '<div class="cars-appendix-page">'
            f'<img src="data:image/png;base64,{image}" alt="{description}"></div>\n'
        )
    file.write("</section>\n")


def add_docx_appendix(document):
    from docx.enum.section import WD_ORIENT, WD_SECTION_START
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.shared import Inches, Pt

    section = document.add_section(WD_SECTION_START.NEW_PAGE)
    section.orientation = WD_ORIENT.PORTRAIT
    section.page_width, section.page_height = Inches(8.27), Inches(11.69)
    section.top_margin = section.bottom_margin = section.left_margin = section.right_margin = Inches(0.25)

    for index, (path, description) in enumerate(APPENDIX_PAGES):
        paragraph = document.add_paragraph()
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        paragraph.paragraph_format.space_before = Pt(0)
        paragraph.paragraph_format.space_after = Pt(0)
        paragraph.paragraph_format.line_spacing = 1.0
        paragraph.paragraph_format.page_break_before = index > 0
        shape = paragraph.add_run().add_picture(str(path), width=Inches(7.72))
        shape._inline.docPr.set("descr", description)
