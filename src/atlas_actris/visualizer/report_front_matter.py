"""Editable cover and reviewer pages based on the CARS QA report template."""

import base64
from datetime import date
import html
from pathlib import Path


TEMPLATE_VERSION = "V.0.1.2"
TEMPLATE_RELEASE_DATE = "30.07.2025"
REPORT_VERSION = "01"
REPORT_EMITTER = "CARS"
GREEN = "94CF50"
COVER_BANNER = Path(__file__).with_name("report_assets") / "cars_cover_banner.png"

QA_TEST_LABELS = (
    ("ray", "Rayleigh test"),
    ("tlc", "Telecover test"),
    ("pcb", "Depolarization calibration"),
    ("drk", "Dark measurement"),
    ("trg", "Trigger test"),
)
LEGEND = (
    ("B4C7DC", "Mandatory parameters, to be updated in the SCC lidar configuration by the PI"),
    ("AFD095", "Recommended parameters, to be updated in the raw NetCDF input files and in the ATLAS configuration files upon submission by the PI"),
    ("EC9BA4", "Limitations applied to the lidar configuration"),
)
REVIEWER_INSTRUCTIONS = (
    "To indicate an empty cell please leave it empty (e.g. parameter not applicable, parameter could not be determined)",
    "Please place each table on a separate page.",
)

FRONT_MATTER_CSS = f"""
@page cars-cover {{ size: A4 portrait; margin: 0.3in; }}
@page cars-summary {{ size: A4 landscape; margin: 0.7875in; }}
.cars-cover, .cars-summary {{ font: 12pt 'Liberation Serif', Georgia, serif; margin: 0 auto; }}
.cars-cover {{ max-width: 7.67in; }}
.cars-summary {{ max-width: 10.1in; }}
.cars-cover img {{ width: 100%; display: block; }}
.cars-cover h1 {{
    color: #002060; text-align: center; font-size: 22pt;
    margin: 0.4in 0 0.65in;
}}
.cars-cover table {{ border-collapse: collapse; table-layout: fixed; max-width: 100%; }}
.cars-cover table td {{ border: 0.5pt solid black; padding: 0 0.075in; overflow-wrap: break-word; }}
.cars-cover .cover-system {{ width: 3.13in; }}
.cars-cover .cover-tests {{ width: 3.69in; margin-top: 1.05in; }}
.cars-cover .cover-tests td + td {{ text-align: center; }}
.cars-cover .cover-tests tr:first-child td {{ border: none; color: #777; font-size: 9pt; font-style: italic; }}
.cars-cover .cover-issue {{ width: 3.25in; margin: 1.5in 0 0 auto; }}
.cars-cover .cover-band {{ height: 0.27in; background: #{GREEN}; }}
.cars-cover .cover-template {{ text-align: right; color: #777; font: italic 8pt 'Liberation Serif', Georgia, serif; margin-top: 1.1in; }}
.cars-summary h1 {{ font-size: 18pt; background: #{GREEN}; margin: 0 0 0.15in; }}
.cars-summary h2 {{ font-size: 14pt; margin: 0 0 0.10in; }}
.cars-summary .legend-item {{ margin: 0 0 0.02in; }}
.cars-summary .legend-swatch {{
    display: inline-block; vertical-align: middle; width: 0.56in; height: 0.22in;
    border-radius: 0.035in; margin: 0 0.05in;
}}
.cars-summary .reviewer-instructions {{ font-style: italic; }}
.cars-summary .reviewer-instructions ul {{ font-size: 11pt; }}
@media print {{
    .cars-cover, .cars-summary {{ break-after: page; print-color-adjust: exact; }}
    .cars-cover {{ page: cars-cover; }}
    .cars-summary {{ page: cars-summary; }}
}}
@media screen {{
    .cars-cover, .cars-summary {{ margin-bottom: 0.55in; }}
}}
"""


def _cover_content(info):
    station_id = info.get("station_id") or "---"
    qa_dates = info.get("qa_dates", {})
    issue_date = info.get("issue_date") or date.today()
    return (
        f"QA report for “{station_id}” station",
        [
            ("Station", info.get("station_name") or info.get("station_id")),
            ("Lidar ID", info.get("lidar_id")),
            ("Lidar version", info.get("version_id")),
            ("Configuration ID", info.get("configuration_id")),
        ],
        [("", "yyyy.mm.dd")] + [
            (label, qa_dates[key].strftime("%Y.%m.%d") if key in qa_dates else "not provided")
            for key, label in QA_TEST_LABELS
        ],
        [
            ("Emitter", REPORT_EMITTER),
            ("Report Version", REPORT_VERSION),
            ("Issue date", issue_date.strftime("%Y.%m.%d")),
        ],
        f"Template {TEMPLATE_VERSION} released on {TEMPLATE_RELEASE_DATE}, issue: {REPORT_EMITTER}",
    )


def _cell_text(value):
    return "" if value is None else str(value)


def write_html_front_matter(file, info):
    title, system, tests, issue, template = _cover_content(info)
    banner = base64.b64encode(COVER_BANNER.read_bytes()).decode("ascii")
    file.write('<section class="cars-cover">\n')
    file.write(f'<img src="data:image/png;base64,{banner}" alt="ACTRIS Centre for Aerosol Remote Sensing">\n')
    file.write(f"<h1>{html.escape(title)}</h1>\n")
    for css_name, rows, label_width in (
        ("cover-system", system, 59), ("cover-tests", tests, 54), ("cover-issue", issue, 51),
    ):
        file.write(f'<table class="{css_name}"><colgroup><col style="width:{label_width}%"><col></colgroup>\n')
        for label, value in rows:
            file.write(f"<tr><td>{html.escape(label)}</td><td>{html.escape(_cell_text(value))}</td></tr>\n")
        file.write("</table>\n")
    file.write('<div class="cover-band"></div>\n')
    file.write(f'<p class="cover-template">{html.escape(template)}</p></section>\n')

    file.write('<section class="cars-summary"><h1>Test report summary</h1><h2>Legend</h2>\n')
    for color, label in LEGEND:
        file.write(
            '<p class="legend-item"><span class="legend-swatch" '
            f'style="background:#{color}"></span><strong>:</strong> {html.escape(label)}</p>\n'
        )
    file.write('<div class="reviewer-instructions"><p>Instructions for the reviewer:</p><ul>\n')
    for instruction in REVIEWER_INSTRUCTIONS:
        file.write(f"<li>{html.escape(instruction)}</li>\n")
    file.write("</ul></div></section>\n")


def _shade(properties, color):
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn

    shading = OxmlElement("w:shd")
    shading.set(qn("w:fill"), color)
    properties.append(shading)


def _format_paragraph(paragraph, before=0, after=0, line_height=None):
    from docx.shared import Pt

    paragraph.paragraph_format.space_before = Pt(before)
    paragraph.paragraph_format.space_after = Pt(after)
    if line_height is not None:
        paragraph.paragraph_format.line_spacing = Pt(line_height)


def _serif_run(paragraph, text, size=12, *, bold=False, italic=False, color=None):
    from docx.shared import Pt, RGBColor

    run = paragraph.add_run(text)
    run.font.name = "Liberation Serif"
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    if color:
        run.font.color.rgb = RGBColor.from_string(color)
    return run


def _cover_table(document, rows, widths, *, dates=False, right=False):
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml import OxmlElement
    from docx.oxml.ns import qn
    from docx.shared import Inches

    table = document.add_table(rows=len(rows), cols=2)
    table.style = "Table Grid"
    table.autofit = False
    table.alignment = WD_TABLE_ALIGNMENT.RIGHT if right else WD_TABLE_ALIGNMENT.LEFT
    for column, width in zip(table.columns, widths):
        column.width = Inches(width)
        for cell in column.cells:
            cell.width = column.width
    for row_index, row in enumerate(rows):
        for col_index, value in enumerate(row):
            cell = table.cell(row_index, col_index)
            paragraph = cell.paragraphs[0]
            _format_paragraph(paragraph)
            if dates and col_index == 1:
                paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            is_date_hint = dates and row_index == 0
            _serif_run(
                paragraph, _cell_text(value), size=9 if is_date_hint else 12,
                italic=is_date_hint, color="777777" if is_date_hint else None,
            )
            if is_date_hint:
                borders = OxmlElement("w:tcBorders")
                for edge in ("top", "left", "right"):
                    border = OxmlElement(f"w:{edge}")
                    border.set(qn("w:val"), "nil")
                    borders.append(border)
                cell._tc.get_or_add_tcPr().append(borders)


def add_docx_front_matter(document, info):
    from docx.enum.section import WD_ORIENT, WD_SECTION_START
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.shared import Inches

    title, system, tests, issue, template = _cover_content(info)
    cover = document.sections[0]
    cover.orientation = WD_ORIENT.PORTRAIT
    cover.page_width, cover.page_height = Inches(8.27), Inches(11.69)
    cover.top_margin = cover.bottom_margin = cover.left_margin = cover.right_margin = Inches(0.3)

    banner = document.add_picture(str(COVER_BANNER), width=cover.page_width - cover.left_margin - cover.right_margin)
    banner._inline.docPr.set("descr", "ACTRIS Centre for Aerosol Remote Sensing")
    _format_paragraph(document.paragraphs[-1])

    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    _format_paragraph(paragraph, before=25, after=44)
    _serif_run(paragraph, title, size=22, bold=True, color="002060")
    _cover_table(document, system, (1.85, 1.28))
    _format_paragraph(document.add_paragraph(), line_height=72)
    _cover_table(document, tests, (2.01, 1.68), dates=True)
    _format_paragraph(document.add_paragraph(), line_height=104)
    _cover_table(document, issue, (1.67, 1.58), right=True)

    band = document.add_paragraph()
    _format_paragraph(band, line_height=19.5)
    _shade(band._p.get_or_add_pPr(), GREEN)

    paragraph = document.add_paragraph()
    paragraph.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    _format_paragraph(paragraph, before=80)
    _serif_run(paragraph, template, size=8, italic=True, color="777777")

    summary = document.add_section(WD_SECTION_START.NEW_PAGE)
    summary.orientation = WD_ORIENT.LANDSCAPE
    summary.page_width, summary.page_height = Inches(11.69), Inches(8.27)
    summary.top_margin = summary.bottom_margin = summary.left_margin = summary.right_margin = Inches(0.7875)

    heading = document.add_paragraph()
    _format_paragraph(heading, after=9)
    _shade(heading._p.get_or_add_pPr(), GREEN)
    _serif_run(heading, "Test report summary", size=18, bold=True)

    legend = document.add_paragraph()
    _format_paragraph(legend, after=6)
    _serif_run(legend, "Legend", size=14, bold=True)
    for color, label in LEGEND:
        paragraph = document.add_paragraph()
        _format_paragraph(paragraph, after=1)
        _serif_run(paragraph, " ")
        swatch = _serif_run(paragraph, "\u00a0" * 12, size=13)
        _shade(swatch._r.get_or_add_rPr(), color)
        _serif_run(paragraph, " : ", bold=True)
        _serif_run(paragraph, label)

    paragraph = document.add_paragraph()
    _format_paragraph(paragraph, before=9, after=11)
    _serif_run(paragraph, "Instructions for the reviewer:", italic=True)
    for instruction in REVIEWER_INSTRUCTIONS:
        paragraph = document.add_paragraph(style="List Bullet")
        _format_paragraph(paragraph)
        _serif_run(paragraph, instruction, size=11, italic=True)
