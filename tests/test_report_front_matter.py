"""Verify the CARS cover data and the two front-matter pages."""

import base64
from datetime import date
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest.mock import Mock

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION_START

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "atlas_actris"))
from utils.caller_utils import export_report
from visualizer import report_appendix, report_front_matter


def time_info(start, end):
    info = Mock()
    info.parameters.values = ["start_time", "end_time"]
    info.sel.side_effect = lambda *, parameters: Mock(
        values=[start if parameters == "start_time" else end],
    )
    return info


class ReportFrontMatterTests(unittest.TestCase):
    def test_cover_uses_midpoints_and_lists_missing_qa_tests_in_both_formats(self):
        with tempfile.TemporaryDirectory(prefix="atlas-cover-") as directory:
            export_report(
                {
                    "raw_file_format": "licel",
                    "plot_folder": directory,
                    "output_folder": directory,
                    "parent_folder": directory,
                    "scc_configuration_id": "665",
                    "loading_map": {"trg": "trigger_source"},
                },
                config_info={
                    "station_id": "run", "station_name": "OPAR",
                    "lidar_id": 191, "version_id": 223, "configuration_id": 754,
                },
                time_info={
                    "ray": time_info("2026-01-08T23:05:00Z", "2026-01-09T01:15:00Z"),
                    "tlc_north": time_info("2026-01-09T21:05:00Z", "2026-01-09T22:00:00Z"),
                    "tlc_east": time_info("2026-01-10T00:55:00Z", "2026-01-10T01:00:00Z"),
                    "pcb_p45": time_info("2026-01-10T22:00:00Z", "2026-01-10T23:00:00Z"),
                    "pcb_m45": time_info("2026-01-11T01:30:00Z", "2026-01-11T03:00:00Z"),
                    "drk_ray": time_info("2026-01-11T20:00:00Z", "2026-01-11T21:00:00Z"),
                    "trigger_source": time_info("2026-01-12T08:00:00Z", "2026-01-12T09:00:00Z"),
                },
            )
            target = next((Path(directory) / "reports").glob("*.html"))
            output = target.read_text(encoding="utf-8")
            document = Document(target.with_suffix(".docx"))

            title = "QA report for “run” station"
            self.assertIn(title, output)
            self.assertIn(title, [p.text for p in document.paragraphs])
            self.assertLess(output.index(title), output.index("Test report summary"))
            self.assertLess(output.index("Test report summary"), output.index("Channel Range Limits"))
            self.assertIn("Template V.0.1.2 released on 30.07.2025, issue: CARS", output)
            self.assertIn("ACTRIS Centre for Aerosol Remote Sensing", output)
            for instruction in report_front_matter.REVIEWER_INSTRUCTIONS:
                self.assertIn(instruction, output)
                self.assertIn(instruction, [p.text for p in document.paragraphs])

            self.assertEqual(
                [section.orientation for section in document.sections],
                [WD_ORIENT.PORTRAIT, WD_ORIENT.LANDSCAPE, WD_ORIENT.LANDSCAPE, WD_ORIENT.PORTRAIT],
            )
            self.assertTrue(all(section.start_type == WD_SECTION_START.NEW_PAGE
                                for section in document.sections[1:]))
            expected_values = [
                ["OPAR", "191", "223", "754"],
                ["yyyy.mm.dd", "2026.01.09", "2026.01.09", "2026.01.11", "not provided", "2026.01.12"],
                ["CARS", "01", date.today().strftime("%Y.%m.%d")],
            ]
            for css_name, table, values in zip(
                ("cover-system", "cover-tests", "cover-issue"), document.tables, expected_values,
            ):
                html_table = re.search(fr'<table class="{css_name}">(.*?)</table>', output, re.S)[1]
                self.assertEqual(re.findall(r"<td>(.*?)</td>", html_table, re.S)[1::2], values)
                self.assertEqual([row.cells[1].text for row in table.rows], values)

            appendix_html = output.split('<section class="cars-appendix"', 1)[1]
            appendix_images = re.findall(r'data:image/png;base64,([^"]+)', appendix_html)
            self.assertEqual(len(appendix_images), len(report_appendix.APPENDIX_PAGES))
            self.assertTrue(appendix_html.endswith("</section>\n</body></html>\n"))
            appendix_shapes = list(document.inline_shapes)[-len(appendix_images):]
            for html_image, shape, (path, description) in zip(
                appendix_images, appendix_shapes, report_appendix.APPENDIX_PAGES,
            ):
                self.assertEqual(base64.b64decode(html_image), path.read_bytes())
                self.assertEqual(shape._inline.docPr.get("descr"), description)
            self.assertTrue(document.paragraphs[-1].paragraph_format.page_break_before)


if __name__ == "__main__":
    unittest.main()
