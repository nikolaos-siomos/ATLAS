"""Verify SCC configuration validity in the HTML and DOCX reports."""
from datetime import date
from pathlib import Path
import re
import sys
import tempfile
import unittest
from unittest.mock import Mock

from docx import Document
from docx.oxml.ns import qn
from PIL import Image, PngImagePlugin

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "atlas_actris"))
from utils.caller_utils import export_report
from visualizer import export_html as reports


class ReportValidityTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="atlas-validity-")
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)

    def save_plot(self, filename, qa_id, **metadata):
        info = PngImagePlugin.PngInfo()
        for key, value in dict(metadata, QA_test_ID=qa_id).items():
            info.add_text(key, value)
        with Image.new("RGB", (4, 4)) as image:
            image.save(self.folder / filename, pnginfo=info)

    @staticmethod
    def time_info(*end_times):
        metadata = Mock()
        metadata.parameters.values = ["filename", "start_time", "end_time"]
        metadata.sel.return_value.values = list(end_times)
        return metadata

    def test_both_report_formats_use_run_dates_and_id_from_config_file(self):
        self.save_plot(
            "station_222_20261231_192000_ray.png", "ray",
            atlas_channel_id="0532xcat", configuration_id="222", configuration_name="Day",
        )
        export_report(
            {
                "raw_file_format": "licel",
                "scc_configuration_id": "111",
                "plot_folder": str(self.folder),
                "output_folder": str(self.folder),
                "parent_folder": str(self.folder),
            },
            config_info={"configuration_id": 754, "configuration_name": "Marley_v1_night-time"},
            time_info={
                "ray": self.time_info("2026-01-08T19:00:00"),
                "pcb_p45": self.time_info("2026-01-09T12:00:00"),
                "tlc_north": self.time_info("2026-01-09T13:00:00"),
                "drk_tlc": self.time_info("2026-01-09T23:30:00-01:00", None),
            },
        )

        target = next((self.folder / "reports").glob("*.html"))
        output = target.read_text(encoding="utf-8")
        heading = reports.CONFIGURATION_VALIDITY_TITLE
        validity_pos = output.index(heading)
        self.assertLess(output.index("Polarization Correction Parameters"), validity_pos)
        self.assertLess(validity_pos, output.index("<h1>Quicklooks"))
        validity_html = output[validity_pos:output.index("</table>", validity_pos)]
        self.assertIn('colspan="2"', validity_html)
        self.assertEqual(
            re.findall(r"<td[^>]*>([^<]*)</td>", validity_html)[-5:],
            ["754", "2026.01.10", "2027.01.09", "Nighttime", ""],
        )

        document = Document(target.with_suffix(".docx"))
        table = document.tables[-1]
        self.assertEqual(table.cell(0, 1).text, "Configuration Validity")
        self.assertEqual(table.cell(0, 1)._tc.grid_span, 2)
        self.assertEqual(table.cell(0, 4).text, "Reason for validity end")
        self.assertEqual(
            [cell.text for cell in table.rows[3].cells],
            ["754", "2026.01.10", "2027.01.09", "Nighttime", ""],
        )
        self.assertIn(heading, "".join(table._tbl.getprevious().itertext()))
        for paragraph in (table._tbl.getprevious().getprevious(), table._tbl.getnext()):
            breaks = paragraph.findall(".//" + qn("w:br"))
            self.assertTrue(any(br.get(qn("w:type")) == "page" for br in breaks))

    def test_recognizes_period_names_and_leaves_unclear_configurations_blank(self):
        for name, period in [
            ("Day", "Daytime"), ("Daytime", "Daytime"), ("Lidar_day-time", "Daytime"),
            ("Nighttime", "Nighttime"), ("MarleyNightTime", "Nighttime"),
            ("Night", "Nighttime"), ("Lidar_NIGHT_TIME", "Nighttime"),
            ("Monday", ""), ("Daytime and Nighttime", ""), ("All-weather", ""),
        ]:
            with self.subTest(name=name):
                self.assertEqual(reports._configuration_period(name), period)

    def test_validity_year_handles_leap_days_and_missing_dates(self):
        cases = [
            (date(2028, 2, 29), "2028.02.29", "2029.02.28"),
            (date(2027, 3, 1), "2027.03.01", "2028.02.29"),
            (None, "", ""),
        ]
        for start_date, start, end in cases:
            with self.subTest(start_date=start_date):
                data = {"configuration_validity": {"start_date": start_date}}
                row = reports._configuration_validity_rows(data)[-1]
                self.assertEqual([cell[0] for cell in row[1:]], [start, end, "", ""])

    def test_report_from_archived_plots_uses_recognized_acquisition_dates(self):
        self.save_plot(
            "station_754_20260109_192000_ray.png", "ray",
            atlas_channel_id="0532xcat", configuration_id="754", configuration_name="Day",
        )
        self.save_plot("station_754_20260110_192000_drk_tlc.png", "drk_tlc")
        self.save_plot("station_754_20280214_192000_other.png", "unknown")
        data = reports._collect_report_data(str(self.folder))
        row = reports._configuration_validity_rows(data)[-1]
        self.assertEqual([cell[0] for cell in row], ["754", "2026.01.10", "2027.01.09", "Daytime", ""])


if __name__ == "__main__":
    unittest.main()
