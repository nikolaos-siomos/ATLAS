"""Verify that the report exposes configured background and trigger settings."""
import io
from pathlib import Path
import re
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src" / "atlas_actris"))
from visualizer import export_html as reports


class ReportTriggeringTests(unittest.TestCase):
    def test_far_field_background_and_trigger_values_in_both_report_formats(self):
        channel = "0532xcar"
        metadata = {
            "atlas_channel_id": channel,
            "scc_channel_id": "4218",
            "zero_bin": "2",
            "range_resolution": "3.75",
            "background_low_bin": "7000",
            "background_high_bin": "8000",
        }
        data = {"qck_ray": {channel: metadata}}
        background_row = [channel, "4218", "7000", "8000", "Far Field", "26250", "30000"]
        self.assertEqual(reports._background_table_rows(data, False, False), [background_row])
        self.assertEqual(reports._limit_table_rows(data, False, False)[0][5:7], ["0", "50.0"])

        background_html = io.StringIO()
        reports.channel_background_table(background_html, data, False, False)
        cells = re.findall(r"<td[^>]*>([^<]*)</td>", background_html.getvalue())
        self.assertEqual(cells[-7:], background_row)

        trigger_html = io.StringIO()
        reports.channel_limit_table(trigger_html, data, False, False)
        cells = re.findall(r"<td[^>]*>([^<]*)</td>", trigger_html.getvalue())
        self.assertEqual(cells[-12:][5:7], ["0", "50.0"])
        self.assertNotIn("background_mode", metadata)

    def test_background_mode_uses_the_configured_window(self):
        base = {"zero_bin": "-70", "range_resolution": "7.5"}
        cases = [
            (25, 55, "Pre-Trigger", 25, 55),
            (15000, 16000, "Far Field", 112500, 120000),
        ]
        for low, high, mode, expected_low, expected_high in cases:
            with self.subTest(mode=mode):
                result = reports._copy_meta_with_triggering(
                    dict(base, background_low_bin=low, background_high_bin=high)
                )
                self.assertEqual(result["background_mode"], mode)
                self.assertEqual(result["background_low"], expected_low)
                self.assertEqual(result["background_high"], expected_high)
                self.assertEqual(result["first_signal_rangebin"], 70)
                self.assertEqual(result["trigger_delay"], 0.0)

    def test_missing_background_metadata_does_not_hide_trigger_settings(self):
        result = reports._copy_meta_with_triggering({"zero_bin": "0"})
        self.assertEqual(result["first_signal_rangebin"], 0)
        self.assertEqual(result["trigger_delay"], 0.0)
        self.assertNotIn("background_mode", result)


if __name__ == "__main__":
    unittest.main()
