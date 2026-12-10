"""Verify dark-plot bounds without importing format-specific lidar readers."""
import ast
from pathlib import Path
import unittest
from unittest.mock import Mock

import numpy as np
try:
    import xarray as xr
except ImportError:
    xr = None


SOURCE = Path(__file__).resolve().parents[1] / "src/atlas_actris/visualizer"


class DarkFarRangeTests(unittest.TestCase):
    def setUp(self):
        self.warning = Mock()
        self.scope = {"np": np, "CustomWarning": self.warning}
        functions_by_file = {
            "qa_test_dark.py": {"extract_arrays", "_to_numpy", "_resolve_far_range_region",
                                "_coordinate_window_indices", "pretrig_lims",
                                "region_extrema", "calculate_statistics"},
            "plot_dark.py": {"collect_stats"},
        }
        for filename, names in functions_by_file.items():
            path = SOURCE / filename
            tree = ast.parse(path.read_text(encoding="utf-8"))
            functions = [node for node in tree.body
                         if isinstance(node, ast.FunctionDef) and node.name in names]
            module = ast.Module(body=functions, type_ignores=[])
            exec(compile(module, str(path), "exec"), self.scope)

    def test_auto_window_uses_plotted_coordinate_and_rounds_down(self):
        settings = [25.0, None]
        for top, expected_lower in ((20.175, 18.0), (4.001, 2.0), (25.0, 23.0)):
            with self.subTest(top=top):
                axis = np.r_[np.linspace(0.0, top, 301), np.nan]
                region = self.scope["_resolve_far_range_region"](axis, settings)
                self.assertEqual(region, [expected_lower, top])
                self.assertGreaterEqual(top - region[0], 2.0)

                bins = np.arange(axis.size)
                signal = np.zeros((2, axis.size))
                bin_lims, plot_lims, _ = self.scope["pretrig_lims"](
                    signal, bins, axis, zero_bin=0, region=region
                )
                self.assertLess(bin_lims[0], bin_lims[1])
                self.assertGreaterEqual(plot_lims[0], expected_lower)
                self.assertEqual(plot_lims[1], top)
                self.assertEqual(settings, [25.0, None])

    def test_profiles_spanning_at_most_four_km_use_zero_as_lower_limit(self):
        resolve = self.scope["_resolve_far_range_region"]
        for start, top in ((0.0, 2.175), (0.0, 4.0), (2.5, 6.5)):
            with self.subTest(start=start, top=top):
                axis = np.linspace(start, top, 301)
                self.assertEqual(resolve(axis, [25.0, None]), [0.0, top])

    def test_long_profile_and_explicit_limits_keep_configured_lower_limit(self):
        axis = np.linspace(2.0, 40.0, 301)
        resolve = self.scope["_resolve_far_range_region"]
        self.assertEqual(resolve(axis, [25.0, None]), [25.0, 40.0])
        self.assertEqual(resolve(axis, [12.0, 14.0]), [12.0, 14.0])

    def test_sparse_profile_uses_at_least_two_bins(self):
        axis = np.array([4.75, 12.1])
        region = self.scope["_resolve_far_range_region"](axis, [25.0, None])
        self.assertEqual(region, [4.0, 12.1])

    @unittest.skipIf(xr is None, "Requires xarray.")
    def test_far_range_ends_at_the_short_channels_last_recorded_bin(self):
        bins = np.arange(16000)
        ranges_km = xr.DataArray(
            (bins[np.newaxis, :] + 0.5) * 0.00375,
            dims=("channel", "bins"),
            coords={"channel": ["short"], "bins": bins},
        )
        signal = xr.zeros_like(ranges_km).expand_dims(time=[0])
        data = {"drk": {"range": ranges_km, "profile": signal, "profile_mean": signal,
                        "background": signal.isel(bins=0, drop=True)}}
        y, x, _ = self.scope["extract_arrays"](
            {"channel": "short"}, "drk", data, {"vertical_scale": "range"},
            {"averaging_period": "raw"}, n_bins=8192,
        )
        self.assertEqual(y["bc"].sizes["bins"], 8192)
        region = self.scope["_resolve_far_range_region"](x["bc"], [25.0, None])
        self.assertEqual(region, [25.0, ranges_km.isel(bins=8191).item()])

    def test_missing_statistics_display_as_unavailable(self):
        stats = self.scope["calculate_statistics"](
            av=np.empty((2, 0)), ra=np.empty(0), bc=np.empty((2, 0)),
            ranges=np.empty(0), all_shots_ch=100, n_raw_profiles=2,
        )
        self.warning.assert_called_once()
        _, values = self.scope["collect_stats"]({
            "channel_mode": "a", "vertical_scale": "height_asl",
            "averaging_period": "raw", "stats_range": [5.0, 15.0], **stats,
        })
        self.assertEqual(values, ["5.0 - 15.0"] + ["N/A"] * 6)
