"""Verify dark smoothing with spikes and mixed-length profiles."""

import ast
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.ndimage import uniform_filter1d

try:
    import xarray as xr
except ImportError:
    xr = None


SOURCE = Path(__file__).resolve().parents[1] / "src" / "atlas_actris"


class DarkSmoothingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        source = SOURCE / "utils" / "signal_utils.py"
        tree = ast.parse(source.read_text(encoding="utf-8"))
        helper_names = {
            "_dark_smoothing_outliers", "_rolling_mean_at_finite_bins", "_rolling_mean_in_meters",
        }
        helpers = [node for node in tree.body
                   if isinstance(node, ast.FunctionDef) and node.name in helper_names]
        cls.scope = {"np": np, "uniform_filter1d": uniform_filter1d}
        exec(compile(ast.Module(body=helpers, type_ignores=[]), str(source), "exec"), cls.scope)

    def test_mask_is_per_channel_and_excludes_the_protected_range(self):
        values = np.array([
            [1000, 9, 11, 11, 11, 9, 11, 20, np.nan],
            [-1000, -21, -20, -19, -21, -19, -20, -30, -20],
            [1000, 5, 5, 5, 5, 5, 5, 50, np.nan],
            [1000, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 50, np.nan],
        ]).T[np.newaxis, :, :]
        eligible = np.ones_like(values, dtype=bool)
        eligible[:, 0, :] = False

        mask = self.scope["_dark_smoothing_outliers"](values, eligible, axis=1, sigma_cutoff=4.0)
        np.testing.assert_array_equal(np.argwhere(mask), [[0, 7, 0], [0, 7, 1], [0, 7, 2]])

    def test_rolling_mean_preserves_short_channel_padding(self):
        values = np.full((1, 16000, 2), 8.0)
        values[0, :8192, 0] = 4.0
        values[0, 8191, 0] = 10000.0
        values[0, 8192:, 0] = np.nan
        values[0, 7800, 0] = np.nan
        valid = np.isfinite(values)
        valid[0, 8191, 0] = False

        smoothed = self.scope["_rolling_mean_in_meters"](
            values, valid, np.array([3.75, 7.5]), axis=1, window_m=2000.0,
        )
        self.assertEqual(smoothed[0, 8191, 0], 4.0)
        self.assertTrue(np.isnan(smoothed[0, 8192:, 0]).all())
        self.assertTrue(np.isnan(smoothed[0, 7800, 0]))
        np.testing.assert_array_equal(smoothed[0, 8192:, 1], 8.0)

    def test_meter_window_is_centered_and_converted_per_channel(self):
        values = np.zeros((1, 1600, 2))
        values[0, 800, :] = 1.0
        smoothed = self.scope["_rolling_mean_in_meters"](
            values, np.isfinite(values), np.array([3.75, 7.5]), axis=1, window_m=2000.0,
        )

        np.testing.assert_allclose(smoothed[0, 800], [1 / 533, 1 / 267])
        np.testing.assert_array_equal(np.flatnonzero(smoothed[0, :, 0]), np.arange(534, 1067))
        np.testing.assert_array_equal(np.flatnonzero(smoothed[0, :, 1]), np.arange(667, 934))

    @unittest.skipIf(xr is None, "Requires xarray.")
    def test_dark_stage_keeps_spike_out_of_the_short_channels_background_window(self):
        sys.path.insert(0, str(SOURCE))
        self.addCleanup(sys.path.remove, str(SOURCE))
        from processor.signal_processing import compute_smoothing_dark

        bins = np.arange(16000)
        channels = ["short", "long"]
        span = np.column_stack((bins * 3.75, bins * 7.5))
        ranges = xr.DataArray(span, dims=("bins", "channel"), coords={"bins": bins, "channel": channels})
        channel_info = xr.DataArray(
            [[7.5, 3.75]], dims=("parameters", "channel"),
            coords={"parameters": ["range_resolution"], "channel": channels[::-1]},
        )
        baseline = np.stack((10 + (-1.0)**bins, -50 + (-1.0)**bins), axis=-1)
        baseline[8192:, 0] = np.nan
        baseline[20, 0] = 100.0
        clean = xr.DataArray(
            baseline[np.newaxis], dims=("time", "bins", "channel"),
            coords={"time": [0], "bins": bins, "channel": channels},
        )
        spiky = clean.copy(deep=True)
        spiky.loc[{"bins": 8191, "channel": "short"}] = 10000.0

        def smooth(profile):
            return compute_smoothing_dark({}, {
                "range": {"drk": ranges},
                "channel_info": {"drk": channel_info},
                "profile_mean": {"drk": profile, "ray": clean},
            })["profile_mean"]

        result = smooth(spiky)
        smoothed = result["drk"]
        self.assertEqual(smoothed.dims, spiky.dims)
        xr.testing.assert_identical(result["ray"], clean)
        xr.testing.assert_equal(smoothed.sel(channel="short").isel(bins=slice(0, 534)),
                                spiky.sel(channel="short").isel(bins=slice(0, 534)))
        np.testing.assert_allclose(
            smoothed.sel(channel="short").isel(bins=slice(6999, 8192)),
            smooth(clean)["drk"].sel(channel="short").isel(bins=slice(6999, 8192)),
            atol=0.005,
        )
        self.assertTrue(smoothed.sel(channel="short").isel(bins=slice(8192, None)).isnull().all().item())


if __name__ == "__main__":
    unittest.main()
