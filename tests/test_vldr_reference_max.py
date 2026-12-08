"""NumPy regressions for the normal and VLDR quicklook color limits."""
import ast
import sys
import unittest
from pathlib import Path
from types import ModuleType
from unittest.mock import patch
import numpy as np

SOURCE = Path(__file__).resolve().parents[1]/"src"/"atlas_actris"
sys.path.insert(0, str(SOURCE))


def load_functions(path, names, namespace):
    tree = ast.parse(path.read_text())
    functions = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name in names]
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), namespace)


class VLDRReferenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scope = {"np": np}
        load_functions(SOURCE/"visualizer"/"smoothing.py",
                       {"quicklook_normalization_max", "_temporal_reference_max",
                        "_as_odd_window", "_coord_step", "_limits_to_slice"}, cls.scope)
        load_functions(SOURCE/"visualizer"/"plot_vldr.py",
                       {"vldr_reference_max", "_manual_y_lims", "_safe_positive_vmin", "_safe_vldr_color_limits"}, cls.scope)
        load_functions(SOURCE/"visualizer"/"generate_quicklook_axis.py",
                       {"normalize_quicklook_y", "max_quicklook_y", "get_quicklook_y_limits"}, cls.scope)
        load_functions(SOURCE/"visualizer"/"plot_quicklook.py", {"prepare_quicklook_data"}, cls.scope)

    def setUp(self):
        self.x = np.arange(101)*.1
        self.y = np.full((100, 101), .05)
        self.y[0, 20] = 1.05
        self.y[:, 80] = 1000.  # Outside y_max_zone: must not set the scale.
        self.settings = dict(y_lims=[], y_max_zone=[1., 3.], smoothing_window=.5,
                             smoothing_range=[0., 10.], smooth=False)

    def maximum(self, values=None, settings=None):
        return self.scope["vldr_reference_max"](self.y if values is None else values,
                                                self.x, self.settings if settings is None else settings)

    def limits(self, values=None, settings=None):
        return self.scope["_safe_vldr_color_limits"](self.y if values is None else values,
                                                     self.x, self.settings if settings is None else settings)

    def test_spike_is_smoothed_vertically_before_temporal_statistics(self):
        spike_after_smoothing = 1. / 5
        expected = .05 + spike_after_smoothing * (.01 + 2. * np.sqrt(.01 * .99))
        self.assertAlmostEqual(self.maximum(), expected)
        self.assertEqual(self.y[0, 20], 1.05)
        self.assertAlmostEqual(self.limits()[1], expected)
        self.assertEqual(self.limits()[0], 0.)

    def test_smoothing_windows_include_neighbors_outside_the_zone(self):
        values = np.full((2, self.x.size), .05)
        values[0, 22] = 1.05
        settings = dict(self.settings, y_max_zone=[2., 2.])
        self.assertAlmostEqual(self.maximum(values=values, settings=settings), .35)

    def test_variable_reference_windows_follow_same_vertical_smoothing(self):
        settings = dict(self.settings, smoothing_window=[.5, .5])
        self.assertAlmostEqual(self.maximum(settings=settings), self.maximum())

    def test_reference_does_not_depend_on_display_smoothing_flag(self):
        smoothed = dict(self.settings, smooth=True)
        self.assertEqual(self.maximum(settings=smoothed), self.maximum())

    def test_normal_plot_uses_reference_from_before_display_smoothing(self):
        expected = self.maximum()
        displayed = np.full_like(self.y, expected)
        args = dict(self.settings, _quicklook_y_max=expected)
        _, _, normalized = self.scope["prepare_quicklook_data"](
            np.arange(self.y.shape[0]), self.x, displayed, args
        )
        np.testing.assert_allclose(normalized, 1.)
        self.assertEqual(self.scope["get_quicklook_y_limits"](normalized, self.x, [], False)[1], 1.)

    def test_normal_plot_without_cached_limit_uses_same_statistics(self):
        module = ModuleType("visualizer.smoothing")
        module.quicklook_normalization_max = self.scope["quicklook_normalization_max"]
        with patch.dict(sys.modules, {module.__name__: module}):
            _, _, normalized = self.scope["prepare_quicklook_data"](
                np.arange(self.y.shape[0]), self.x, self.y, self.settings
            )
        np.testing.assert_allclose(normalized, self.y / self.maximum())

    def test_maximum_is_taken_after_combining_profiles_and_ignoring_nonfinite_data(self):
        x = np.array([1., 2., 3., 80.])
        values = np.array([[1., 5., np.nan, 1000.],
                           [3., 5., np.nan, 1000.],
                           [np.nan, np.inf, np.nan, 1000.]])
        self.assertEqual(self.scope["vldr_reference_max"](values, x, self.settings), 5.)

    def test_explicit_color_limits_override_automatic_reference(self):
        self.assertEqual(self.limits(settings=dict(self.settings, y_lims=[-.1, .5])), (-.1, .5))

    def test_cached_raw_reference_is_reused_without_resmoothing_display(self):
        settings = dict(self.settings, _vldr_reference_max=.25)
        with patch.dict(self.scope, {"vldr_reference_max": lambda *args: self.fail("Reference recomputed")}):
            self.assertEqual(self.limits(values=np.full_like(self.y, 99.), settings=settings), (0., .25))

    def test_invalid_cached_reference_goes_directly_to_one(self):
        for value in (0., -1., np.nan, np.inf, None, "invalid"):
            with self.subTest(value=value):
                self.assertEqual(self.limits(settings=dict(self.settings, _vldr_reference_max=value)), (0., 1.))

    def test_no_full_data_percentile_fallback(self):
        data = np.full_like(self.y, np.nan)
        data[:, 80:] = 1000.  # Large finite data outside reference zone.
        self.assertEqual(self.limits(values=data), (0., 1.))

    def test_nan_zero_and_negative_references_fall_back_to_one(self):
        for value in (np.nan, 0., -.1):
            with self.subTest(value=value):
                self.assertEqual(self.limits(values=np.full_like(self.y, value)), (0., 1.))

    def test_out_of_bounds_zone_falls_back_to_one(self):
        self.assertEqual(self.limits(settings=dict(self.settings, y_max_zone=[20., 30.])), (0., 1.))

    def test_direct_reference_caller_can_omit_smoothing_settings(self):
        settings = {"y_max_zone": [1., 3.]}
        self.assertEqual(self.scope["vldr_reference_max"](np.array([[.2]]), np.array([1.]), settings), .2)

    def test_log_scaling_keeps_positive_lower_limit(self):
        lower, upper = self.limits(settings=dict(self.settings, use_log_y_scale=True))
        self.assertGreater(lower, 0.)
        self.assertLess(lower, upper)
        self.assertAlmostEqual(upper, self.maximum())


if __name__ == "__main__":
    unittest.main()
