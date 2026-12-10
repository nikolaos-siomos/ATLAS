"""Verify that Rayleigh display smoothing cannot change its normalization factor."""

import ast
from pathlib import Path
import unittest

import numpy as np


SOURCE = Path(__file__).resolve().parents[1] / "src" / "atlas_actris" / "visualizer"


def _read_function(filename, name):
    module = ast.parse((SOURCE / filename).read_text(encoding="utf-8"))
    return next(node for node in module.body if isinstance(node, ast.FunctionDef) and node.name == name)


class RayleighFitNormalizationTests(unittest.TestCase):
    def setUp(self):
        helpers = [_read_function("plot_utils.py", name)
                   for name in ("get_normalization_factor", "multiply_y_values")]
        self.scope = {"np": np}
        exec(compile(ast.Module(body=helpers, type_ignores=[]), "plot_utils.py", "exec"), self.scope)

    def test_plot_scales_the_smoothed_values_with_the_unsmoothed_factor(self):
        plot = _read_function("qa_test_rayleigh_fit.py", "generate_rayleigh_fit")
        normalization = [
            node for node in ast.walk(plot)
            if isinstance(node, ast.Assign)
            and isinstance(node.value, ast.Call)
            and isinstance(node.value.func, ast.Name)
            and node.value.func.id in ("get_normalization_factor", "multiply_y_values")
        ]
        self.assertEqual(len(normalization), 2)

        measured = np.array([4.0, 4.0, 4.0, 40.0, 40.0])
        molecular = np.array([2.0, 2.0, 2.0, 0.5, 0.5])
        weights = np.array([1.0, 1.0, 1.0]) / 3.0
        measured_smoothed = np.convolve(measured, weights, mode="same")
        errors = np.ones(5)
        self.scope.update(
            x_vals=np.array([5.5, 6.0, 6.5, 7.0, 7.5]), norm_region=(6.0, 7.0),
            y1_vals=measured, y2_vals=molecular, y1_vals_sm=measured_smoothed,
            y2_vals_sm=np.convolve(molecular, weights, mode="same"), y1_errs=errors,
        )
        exec(compile(ast.Module(body=normalization, type_ignores=[]),
                     "qa_test_rayleigh_fit.py", "exec"), self.scope)

        self.assertEqual(self.scope["coef"], 0.5)
        np.testing.assert_array_equal(self.scope["y1_vals_nrm"], 0.5 * measured_smoothed)
        np.testing.assert_array_equal(self.scope["y1_errs_nrm"], 0.5 * errors)

    def test_factor_uses_only_paired_finite_samples_inside_the_fit_window(self):
        factor = self.scope["get_normalization_factor"](
            np.array([4.0, 100.0, np.nan, 40.0]),
            np.array([2.0, np.nan, 5.0, 1.0]),
            np.array([6.0, 6.25, 6.5, 7.0]),
            (6.0, 7.0),
        )
        self.assertEqual(factor, 0.5)


if __name__ == "__main__":
    unittest.main()
