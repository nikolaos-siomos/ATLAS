"""Verify that pair metadata uses regional signals and their propagated errors."""
import ast
from pathlib import Path
import sys
import unittest

import numpy as np

try:
    import xarray as xr
except ImportError:
    xr = None


SOURCE = Path(__file__).resolve().parents[1] / "src"
sys.path.insert(0, str(SOURCE / "atlas_actris"))


class RegionalReductionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        source = SOURCE / "atlas_actris/processor/pol_cal_calculations.py"
        tree = ast.parse(source.read_text(encoding="utf-8"))
        names = {"_regional_signal_means", "_epsilon_error", "_quotient_uncertainty"}
        functions = [node for node in tree.body
                     if isinstance(node, ast.FunctionDef) and node.name in names]
        cls.scope = {"np": np}
        exec(compile(ast.Module(body=functions, type_ignores=[]), str(source), "exec"), cls.scope)

    def reduce(self, r, t, z_r, z_t, reference=None, fallback=False):
        r, t, z_r, z_t = (np.array(values, dtype=float) for values in (r, t, z_r, z_t))
        ref_r, ref_t = (r, t) if reference is None else reference
        return self.scope["_regional_signal_means"](
            r, t, np.ones_like(r), np.ones_like(t), z_r, z_t,
            np.asarray(ref_r), np.asarray(ref_t),
            lower=0, upper=2, fallback_to_signal=fallback,
        )

    def test_zero_transmitted_bin_is_averaged_and_missing_samples_are_paired(self):
        r, t, u_r, u_t = self.reduce([100, 100, 999], [0, 2, np.nan], [0, 1, 2], [0, 1, 2])
        self.assertEqual(r / t, 100)
        np.testing.assert_allclose([u_r, u_t], np.full(2, 1 / np.sqrt(2)))

    def test_interpolated_samples_use_native_transmitted_error_weights(self):
        r, t, u_r, u_t = self.reduce([3, 5, 7], [2, 4], [0, 1, 2], [0, 2])
        np.testing.assert_allclose([r, t, u_r, u_t], [5, 3, 1 / np.sqrt(3), 1 / np.sqrt(2)])

    def test_missing_model_support_can_leave_measured_ratio_available(self):
        reference = ([np.nan, np.nan], [1, 2])
        result = self.reduce([3, 5], [2, 4], [0, 1], [0, 1], reference)
        self.assertTrue(np.all(np.isnan(result)))
        result = self.reduce([3, 5], [2, 4], [0, 1], [0, 1], reference, fallback=True)
        np.testing.assert_allclose(result[:2], [4, 3])

    def test_propagation_at_zero_numerator_and_epsilon_derivative(self):
        self.assertEqual(self.scope["_quotient_uncertainty"](0, 2, 4, 1), 0.5)

        def epsilon(p, m):
            return np.rad2deg(0.5 * np.arcsin((np.sqrt(p) - np.sqrt(m)) /
                                              (np.sqrt(p) + np.sqrt(m))))

        p, m, dp, dm = 3.0, 5.0, 0.2, 0.3
        h = 1e-5
        expected = np.hypot(
            dp * (epsilon(p + h, m) - epsilon(p - h, m)) / (2 * h),
            dm * (epsilon(p, m + h) - epsilon(p, m - h)) / (2 * h),
        )
        self.assertAlmostEqual(self.scope["_epsilon_error"](p, m, dp, dm), expected)


class CalibrationRecipeTests(unittest.TestCase):
    def test_gain_ratio_mean_stage_precedes_calibration_and_is_exportable(self):
        from utils.cookbook import collect_stages, recipes

        entry = ("gain_ratio_generated_mean", "gain_ratio_mean")
        calibration = ("calibration_factor_generated", "calibration_factor")
        stages = recipes["pol_cal"]
        self.assertLess(stages.index(entry), stages.index(calibration))
        self.assertIn(("gain_ratio_generated", "gain_ratio"), stages)
        self.assertIn(entry[0], collect_stages())


@unittest.skipIf(xr is None, "Requires xarray")
class RegionalStageTests(unittest.TestCase):
    def test_existing_stages_store_profiles_and_new_scalars(self):
        from processor import pol_cal_calculations as pol

        channels = ["0355xcpr", "0355xppt"]

        def profile(r, t):
            return xr.DataArray([r, t], dims=("channel", "bins"),
                                coords={"channel": channels, "bins": [0, 1, 2]})

        profiles = {
            "pcb_p45": profile([100., 100., 900.], [0., 1., 9.]),
            "pcb_m45": profile([70., 70., 630.], [0., 1., 9.]),
            "ray": profile([1., 4., 9.], [100., 200., 300.]),
        }
        coordinates = profile([4000., 4500., 5000.], [4000., 4500., 5000.])
        pair = xr.DataArray([[channels[0]], [channels[1]], [2.], [2.]],
                            dims=("parameters", "pair"),
                            coords={"parameters": ["ch_r", "ch_t", "K", "R_to_T_transmission_ratio"],
                                    "pair": [0]})
        gh = xr.DataArray([[1., 1.], [-1., 1.]], dims=("parameters", "channel"),
                          coords={"parameters": ["G", "H"], "channel": channels})
        samples = {
            key: xr.concat([value * profile([0.5] * 3, [1.] * 3),
                            value * profile([1.5] * 3, [1.] * 3)], dim="time")
            .assign_coords(time=[i * 2, i * 2 + 1])
            for i, (key, value) in enumerate(profiles.items())
        }
        data = {
            "profile": samples,
            "profile_error": {key: xr.ones_like(value) for key, value in samples.items()},
            "profile_mean": profiles,
            "profile_error_mean": {key: xr.ones_like(value) for key, value in profiles.items()},
            "range": {key: coordinates for key in profiles},
            "channel_info": {key: gh for key in profiles},
            "pol_cal_info": {key: pair for key in profiles},
            "pol_cal_ratio_mean": {},
            "pol_cal_ratio_error_mean": {},
            "molecular": {"ray": profile([4., 8., np.nan], [1000., 2000., np.nan])},
        }
        settings = {"caller_info": {"vertical_scale": "range"},
                    "settings_info": {"pcb": {"calibration_region": [4., 5.],
                                               "rayleigh_region": [4., 5.]}}}
        data = pol.compute_mldr(settings, data)
        mean_gain = pol.compute_mean_gain_ratio(settings, data)
        data = pol.compute_gain_ratio(settings, mean_gain)
        pair_id = pol.make_ratio_id(*channels, "g")
        self.assertNotIn("pcb", data["pol_cal_ratio"])
        ratio = data["pol_cal_ratio"]["pcb_p45"].sel(pair=pair_id)
        np.testing.assert_allclose(ratio, [[np.nan, 50., 50.], [np.nan, 150., 150.]])
        self.assertEqual(ratio.time.values.tolist(), [0, 1])
        self.assertEqual(data["pol_cal_ratio"]["pcb_m45"].time.values.tolist(), [2, 3])
        xr.testing.assert_identical(
            pol.compute_calibration_factor(settings, mean_gain)["pol_cal_info"]["pcb"],
            pol.compute_calibration_factor(settings, data)["pol_cal_info"]["pcb"],
        )
        for stage in (pol.compute_calibration_factor, pol.compute_mean_calibrated_ratio,
                      pol.compute_mean_vldr):
            data = stage(settings, data)

        def info(key, product, field="mean"):
            pair_id = pol.make_ratio_id(*channels, product)
            return data["pol_cal_info"][key].sel(pair=pair_id, parameters=field).item()

        self.assertAlmostEqual(info("pcb_p45", "g"), 110.)
        self.assertAlmostEqual(info("pcb_m45", "g"), 77.)
        eta = np.sqrt(110. * 77.) / 4.
        self.assertAlmostEqual(info("pcb", "e"), eta)
        self.assertEqual(info("pcb", "e", "scalar_method"), "ratio_of_regional_mean_signals")
        np.testing.assert_allclose(data["pol_cal_ratio_mean"]["pcb"].sel(pair=pair_id),
                                   [np.nan, np.sqrt(7000.), np.sqrt(7000.)])

        expected_vldr = (5. / 300.) / eta
        self.assertAlmostEqual(info("ray", "d"), expected_vldr)
        self.assertAlmostEqual(info("ray", "v"), expected_vldr)
        mldr = data["molecular_info"]["ray"].sel(parameters="mean").item()
        self.assertAlmostEqual(mldr, 0.004)
        self.assertAlmostEqual(info("ray", "v", "vldr_residual"),
                               (expected_vldr - mldr) / (1 - expected_vldr * mldr))
        vldr_error = info("ray", "v", "sem")
        self.assertGreater(vldr_error, 0.)
        self.assertAlmostEqual(info("ray", "v", "vldr_residual_sem"),
                               vldr_error * (1 - mldr**2) / (1 - expected_vldr * mldr)**2)
