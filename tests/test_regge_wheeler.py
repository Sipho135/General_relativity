import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from general_relativity.visualization.regge_wheeler import export_result
from general_relativity.solvers.regge_wheeler import (evolve_wave, free_wave_convergence,
                          radius_from_tortoise, regge_wheeler_potential, solve_regge_wheeler)


class ReggeWheelerTests(unittest.TestCase):
    def test_tortoise_inversion(self):
        x = np.array([-10, -2, 0, 5, 20, 100], dtype=float)
        for mass in (1, 2):
            radius = radius_from_tortoise(x, mass)
            reconstructed = radius + 2*mass*np.log(radius/(2*mass)-1)
            np.testing.assert_allclose(reconstructed, x, atol=1e-10)

    def test_potential_matches_known_value_and_vanishes_at_extremes(self):
        # r=3M, M=1, ell=2: V=(1/3)*(6/9-6/27)=4/27.
        x = 3 + 2*np.log(0.5)
        self.assertAlmostEqual(float(regge_wheeler_potential(x)), 4/27)
        self.assertLess(float(regge_wheeler_potential(-500)), 1e-50)
        self.assertLess(float(regge_wheeler_potential(1e5)), 1e-8)
        self.assertTrue(np.isfinite(regge_wheeler_potential(np.linspace(-1000, 1000, 100))).all())

    def test_mass_rescaling_of_potential(self):
        x = np.linspace(-30, 60, 101)
        np.testing.assert_allclose(regge_wheeler_potential(2*x, mass=2),
                                   regge_wheeler_potential(x)/4, atol=1e-14)

    def test_zero_initial_data_remain_zero(self):
        result = solve_regge_wheeler(amplitude=0, duration=2)
        self.assertFalse(np.any(result.waveform))
        self.assertFalse(np.any(result.snapshots))
        self.assertEqual(result.times[-1], 2)

    def test_free_wave_converges_at_second_order(self):
        report = free_wave_convergence()
        for order in report["observed_order"]:
            self.assertGreater(order, 1.9)
            self.assertLess(order, 2.1)

    def test_positive_potential_has_restoring_sign(self):
        x = np.linspace(-10, 10, 201)
        result = evolve_wave(x, np.ones_like(x), np.ones_like(x), np.zeros_like(x),
                             dt=0.04, duration=1, observer=0)
        self.assertAlmostEqual(result.waveform[-1], np.cos(1), delta=1e-4)

    def test_outgoing_boundaries_release_a_free_pulse(self):
        x = np.linspace(-10, 10, 401)
        field = np.exp(-0.5*(x/0.7)**2)
        result = evolve_wave(x, np.zeros_like(x), field, x/0.7**2*field,
                             dt=0.025, duration=25, observer=0, snapshot_stride=1000)
        self.assertLess(np.max(np.abs(result.snapshots[-1])), 0.002)

    def test_schwarzschild_evolution_is_finite_and_linear(self):
        first = solve_regge_wheeler(duration=60, dx=0.4, amplitude=0.01)
        second = solve_regge_wheeler(duration=60, dx=0.4, amplitude=0.02)
        self.assertTrue(np.isfinite(first.snapshots).all())
        self.assertGreater(np.max(np.abs(first.waveform)), 1e-6)
        np.testing.assert_allclose(second.waveform, 2*first.waveform, atol=1e-14)

    def test_schwarzschild_waveform_self_converges(self):
        coarse, medium, fine = [solve_regge_wheeler(dx=dx, duration=120)
                                for dx in (0.4, 0.2, 0.1)]
        medium_values = np.interp(coarse.times, medium.times, medium.waveform)
        fine_values = np.interp(coarse.times, fine.times, fine.waveform)
        difference1 = np.linalg.norm(coarse.waveform-medium_values)
        difference2 = np.linalg.norm(medium_values-fine_values)
        self.assertGreater(difference1/difference2, 3.7)
        self.assertLess(difference1/difference2, 4.3)

    def test_invalid_inputs_and_unstable_timestep_are_rejected(self):
        for parameters in ({"mass": 0}, {"ell": 1}, {"width": 0}, {"dx": 0},
                           {"observer": 300}, {"dt": 2}, {"dt": np.nan}, {"direction": "bad"}):
            with self.subTest(parameters=parameters), self.assertRaises(ValueError):
                solve_regge_wheeler(duration=4, **parameters)
        for duration in (0, -1, np.nan, np.inf):
            with self.subTest(duration=duration), self.assertRaises(ValueError):
                solve_regge_wheeler(duration=duration)

    def test_exports_include_data_metadata_and_plot(self):
        result = solve_regge_wheeler(duration=2, dx=0.5)
        with tempfile.TemporaryDirectory() as directory:
            output = export_result(result, directory, {"mass": 1, "ell": 2, "observer": 50})
            expected = {"waveform.csv", "potential.csv", "snapshots.npz", "run.json", "diagnostics.png"}
            self.assertEqual({path.name for path in output.iterdir()}, expected)
            data = np.loadtxt(output/"waveform.csv", delimiter=",", skiprows=1)
            np.testing.assert_allclose(data[:, 0], result.times)
            np.testing.assert_allclose(data[:, 1], result.waveform)
            with np.load(output/"snapshots.npz") as snapshots:
                np.testing.assert_allclose(snapshots["psi"], result.snapshots)
            manifest = json.loads((Path(directory)/"run.json").read_text())
            self.assertEqual(manifest["actual_dt"], result.dt)


if __name__ == "__main__":
    unittest.main()
