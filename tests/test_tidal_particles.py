import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from PIL import Image

from general_relativity.models.inspiral import quadrupole_inspiral
from general_relativity.solvers.tidal_response import (integrate_response, linear_displacement,
                                                      ring_positions, strain_tensor)
from general_relativity.visualization.tidal_particles import export_model


class TidalParticleTests(unittest.TestCase):
    def test_energy_loss_matches_quadrupole_luminosity(self):
        wave = quadrupole_inspiral()
        mu, mass = 0.25, 1.0
        energy = -mu*mass/(2*wave.separation)
        loss = -np.gradient(energy, wave.time, edge_order=2)
        luminosity = 32*mu**2*mass**3/(5*wave.separation**5)
        np.testing.assert_allclose(loss[2:-2], luminosity[2:-2], rtol=1e-6)
        self.assertTrue(np.all(np.diff(wave.separation) < 0))
        self.assertEqual(wave.separation[-1], 10)

    def test_gw_phase_frequency_and_chirp_mass_law(self):
        wave = quadrupole_inspiral()
        np.testing.assert_allclose(np.gradient(wave.phase, wave.time)[1:-1],
                                   2*np.pi*wave.frequency[1:-1], rtol=1e-6)
        chirp_mass = 0.25**0.6
        expected = 96/5*np.pi**(8/3)*chirp_mass**(5/3)*wave.frequency**(11/3)
        np.testing.assert_allclose(np.gradient(wave.frequency, wave.time)[1:-1],
                                   expected[1:-1], rtol=1e-6)
        np.testing.assert_allclose(wave.frequency, np.sqrt(1/wave.separation**3)/np.pi)

    def test_inclination_controls_linear_or_circular_polarization(self):
        face = quadrupole_inspiral()
        edge = quadrupole_inspiral(inclination=np.pi/2)
        amplitude = 1/(10000*face.separation)
        np.testing.assert_allclose(np.linalg.norm(face.strain, axis=1), amplitude)
        np.testing.assert_allclose(edge.strain[:, 0], face.strain[:, 0]/2)
        np.testing.assert_allclose(edge.strain[:, 1], 0, atol=1e-20)

    def test_analytical_strain_derivatives_match_finite_differences(self):
        wave = quadrupole_inspiral()
        first = np.gradient(wave.strain, wave.time, axis=0)
        second = np.gradient(wave.strain_rate, wave.time, axis=0)
        for observed, expected in ((first, wave.strain_rate), (second, wave.strain_acceleration)):
            error = np.max(np.abs(observed[2:-2]-expected[2:-2]))/np.max(np.abs(expected[2:-2]))
            self.assertLess(error, 0.001)

    def test_mass_exchange_and_inverse_distance(self):
        a = quadrupole_inspiral(m1=0.3, m2=0.7)
        b = quadrupole_inspiral(m1=0.7, m2=0.3, distance=20000)
        np.testing.assert_allclose(a.separation, b.separation)
        np.testing.assert_allclose(a.strain, 2*b.strain)

    def test_tensor_is_symmetric_and_traceless_and_modes_superpose(self):
        tensor = strain_tensor([[0.1, 0.2], [-0.1, 0]])
        np.testing.assert_equal(tensor, np.swapaxes(tensor, -1, -2))
        np.testing.assert_equal(np.trace(tensor, axis1=-2, axis2=-1), 0)
        ring = ring_positions()
        np.testing.assert_allclose(linear_displacement([0.1, 0.2], ring),
                                   linear_displacement([0.1, 0], ring)+linear_displacement([0, 0.2], ring))

    def test_zero_strain_leaves_particles_unchanged(self):
        wave = quadrupole_inspiral()
        wave.strain[:] = wave.strain_rate[:] = wave.strain_acceleration[:] = 0
        np.testing.assert_equal(integrate_response(wave, ring_positions()), 0)

    def test_numerical_tides_match_analytical_response_and_converge(self):
        ring = ring_positions()
        errors = []
        for samples in (64, 128, 256):
            wave = quadrupole_inspiral(samples_per_cycle=samples)
            exact = linear_displacement(wave.strain, ring)
            numerical = integrate_response(wave, ring)
            errors.append(np.max(np.linalg.norm(numerical-exact, axis=-1)))
        for ratio in np.array(errors[:-1])/errors[1:]:
            self.assertGreater(ratio, 3.9)
            self.assertLess(ratio, 4.1)
        self.assertLess(errors[-1]/np.max(np.linalg.norm(exact, axis=-1)), 0.002)

    def test_regime_guards_reject_invalid_models(self):
        for parameters in ({"m1": 0}, {"stop": 6}, {"start": 10}, {"distance": 10},
                           {"inclination": -1}, {"samples_per_cycle": 4}, {"m2": np.inf}):
            with self.subTest(parameters=parameters), self.assertRaises(ValueError):
                quadrupole_inspiral(**parameters)
        with self.assertRaises(ValueError):
            integrate_response(quadrupole_inspiral(), ring_positions(radius=100))

    def test_real_exports_preserve_unmagnified_data(self):
        wave = quadrupole_inspiral(start=10.5)
        ring = ring_positions()
        physical = integrate_response(wave, ring)
        with tempfile.TemporaryDirectory() as directory:
            report = export_model(wave, ring, physical, directory, frames=16)
            self.assertGreater(report["display_gain"], 1)
            with np.load(Path(directory)/"particles.npz") as data:
                np.testing.assert_equal(data["displacement"], physical)
            with Image.open(Path(directory)/"tidal_particles.gif") as image:
                self.assertGreater(image.n_frames, 1)
            saved = json.loads((Path(directory)/"run.json").read_text())
            self.assertEqual(saved["physical_peak_strain"], report["physical_peak_strain"])


if __name__ == "__main__":
    unittest.main()
