"""Physical invariants and animation regressions; no browser required."""
import math
from pathlib import Path
import runpy
import sys
import types
import unittest
from unittest.mock import patch

import gravitationalWave as wave


class PositionAssertions:
    def assertPositionsAlmostEqual(self, actual, expected):
        self.assertEqual(len(actual), len(expected))
        for observed, reference in zip(actual, expected):
            for value, target in zip(observed, reference):
                self.assertAlmostEqual(value, target)


class PolarizationTests(PositionAssertions, unittest.TestCase):
    def test_initial_ring_has_eight_unique_unit_radius_particles(self):
        positions = wave.initial_positions()
        self.assertEqual(len(set(positions)), 8)
        for x, y, z in positions:
            self.assertAlmostEqual(math.hypot(x, y), 1)
            self.assertEqual(z, 0)

    def test_zero_strain_preserves_every_particle_identity(self):
        positions = wave.initial_positions()
        for mode in ("+", "x"):
            with self.subTest(mode=mode):
                self.assertEqual(wave.deform_positions(positions, 0, mode), positions)

    def test_plus_stretches_and_contracts_opposite_axes(self):
        self.assertPositionsAlmostEqual(
            wave.deform_positions(((1, 0, 3), (0, 1, -2)), 0.2, "+"),
            ((1.1, 0, 3), (0, 0.9, -2)))

    def test_cross_stretches_diagonal_and_contracts_other_diagonal(self):
        self.assertPositionsAlmostEqual(
            wave.deform_positions(((1, 1, 3), (1, -1, -2)), 0.2, "x"),
            ((1.1, 1.1, 3), (0.9, -0.9, -2)))

    def test_cross_is_plus_rotated_by_45_degrees(self):
        c = math.sqrt(0.5)

        def rotate(points, sign):
            return tuple((c*x - sign*c*y, sign*c*x + c*y, z)
                         for x, y, z in points)

        points = wave.initial_positions()
        result = rotate(wave.deform_positions(rotate(points, -1), 0.2, "+"), 1)
        self.assertPositionsAlmostEqual(result, wave.deform_positions(points, 0.2, "x"))

    def test_motion_is_transverse_and_does_not_mutate_equilibrium(self):
        points = [(1, 2, 5), (-3, 1, -7)]
        for mode in ("+", "x"):
            result = wave.deform_positions(points, 0.1, mode)
            self.assertEqual([p[2] for p in result], [5, -7])
        self.assertEqual(points, [(1, 2, 5), (-3, 1, -7)])

    def test_strain_has_requested_amplitude_and_period(self):
        omega, amplitude = 3.0, 0.2
        self.assertEqual(wave.wave_strain(0, omega, amplitude), 0)
        self.assertAlmostEqual(wave.wave_strain(math.pi/(2*omega), omega, amplitude), amplitude)
        t = 0.37
        self.assertAlmostEqual(wave.wave_strain(t, omega, amplitude),
                               wave.wave_strain(t + 2*math.pi/omega, omega, amplitude))

    def test_invalid_mode_is_rejected(self):
        with self.assertRaises(ValueError):
            wave.deform_positions(wave.initial_positions(), 0, "invalid")


class AnimationTests(PositionAssertions, unittest.TestCase):
    def run_animation(self, mode):
        particles, frames, rates = [], [], []

        def sphere(**kwargs):
            particle = types.SimpleNamespace(**kwargs)
            particles.append(particle)
            return particle

        def rate(fps):
            rates.append(fps)
            frames.append(tuple(p.pos for p in particles))

        fake = types.ModuleType("vpython")
        fake.canvas = lambda **kwargs: types.SimpleNamespace(**kwargs)
        fake.color = types.SimpleNamespace(orange="orange")
        fake.sphere = sphere
        fake.vector = lambda *coordinates: coordinates
        fake.rate = rate
        with patch.dict(sys.modules, {"vpython": fake}):
            wave.animate(mode, duration=0.3, dt=0.1, fps=30,
                         angular_frequency=3, amplitude=0.2)
        frames.append(tuple(p.pos for p in particles))
        return frames, rates

    def test_animation_preserves_identity_and_uses_equilibrium_each_frame(self):
        for mode in ("+", "x"):
            with self.subTest(mode=mode):
                frames, rates = self.run_animation(mode)
                self.assertEqual(rates, [30, 30, 30])
                self.assertEqual(frames[0], wave.initial_positions())
                self.assertEqual(frames[1], frames[0])  # t=0: no particle jumps.
                for frame, time in zip(frames[1:], (0, 0.1, 0.2)):
                    h = 0.2 * math.sin(3*time)
                    expected = []
                    for x, y, z in wave.initial_positions():
                        if mode == "+":
                            expected.append((x + h*x/2, y - h*y/2, z))
                        else:
                            expected.append((x + h*y/2, y + h*x/2, z))
                    self.assertPositionsAlmostEqual(frame, expected)

    def test_modes_share_wave_frequency_and_amplitude(self):
        plus, _ = self.run_animation("+")
        cross, _ = self.run_animation("x")
        for plus_frame, cross_frame in zip(plus, cross):
            self.assertAlmostEqual(plus_frame[0][0] - 1, cross_frame[0][1])

    def test_invalid_timing_fails_before_loading_vpython(self):
        for parameters in ({"dt": 0}, {"dt": -1}, {"duration": 0},
                           {"fps": 0}, {"duration": math.inf}, {"dt": math.nan}):
            with self.subTest(parameters=parameters), self.assertRaises(ValueError):
                wave.animate("+", **parameters)

    def test_prompt_retries_invalid_input(self):
        with patch("builtins.input", side_effect=["bad", " X "]), \
                patch.object(wave, "animate") as animate:
            wave.main()
        animate.assert_called_once_with("x")

    def test_original_filename_still_runs_main(self):
        legacy = Path(wave.__file__).with_name("gravtationalWave.py")
        with patch.object(wave, "main") as main:
            runpy.run_path(str(legacy), run_name="__main__")
        main.assert_called_once_with()


if __name__ == "__main__":
    unittest.main()
