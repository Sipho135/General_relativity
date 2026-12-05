import tempfile
from pathlib import Path
import unittest

import numpy as np
from PIL import Image

from general_relativity.visualization.binary_orbit import binary_paths, binary_system_gif
from general_relativity.visualization.wave_surface import deformation_gif
from general_relativity.models.polarization import polarization_pattern, surface_values


class AnimationConversionTests(unittest.TestCase):
    def test_axis_and_diagonal_patterns(self):
        np.testing.assert_allclose(polarization_pattern([1, 0, 1], [0, 1, 1], "+"), [1, -1, 0])
        np.testing.assert_allclose(polarization_pattern([1, 1, 1], [1, -1, 0], "x"), [1, -1, 0])

    def test_patterns_are_finite_at_origin_and_rotate_by_45_degrees(self):
        x, y = np.meshgrid(np.arange(-2, 3), np.arange(-2, 3))
        cross = polarization_pattern(x, y, "x")
        rotated = polarization_pattern((x+y)/np.sqrt(2), (-x+y)/np.sqrt(2), "+")
        np.testing.assert_allclose(cross, rotated, atol=1e-14)
        for mode in ("+", "x"):
            values = surface_values(x, y, 0.5, mode)
            self.assertTrue(np.isfinite(values).all())
            self.assertEqual(values[2, 2], 0)

    def test_binary_paths_preserve_opposition_and_end_at_center(self):
        first, second = binary_paths()
        np.testing.assert_allclose(first, -second)
        np.testing.assert_allclose(first[-1], [0, 0], atol=1e-12)
        self.assertGreater(np.linalg.norm(first[0]), np.linalg.norm(first[-1]))

    def test_real_gif_exports_have_multiple_frames_and_loop(self):
        with tempfile.TemporaryDirectory() as directory:
            paths = [binary_system_gif(Path(directory)/"binary.gif", samples=25, frame_stride=6)]
            for mode, name in (("+", "plus"), ("x", "cross")):
                paths.append(deformation_gif(Path(directory)/f"{name}.gif", mode,
                                              frames=4, grid_size=7))
            for path in paths:
                with self.subTest(path=path.name), Image.open(path) as image:
                    self.assertEqual(image.format, "GIF")
                    self.assertGreaterEqual(image.n_frames, 2)
                    self.assertEqual(image.info["loop"], 0)
                    self.assertEqual(image.info["duration"], 50)
                    first = np.array(image.convert("RGB"))
                    image.seek(1)
                    self.assertTrue(np.any(first != np.array(image.convert("RGB"))))

    def test_invalid_modes_and_writer_parameters_fail(self):
        with self.assertRaises(ValueError):
            polarization_pattern(1, 0, "invalid")
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(ValueError):
                binary_system_gif(Path(directory)/"bad.gif", frame_stride=0)
            with self.assertRaises(ValueError):
                deformation_gif(Path(directory)/"bad.gif", frames=0)


if __name__ == "__main__":
    unittest.main()
