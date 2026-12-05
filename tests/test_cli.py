"""Exercise installed commands from outside the repository."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from general_relativity.cli import main


class CommandLineTests(unittest.TestCase):
    def run_cli(self, arguments, directory):
        return subprocess.run([sys.executable, "-m", "general_relativity", *arguments],
                              cwd=directory, text=True, capture_output=True)

    def test_root_help_works_outside_source_tree(self):
        with tempfile.TemporaryDirectory() as directory:
            result = self.run_cli(["--help"], directory)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("regge-wheeler", result.stdout)
        self.assertIn("tidal-particles", result.stdout)

    def test_every_subcommand_has_help(self):
        with tempfile.TemporaryDirectory() as directory:
            for command in ("particle-ring", "animations", "regge-wheeler", "tidal-particles"):
                with self.subTest(command=command):
                    result = self.run_cli([command, "--help"], directory)
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertIn("usage:", result.stdout)

    def test_dispatch_preserves_subcommand_arguments(self):
        with patch("general_relativity.cli.import_module") as loader:
            main(["regge-wheeler", "--duration", "1"])
        loader.assert_called_once_with("general_relativity.cli.regge_wheeler")
        loader.return_value.main.assert_called_once_with(["--duration", "1"])

    def test_unknown_command_returns_error(self):
        with tempfile.TemporaryDirectory() as directory:
            result = self.run_cli(["unknown-command"], directory)
        self.assertEqual(result.returncode, 2)
        self.assertIn("invalid choice", result.stderr)

    def test_solver_exports_from_an_unrelated_working_directory(self):
        with tempfile.TemporaryDirectory() as directory:
            result = self.run_cli(["regge-wheeler", "--duration", "1", "--dx", "1",
                                   "--output-dir", "run"], directory)
            self.assertEqual(result.returncode, 0, result.stderr)
            manifest = json.loads((Path(directory)/"run/run.json").read_text())
            self.assertEqual(manifest["duration"], 1)
            self.assertTrue((Path(directory)/"run/diagnostics.png").exists())


if __name__ == "__main__":
    unittest.main()
