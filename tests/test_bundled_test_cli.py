"""Regression checks for no-argument test commands in an installed package."""

import contextlib
import io
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from atlas_actris.testing import _bundle, smoke_test, test_runner


class BundledTestCliTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.folder = Path(temporary.name)
        self.archive = self.folder / "test_bundle.zip"
        with ZipFile(self.archive, "w") as archive:
            archive.writestr("pytest.ini", "[pytest]\n")
            archive.writestr("tests/test_example.py", "def test_success(): pass\n")
            archive.writestr(f"testing_pack/{smoke_test.DEFAULT_INI_NAME}", "[test]\n")

    def test_installed_suite_runs_from_the_staged_release(self):
        def run(command, *, cwd, env):
            self.workspace = cwd
            self.assertTrue((cwd / "src/atlas_actris/cli.py").is_file())
            self.assertTrue((cwd / "testing_pack" / smoke_test.DEFAULT_INI_NAME).is_file())
            self.assertEqual(command[-1], "tests/test_example.py::test_success")
            self.assertEqual(env["PYTHONPATH"].split(os.pathsep)[0], str(cwd / "src"))
            return SimpleNamespace(returncode=6)

        with patch.object(_bundle, "BUNDLE_PATH", self.archive), \
                patch.object(test_runner, "BUNDLE_PATH", self.archive), \
                patch.object(test_runner, "resolve_repository", side_effect=AssertionError("checkout lookup")), \
                patch.object(test_runner.importlib.util, "find_spec", return_value=object()), \
                patch.object(test_runner.subprocess, "run", side_effect=run), \
                contextlib.redirect_stdout(io.StringIO()):
            status = test_runner.main(["--test", "example::test_success"])
        self.assertEqual(status, 6)
        self.assertFalse(self.workspace.exists())

    def test_installed_smoke_uses_a_disposable_copy_and_current_interpreter(self):
        def run(command, *, cwd, **kwargs):
            self.workspace = cwd.parent
            init = cwd / smoke_test.DEFAULT_INI_NAME
            self.assertTrue(init.is_file())
            self.assertEqual(command[:2], [sys.executable, "-I"])
            self.assertEqual(Path(command[2]).name, "_run_atlas.py")
            self.assertEqual(command[-2:], ["-i", str(init)])
            output = cwd / "analysis" / smoke_test.DEFAULT_CASE_NAME
            for folder, count, suffix in (("plots", 10, ".png"), ("reports", 1, ".html"),
                                          ("reports", 1, ".docx"), ("ascii", 5, ".txt")):
                destination = output / folder
                destination.mkdir(parents=True, exist_ok=True)
                for index in range(count):
                    (destination / f"result_{index}{suffix}").touch()
            return SimpleNamespace(returncode=0)

        original = self.archive.read_bytes()
        with patch.object(_bundle, "BUNDLE_PATH", self.archive), \
                patch.object(smoke_test, "BUNDLE_PATH", self.archive), \
                patch.object(smoke_test.subprocess, "run", side_effect=run), \
                contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(smoke_test.main([]), 0)
        self.assertFalse(self.workspace.exists())
        self.assertEqual(self.archive.read_bytes(), original)
