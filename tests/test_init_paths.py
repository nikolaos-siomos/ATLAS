"""Verify that the initialization parser selects the intended files and folders."""
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "src/atlas_actris"))
from atlas_actris.utils.parse_init_file import parse_call_atlas_ini


class InitPathTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.run = self.root / "run"
        self.run.mkdir()
        self.ini = self.run / "call_atlas.ini"
        self.config = self.run / "config_file.ini"
        self.config.touch()

    def parse(self, path=None):
        with contextlib.redirect_stdout(io.StringIO()):
            return parse_call_atlas_ini({"ini_file": str(path or self.ini)})

    def symlink(self, link, target, *, directory=False):
        try:
            link.symlink_to(target, target_is_directory=directory)
        except (NotImplementedError, OSError) as error:
            self.skipTest(f"Cannot create a symbolic link: {error}")

    def test_explicit_folder_finds_dedicated_dark_next_to_measurement(self):
        (self.run / "drk").mkdir()
        for value in ("ray_02", "shared/ray_02", "../shared/ray_02"):
            with self.subTest(value=value):
                measurement = (self.run / value).resolve()
                measurement.mkdir(parents=True, exist_ok=True)
                dark = measurement.with_name("drk_ray_02")
                dark.mkdir()
                self.ini.write_text(f"[explicit_folders]\nray = {value}\n", encoding="utf-8")

                parsed = self.parse()
                self.assertEqual(Path(parsed["paths"]["ray"]), measurement)
                self.assertEqual(Path(parsed["paths"]["drk_ray"]), dark)

    def test_parent_segment_after_symlink_uses_target_directory(self):
        shared = self.root / "shared"
        inside = shared / "inside"
        inside.mkdir(parents=True)
        self.symlink(self.run / "link", inside, directory=True)
        configuration = shared / "config_file.ini"
        configuration.touch()
        measurement = shared / "ray_02"
        measurement.mkdir()
        self.ini.write_text(
            "[explicit_paths]\n"
            "atlas_configuration_file = link/../config_file.ini\n"
            "output_folder = link/../new_outputs\n"
            "[explicit_folders]\n"
            "ray = link/../ray_02\n",
            encoding="utf-8",
        )

        parsed = self.parse()
        self.assertEqual(Path(parsed["atlas_configuration_file"]), configuration)
        self.assertEqual(Path(parsed["output_folder"]), shared / "new_outputs" / "run")
        self.assertEqual(Path(parsed["paths"]["ray"]), measurement)

    def test_gui_linked_ini_path_uses_target_directory_for_parent_segment(self):
        try:
            from atlas_actris.GUI.editor_model import linked_ini_path
        except ModuleNotFoundError as error:
            if error.name not in ("tkinter", "_tkinter"):
                raise
            self.skipTest("Tkinter is unavailable")
        shared = self.root / "shared"
        inside = shared / "inside"
        inside.mkdir(parents=True)
        self.symlink(self.run / "link", inside, directory=True)

        linked_path = linked_ini_path(self.ini, "link/../settings_file.ini", "settings_file.ini")
        self.assertEqual(linked_path, shared / "settings_file.ini")

    def test_terminal_and_gui_use_target_folder_for_symlinked_init(self):
        from atlas_actris.GUI.atlas_runner import build_current_python_command

        (self.run / "ray").mkdir()
        self.ini.write_text("[explicit_paths]\natlas_configuration_file = config_file.ini\n",
                            encoding="utf-8")
        shortcut = self.root / "shortcut"
        shortcut.mkdir()
        (shortcut / "config_file.ini").touch()
        (shortcut / "ray").mkdir()
        link = shortcut / self.ini.name
        self.symlink(link, self.ini)

        terminal = self.parse(link)
        gui = self.parse(build_current_python_command(link)[-1])
        self.assertEqual(terminal["atlas_configuration_file"], gui["atlas_configuration_file"])
        self.assertEqual(Path(terminal["atlas_configuration_file"]), self.config)
        self.assertEqual(Path(terminal["output_folder"]), self.run / "analysis")
        self.assertEqual(Path(terminal["paths"]["ray"]), self.run / "ray")
