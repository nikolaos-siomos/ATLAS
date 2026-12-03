"""Bundle the repository's test inputs in built ATLAS distributions."""

from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

from setuptools import setup
from setuptools.command.build_py import build_py


class BuildWithTestBundle(build_py):
    def run(self):
        super().run()
        root = Path(__file__).resolve().parent
        bundle = Path(self.build_lib) / "atlas_actris" / "testing" / "_test_bundle.zip"
        pack = root / "testing_pack"
        measurements = sorted((pack / "179_199_665_20231221").rglob("OT*"))
        if not measurements:
            raise RuntimeError("The smoke-test measurement files are missing from the source distribution.")

        inputs = [
            root / "pytest.ini",
            *sorted((root / "tests").rglob("test_*.py")),
            *sorted((root / "tests").rglob("*_test.py")),
            *sorted((root / "tests").rglob("conftest.py")),
            *sorted((root / "templates").glob("*.ini")),
            *sorted((root / "docs" / "generated").glob("*.md")),
            pack / "run_test.py",
            pack / "call_atlas_the_179_199_665_20231221.ini",
            pack / "configurations" / "config_file_665_exported.ini",
            pack / "settings" / "settings_file_179_199_665.ini",
            pack / "radiosondes" / "20231221_1527_ecmwf_thessaloniki.nc",
            *measurements,
        ]
        with ZipFile(bundle, "w", compression=ZIP_DEFLATED) as archive:
            for path in dict.fromkeys(inputs):
                archive.write(path, path.relative_to(root).as_posix())


setup(cmdclass={"build_py": BuildWithTestBundle})
