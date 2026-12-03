"""Use the test assets shipped with a wheel from a writable workspace."""

from contextlib import contextmanager
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile


BUNDLE_PATH = Path(__file__).with_name("_test_bundle.zip")


@contextmanager
def bundled_workspace(*, include_source=False, keep=False):
    """Unpack the build-owned fixture, then optionally stage source for the suite."""
    temporary = tempfile.TemporaryDirectory(prefix="atlas-tests-") if not keep else None
    root = Path(temporary.name if temporary else tempfile.mkdtemp(prefix="atlas-tests-"))
    try:
        # This archive is generated alongside the installed code at build time.
        with ZipFile(BUNDLE_PATH) as archive:
            archive.extractall(root)
        if include_source:
            # Several regression tests inspect source files in the checkout layout.
            # Use the exact installed release and leave site-packages read-only.
            shutil.copytree(
                Path(__file__).resolve().parents[1], root / "src" / "atlas_actris",
                ignore=shutil.ignore_patterns(BUNDLE_PATH.name, "__pycache__", "*.pyc"),
            )
        yield root
    finally:
        if temporary is not None:
            temporary.cleanup()
        else:
            print(f"Testing workspace kept at: {root}", flush=True)
