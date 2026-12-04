"""Path handling shared by the initialization parser and the GUI."""
from pathlib import Path


def resolve_parent_segments(path: Path) -> Path:
    """Follow directory links before interpreting each parent segment."""
    if ".." not in path.parts:
        return path

    resolved = Path()
    for part in path.parts:
        if part == "..":
            resolved = resolved.resolve().parent
        else:
            resolved = resolved / part
    return resolved
