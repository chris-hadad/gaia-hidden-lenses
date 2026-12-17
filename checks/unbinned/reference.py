"""Share the acoustic definitions in the sibling reader."""

from pathlib import Path
import sys

sys.path.insert(1, str(Path(__file__).resolve().parents[1]))
import analytic as a
import measure as bao

__all__ = ["a", "bao"]
