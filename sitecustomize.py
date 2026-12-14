"""Make the src-layout package importable from a repository checkout."""
from pathlib import Path
import sys

_SOURCE_ROOT = Path(__file__).resolve().parent / "src"
if _SOURCE_ROOT.is_dir() and str(_SOURCE_ROOT) not in sys.path:
    sys.path.insert(0, str(_SOURCE_ROOT))
