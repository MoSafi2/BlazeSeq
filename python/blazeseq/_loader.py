"""Load the pre-built blazeseq_parser extension (.so) from the package."""

import importlib.util
import sys
from pathlib import Path

_extension_module = None


def _get_extension_module():
    """Load and return the blazeseq_parser extension module from _extension/*.so."""
    global _extension_module
    if _extension_module is not None:
        return _extension_module

    ext_dir = Path(__file__).resolve().parent / "_extension"
    so_path = ext_dir / "blazeseq_parser.so"
    if not so_path.is_file():
        raise ImportError(f"Missing BlazeSeq extension at {so_path}")

    spec = importlib.util.spec_from_file_location("blazeseq_parser", so_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load extension from {so_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules["blazeseq_parser"] = module
    spec.loader.exec_module(module)
    _extension_module = module
    return module
