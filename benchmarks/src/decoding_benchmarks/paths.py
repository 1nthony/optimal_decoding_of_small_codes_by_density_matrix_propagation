"""Locations of the folders of the repository.

The notebooks use these paths instead of paths relative to the working directory,
so they can be run from any folder.

The package is meant to be installed in editable mode (``pip install -e .`` from the
repository root), so that ``BENCHMARKS_DIR`` points to the ``benchmarks/`` folder of the
repository. Set the environment variable ``DECODING_BENCHMARKS_DIR`` to use another copy
of that folder.
"""

from __future__ import annotations

import os
from pathlib import Path


def _find_benchmarks_dir() -> Path:
    env = os.environ.get("DECODING_BENCHMARKS_DIR")
    if env:
        return Path(env).expanduser().resolve()
    # benchmarks/src/decoding_benchmarks/paths.py -> benchmarks/
    candidate = Path(__file__).resolve().parents[2]
    if (candidate / "data").is_dir() and (candidate / "notebooks").is_dir():
        return candidate
    msg = (
        "Could not locate the 'benchmarks' folder of the repository. Install the package in editable "
        "mode with `pip install -e .` from the repository root, or set DECODING_BENCHMARKS_DIR."
    )
    raise RuntimeError(msg)


BENCHMARKS_DIR = _find_benchmarks_dir()
"""The ``benchmarks/`` folder of the repository."""

REPO_DIR = BENCHMARKS_DIR.parent
DATA_DIR = BENCHMARKS_DIR / "data"
LARGE_DATA_DIR = DATA_DIR / "large"
"""Files too large for git (see ``data/large/README.md``)."""
FIGURES_DIR = BENCHMARKS_DIR / "figures"
THIRD_PARTY_DIR = BENCHMARKS_DIR / "third_party"


def dataset_dir(code: str, noise_model: str = "circuit_level") -> Path:
    """Folder of the data of one code family under one noise model.

    Args:
        code: Code family: ``"repetition_code"``, ``"triangular_code"`` or ``"surface_code"``.
        noise_model: Noise model. Only ``"circuit_level"`` is used in the paper.

    Returns:
        The folder, which contains ``circuits/``, ``raw/`` and possibly ``derived/``.

    """
    return DATA_DIR / code / noise_model
