"""Wrappers around the decoders that are not run through ``sinter``: Tesseract and Planar.

MWPM (PyMatching) and BP+OSD (``stimbposd``) are run with ``sinter.collect`` directly in the notebooks.
"""

from __future__ import annotations

import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import stim
from tqdm import tqdm

from decoding_benchmarks.paths import THIRD_PARTY_DIR

########################
# Tesseract
########################

TESSERACT_COMMIT = "becf5a345a82671d8749dd759ff7bec6332ba74f"
"""Commit of https://github.com/quantumlib/tesseract-decoder from which the binary used in the paper was built."""

DEFAULT_TESSERACT_BIN = THIRD_PARTY_DIR / "tesseract-decoder" / "bazel-bin" / "src" / "tesseract"


def tesseract_binary() -> Path:
    """Path of the Tesseract command-line binary.

    The environment variable ``TESSERACT_BIN`` takes precedence; otherwise the binary is expected in
    ``benchmarks/third_party/tesseract-decoder/bazel-bin/src/tesseract`` (see the README for the build).

    Returns:
        The path of the binary.

    Raises:
        FileNotFoundError: If the binary does not exist.

    """
    path = Path(os.environ.get("TESSERACT_BIN", DEFAULT_TESSERACT_BIN)).expanduser()
    if not path.is_file():
        msg = (
            f"Tesseract binary not found at {path}. Build it as described in benchmarks/README.md "
            "(section 'Tesseract') or set the environment variable TESSERACT_BIN."
        )
        raise FileNotFoundError(msg)
    return path


def parse_tesseract_output(text: str) -> tuple[int, int, int | None, float]:
    """Extract the statistics printed by Tesseract at the end of a run.

    The last line looks like
    ``num_shots = 100 num_low_confidence = 3 num_errors = 5 total_time_seconds = 0.015``.

    Args:
        text: The standard output of Tesseract.

    Returns:
        ``(num_shots, num_low_confidence, num_errors, total_time_seconds)``.

    Raises:
        ValueError: If the output does not contain the statistics.

    """
    pattern = (
        r"num_shots\s*=\s*(\d+)\s+"
        r"num_low_confidence\s*=\s*(\d+)(?:\s+"
        r"num_errors\s*=\s*(\d+))?\s+"
        r"total_time_seconds\s*=\s*([\d.]+)"
    )
    match = re.search(pattern, text)
    if not match:
        msg = f"Could not parse the output of Tesseract: {text!r}"
        raise ValueError(msg)
    num_shots = int(match.group(1))
    num_low_confidence = int(match.group(2))
    num_errors = int(match.group(3)) if match.group(3) else None
    total_time = float(match.group(4))
    return num_shots, num_low_confidence, num_errors, total_time


def run_tesseract(circuit_file: Path | str, shots: int, threads: int = 8) -> tuple[int, int]:
    """Sample a circuit and decode it with the Tesseract command-line decoder (default parameters).

    Args:
        circuit_file: Path of the ``.stim`` circuit.
        shots: Number of samples.
        threads: Number of threads of Tesseract.

    Returns:
        ``(num_shots, num_errors)``.

    """
    result = subprocess.run(  # noqa: S603
        [
            str(tesseract_binary()),
            "--circuit",
            str(circuit_file),
            "--sample-num-shots",
            str(shots),
            "--threads",
            str(threads),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0 or not result.stdout:
        msg = f"Tesseract failed on {circuit_file}: {result.stderr}"
        raise RuntimeError(msg)
    num_shots, _, num_errors, _ = parse_tesseract_output(result.stdout)
    if num_errors is None:
        msg = f"Tesseract did not report the number of errors for {circuit_file}."
        raise RuntimeError(msg)
    return num_shots, num_errors


########################
# Planar (third-party code in benchmarks/third_party/planar)
########################

PLANAR_DIR = THIRD_PARTY_DIR / "planar"


def _import_planar() -> tuple[type, type]:
    """Import the Planar decoder and its repetition-code helper from ``third_party/planar``.

    Returns:
        The classes ``Planar_rep_cir`` and ``rep_cir``.

    """
    if str(PLANAR_DIR) not in sys.path:
        sys.path.insert(0, str(PLANAR_DIR))
    from planar import Planar_rep_cir  # noqa: PLC0415

    spec = importlib.util.spec_from_file_location("planar_experiments_codes", PLANAR_DIR / "experiments" / "codes.py")
    codes = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(codes)
    return Planar_rep_cir, codes.rep_cir


def run_planar_repetition_code(circuit_file: Path | str, shots: int, distance: int, r: int) -> tuple[int, int]:
    """Sample a repetition-code circuit and decode it with the Planar decoder.

    The circuit must use ``DEPOLARIZE2`` after the CNOTs
    (see :func:`decoding_benchmarks.circuits.repetition_code_circuit_level_depolarize2`).

    Args:
        circuit_file: Path of the ``.stim`` circuit.
        shots: Number of samples.
        distance: Distance of the repetition code.
        r: Number of rounds of syndrome extraction.

    Returns:
        ``(num_shots, num_errors)``.

    """
    planar_rep_cir, rep_cir = _import_planar()
    circuit = stim.Circuit.from_file(circuit_file)

    # error model
    dem = circuit.detector_error_model()
    er = [dem[i].args_copy()[0] for i in range(dem.num_errors)]

    # decoder
    rep = rep_cir(distance, r)
    rep.reorder(dem)
    planar_decoder = planar_rep_cir(rep.hx, rep.hz, rep.lx, rep.lz)

    # sampling
    sampler = circuit.compile_detector_sampler()
    det, obv = sampler.sample(shots=shots, separate_observables=True)

    # decoding
    num_errors = 0
    for trial in tqdm(range(shots), desc=f"Planar d={distance}", leave=False):
        syndrome = np.array(det[trial])
        recover = planar_decoder.decode(syndrome, er, rep.pebz)
        lr = (recover @ planar_decoder.lx.T) % 2
        if lr != obv[trial][0]:
            num_errors += 1
    return shots, num_errors
