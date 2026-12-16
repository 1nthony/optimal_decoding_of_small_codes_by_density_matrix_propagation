"""Names, selection and loading of the data files.

File names encode metadata as comma-separated ``key=value`` pairs after a date, e.g.::

    2026-04-13,data=err_rates,c=triangular,dec=bposd,dist=3,r=3,shots=1.0e+09.txt
    2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist=3,r=3.csv

Keys used in this repository:

- ``from``: code that produced the file when it is not a notebook of this repository
  (``from=dmp``: the DMP decoder, see ``dmp_decoder/``);
- ``data``: kind of data (``err_rates``, ``err_rates_x``/``err_rates_z`` for the X/Z-memory experiments,
  ``pruning``, ``relevant_syndromes``, ``partial_syndromes``, ``c`` for circuits);
- ``c``: code family (``repetition``, ``triangular``, ``surface_code``);
- ``dec``: decoder (``pymatching`` = MWPM, ``bposd`` = BP+OSD, ``tesseract``, ``planar``, ``dmp``);
- ``dist``: code distance; ``r``: number of rounds of syndrome extraction;
- ``shots``: maximal number of samples per physical error rate;
- ``noise`` / ``p``: physical error rate; ``exp``: memory experiment (``x`` or ``z``).
"""

from __future__ import annotations

import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Callable

import numpy as np
import pandas as pd
from sinter import fit_binomial

if TYPE_CHECKING:
    import sinter

MAX_LIKELIHOOD_FACTOR = 10**3
"""Likelihood ratio of the error bars (``sinter.fit_binomial``), the default of Stim/sinter plots."""


def data_name(**data_holder: object) -> str:
    """Build a file name (without extension) from metadata.

    The name starts with a date (today, or the value of ``time``) followed by the ``key=value`` pairs.

    Args:
        data_holder: The metadata. ``time`` sets the date; ``shots`` is written as ``1.0e+09``.

    Returns:
        The file name.

    Example:
        >>> data_name(time="2026-04-13", data="err_rates", c="triangular", dist=3)
        '2026-04-13,data=err_rates,c=triangular,dist=3'

    """
    if "time" in data_holder:
        date = data_holder.pop("time")
    else:
        date = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d")

    if "shots" in data_holder:
        data_holder["shots"] = f"{data_holder['shots']:.1e}"

    basename = ",".join(f"{key!s}={value!s}" for key, value in data_holder.items())
    return f"{date},{basename}"


def read_params(file_path: Path | str) -> dict:
    """Read the metadata from a file name built by :func:`data_name`.

    Args:
        file_path: Path to the file. The first comma-separated field (the date) is skipped.

    Returns:
        Dictionary of the metadata; values are converted to ``int`` or ``float`` when possible.

    """
    filename = Path(file_path).stem
    params = filename.split(",")[1:]  # Skip the date part
    param_dict = {}
    for param in params:
        key, value = param.split("=")
        # Try to convert value to int or float, fallback to string if not possible
        try:
            if "." in value:
                param_dict[key] = float(value)
            else:
                param_dict[key] = int(value)
        except ValueError:
            param_dict[key] = value
    return param_dict


def get_data_filenames(
    filterin: list[str] | None = None,
    filterout: list[str] | None = None,
    folder: Path | str = "data",
    filterin_mthd: Callable = all,
    filterout_mthd: Callable = any,
) -> list[str]:
    """Select the ``.txt`` and ``.csv`` files of a folder whose name contains given substrings.

    Only the file name is matched, not the folder.

    Args:
        filterin: Substrings the file name must contain (all of them by default).
        filterout: Substrings the file name must not contain (none of them by default).
        folder: Folder to search in.
        filterin_mthd: ``all`` or ``any``: how to combine ``filterin``.
        filterout_mthd: ``all`` or ``any``: how to combine ``filterout``.

    Returns:
        Sorted list of the paths of the selected files.

    """
    if filterout is None:
        filterout = []
    if filterin is None:
        filterin = []

    folder_path = Path(folder)
    if not folder_path.exists():
        msg = f"Folder {folder} does not exist."
        raise FileNotFoundError(msg)

    if filterin_mthd not in [all, any]:
        msg = f"filterin_mthd must be 'all' or 'any'. {filterin_mthd!s} was provided."
        raise ValueError(msg)
    if filterout_mthd not in [all, any]:
        msg = f"filterout_mthd must be 'all' or 'any'. {filterout_mthd!s} was provided."
        raise ValueError(msg)

    return sorted(
        [
            str(filename)
            for filename in folder_path.iterdir()
            if filename.suffix in [".txt", ".csv"]
            and filterin_mthd(filt in filename.name for filt in filterin)
            and not filterout_mthd(filt in filename.name for filt in filterout)
        ],
    )


def fit_logical_error_rate(num_shots: int, num_errors: int) -> tuple[float, float, float]:
    """Estimate the logical error rate and its error bar from sampled shots.

    Args:
        num_shots: Number of samples.
        num_errors: Number of logical errors.

    Returns:
        ``(best, low, high)``: estimate ``num_errors / num_shots`` and error bars (``sinter.fit_binomial``).

    """
    fit = fit_binomial(num_shots=num_shots, num_hits=num_errors, max_likelihood_factor=MAX_LIKELIHOOD_FACTOR)
    return fit.best, fit.low, fit.high


def save_results(results: list[tuple[float, float, float, float]], folder: Path | str, **metadata: object) -> Path:
    """Save logical error rates as a text file with columns ``p_noise, p_best, p_low, p_high``.

    Args:
        results: Rows ``(p, best, low, high)``; they are sorted by ``p``.
        folder: Output folder.
        metadata: Metadata of the file name (see :func:`data_name`).

    Returns:
        The path of the written file.

    """
    filename = Path(folder) / (data_name(**metadata) + ".txt")
    filename.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(
        filename,
        np.array(sorted(results, key=lambda row: row[0])),
        header="p_noise, p_best, p_low, p_high",
    )
    return filename


def save_sort_stats(
    collected_stats: list[sinter.TaskStats],
    folder: Path | str,
    c_name: str = "repetition",
    metadata_name: str | None = None,
) -> list[Path]:
    """Save the statistics collected by ``sinter.collect``: one file per distance and number of rounds.

    The tasks must carry ``json_metadata`` with keys ``d``, ``r``, ``p`` and optionally ``shots``.

    Args:
        collected_stats: Statistics returned by ``sinter.collect`` (one decoder).
        folder: Output folder.
        c_name: Code family, written as ``c=...`` in the file name.
        metadata_name: Value of ``data=...`` in the file name (default ``err_rates``).

    Returns:
        The paths of the written files.

    """
    written = []
    distances = {stat.json_metadata["d"] for stat in collected_stats}
    rounds = {stat.json_metadata["r"] for stat in collected_stats}

    for distance in sorted(distances):
        for r in sorted(rounds):
            stats = [s for s in collected_stats if s.json_metadata["d"] == distance and s.json_metadata["r"] == r]
            if len(stats) == 0:
                continue

            decoders = {s.decoder for s in stats}
            if len(decoders) > 1:
                msg = f"Multiple decoders detected: {decoders}"
                raise ValueError(msg)

            params = {
                "data": "err_rates" if metadata_name is None else metadata_name,
                "c": c_name,
                "dec": stats[0].decoder,
                "dist": distance,
                "r": r,
            }
            if "shots" in stats[0].json_metadata:
                params["shots"] = stats[0].json_metadata["shots"]

            results = [
                (stat.json_metadata["p"], *fit_logical_error_rate(stat.shots, stat.errors)) for stat in stats
            ]
            written.append(save_results(results, folder, **params))
    return written


def load_results(filename: Path | str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load a file written by :func:`save_results`.

    Args:
        filename: Path of the ``.txt`` file.

    Returns:
        Arrays ``p_noise, p_best, p_low, p_high``.

    """
    return np.loadtxt(filename, unpack=True, ndmin=2)


def csv_to_curves(filename: Path | str) -> list[tuple[np.ndarray, np.ndarray]]:
    """Read a CSV file (e.g. DMP results) as curves.

    x values are taken from the first column, and y values from each of the other columns
    (missing values are dropped).

    Args:
        filename: Path to the CSV file.

    Returns:
        List of ``(x, y)`` arrays, one per column after the first.

    """
    df = pd.read_csv(filename)
    curves = []
    x = df[df.columns[0]].to_numpy(dtype=float)
    for col in df.columns[1:]:
        y = df[col].to_numpy(dtype=float)
        mask = ~np.isnan(y)
        curves.append((x[mask], y[mask]))
    return curves
