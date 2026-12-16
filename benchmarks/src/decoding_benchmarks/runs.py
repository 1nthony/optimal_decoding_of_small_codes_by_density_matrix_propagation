"""Helpers shared by the simulation notebooks: run settings, circuit files and decoder runs."""

from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING

import sinter
import stim

from decoding_benchmarks.circuits import matches_stored_circuit
from decoding_benchmarks.data_files import data_name, fit_logical_error_rate, save_results, save_sort_stats
from decoding_benchmarks.decoders import run_planar_repetition_code, run_tesseract

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence


def env_flag(name: str, *, default: bool) -> bool:
    """Read a boolean setting from an environment variable (``1``/``true``/``yes`` or ``0``/``false``/``no``).

    Args:
        name: Name of the environment variable.
        default: Value used when the variable is not set.

    Returns:
        The value of the setting.

    """
    value = os.environ.get(name)
    if value is None:
        return default
    return value.strip().lower() in {"1", "true", "yes", "on"}


@dataclass(frozen=True)
class Point:
    """One simulation: a circuit at one physical error rate, sampled ``shots`` times."""

    d: int
    r: int
    p: float
    shots: int
    exp: str | None = None  # "x" or "z" for the surface-code memory experiments


def circuit_metadata(point: Point) -> dict:
    """Metadata of the circuit file of a point (see :func:`decoding_benchmarks.data_files.data_name`)."""
    meta = {"data": "c"}
    if point.exp is not None:
        meta["exp"] = point.exp
    meta.update({"dist": point.d, "r": point.r, "noise": point.p})
    return meta


def find_stored_circuit(folder: Path, point: Point) -> Path | None:
    """Most recent stored circuit file of a point in ``folder`` (any date), or ``None``."""
    suffix = data_name(time="", **circuit_metadata(point))  # ",data=c,dist=...,noise=..."
    matches = sorted(Path(folder).glob(f"*{suffix}.stim"))
    return matches[-1] if matches else None


def check_stored_circuits(
    points: Sequence[Point],
    build: Callable[[Point], stim.Circuit],
    folder: Path,
    *,
    ignore_detector_coords: bool = False,
    label: str | None = None,
) -> None:
    """Check that the circuits built by ``build`` are the ones stored in ``folder``.

    Args:
        points: The simulations.
        build: Function building the noisy circuit of a point.
        folder: Folder of the stored ``.stim`` files.
        ignore_detector_coords: Ignore the coordinates of the detectors (only used for drawings).
        label: Name of the check in the printed summary (default: the name of ``folder``).

    Raises:
        AssertionError: If a circuit is missing or differs.

    """
    missing, different = [], []
    for point in points:
        stored = find_stored_circuit(folder, point)
        if stored is None:
            missing.append(point)
        elif not matches_stored_circuit(build(point), stored, ignore_detector_coords=ignore_detector_coords):
            different.append(stored.name)
    name = folder.name if label is None else label
    print(f"{name}: {len(points) - len(missing) - len(different)}/{len(points)} circuits identical")  # noqa: T201
    if missing or different:
        msg = f"Missing circuits: {missing}; different circuits: {different}"
        raise AssertionError(msg)


def write_circuits(points: Sequence[Point], build: Callable[[Point], stim.Circuit], folder: Path) -> list[Path]:
    """Build the circuits of the points and write them, dated today, to ``folder``.

    Returns:
        The paths of the circuit files, in the order of ``points``.

    """
    folder.mkdir(parents=True, exist_ok=True)
    paths = []
    for point in points:
        path = folder / f"{data_name(**circuit_metadata(point))}.stim"
        build(point).to_file(path)
        paths.append(path)
    return paths


def run_sinter(  # noqa: PLR0913
    decoder: str,
    points: Sequence[Point],
    circuit_files: Sequence[Path],
    out_folder: Path,
    code: str,
    *,
    max_errors: int | None = None,
    metadata_name: str | None = None,
    print_progress: bool = False,
) -> list[Path]:
    """Sample and decode circuits with ``sinter`` (decoders ``pymatching`` or ``bposd``) and save the results.

    As for the stored data, the circuits are read back from their files, i.e. with the
    probabilities rounded as written by Stim.

    Args:
        decoder: ``"pymatching"`` (MWPM) or ``"bposd"`` (BP+OSD from ``stimbposd``).
        points: The simulations; all must have the same number of shots.
        circuit_files: The circuit file of each point.
        out_folder: Folder of the result files.
        code: Code family written in the file names (``c=...``).
        max_errors: Stop a point after this many logical errors (``None``: never).
        metadata_name: Value of ``data=...`` in the file names (default ``err_rates``).
        print_progress: Print the progress of ``sinter``.

    Returns:
        The paths of the result files.

    """
    shots = {point.shots for point in points}
    if len(shots) != 1:
        msg = "All points of a sinter run must have the same number of shots."
        raise ValueError(msg)
    max_shots = shots.pop()
    tasks = [
        sinter.Task(
            circuit=stim.Circuit.from_file(path),
            json_metadata={"d": point.d, "p": point.p, "r": point.r, "shots": max_shots},
        )
        for point, path in zip(points, circuit_files, strict=True)
    ]
    custom_decoders = None
    if decoder == "bposd":
        import stimbposd  # noqa: PLC0415

        custom_decoders = stimbposd.sinter_decoders()
    collected_stats = sinter.collect(
        num_workers=os.cpu_count(),
        tasks=tasks,
        decoders=[decoder],
        custom_decoders=custom_decoders,
        max_shots=max_shots,
        max_errors=max_errors,
        print_progress=print_progress,
    )
    return save_sort_stats(collected_stats, out_folder, c_name=code, metadata_name=metadata_name)


def _save_per_distance(
    results: dict[tuple[int, int], list],
    points: Sequence[Point],
    out_folder: Path,
    *,
    code: str,
    decoder: str,
    metadata_name: str,
) -> list[Path]:
    written = []
    for (d, r), rows in sorted(results.items()):
        max_shots = max(point.shots for point in points if (point.d, point.r) == (d, r))
        written.append(
            save_results(
                rows,
                out_folder,
                data=metadata_name,
                c=code,
                dec=decoder,
                dist=d,
                r=r,
                shots=max_shots,
            ),
        )
    return written


def run_tesseract_points(  # noqa: PLR0913
    points: Sequence[Point],
    circuit_files: Sequence[Path],
    out_folder: Path,
    code: str,
    *,
    metadata_name: str = "err_rates",
    threads: int = 8,
) -> list[Path]:
    """Sample and decode circuits with the Tesseract binary, one point after the other, and save the results.

    Returns:
        The paths of the result files (one per distance and number of rounds).

    """
    results: dict[tuple[int, int], list] = {}
    for point, path in zip(points, circuit_files, strict=True):
        num_shots, num_errors = run_tesseract(path, point.shots, threads=threads)
        results.setdefault((point.d, point.r), []).append((point.p, *fit_logical_error_rate(num_shots, num_errors)))
    return _save_per_distance(
        results,
        points,
        out_folder,
        code=code,
        decoder="tesseract",
        metadata_name=metadata_name,
    )


def run_planar_points(
    points: Sequence[Point],
    circuit_files: Sequence[Path],
    out_folder: Path,
    *,
    max_workers: int | None = None,
) -> list[Path]:
    """Sample and decode repetition-code circuits with the Planar decoder in parallel, and save the results.

    Returns:
        The paths of the result files (one per distance).

    """
    results: dict[tuple[int, int], list] = {}
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = [
            executor.submit(run_planar_repetition_code, path, point.shots, point.d, point.r)
            for point, path in zip(points, circuit_files, strict=True)
        ]
        for point, future in zip(points, futures, strict=True):
            num_shots, num_errors = future.result()
            results.setdefault((point.d, point.r), []).append(
                (point.p, *fit_logical_error_rate(num_shots, num_errors)),
            )
    return _save_per_distance(
        results,
        points,
        out_folder,
        code="repetition",
        decoder="planar",
        metadata_name="err_rates",
    )


def smoke_test_points(points: Sequence[Point], shots: int, num: int = 2) -> list[Point]:
    """Cheap version of a run: the ``num`` largest physical error rates of the smallest distance, with few shots.

    Args:
        points: The simulations of the full run.
        shots: Number of shots of each simulation of the smoke test.
        num: Number of simulations kept.

    Returns:
        The simulations of the smoke test.

    """
    d_min = min(point.d for point in points)
    smallest = sorted((point for point in points if point.d == d_min), key=lambda point: point.p)
    return [replace(point, shots=shots) for point in smallest[-num:]]


def run_decoder(  # noqa: PLR0913
    decoder: str,
    points: Sequence[Point],
    build: Callable[[Point], stim.Circuit],
    out_dir: Path,
    code: str,
    *,
    max_errors: int | None = None,
    metadata_name: str = "err_rates",
) -> list[Path]:
    """Write the circuits of a run, sample and decode them, and save the logical error rates.

    The circuits go to ``out_dir/circuits/<decoder>/`` and the results to ``out_dir/raw/``, dated today.

    Args:
        decoder: ``"pymatching"``, ``"bposd"``, ``"tesseract"`` or ``"planar"``.
        points: The simulations.
        build: Function building the noisy circuit of a point.
        out_dir: Folder of the dataset (or a temporary folder for a smoke test).
        code: Code family written in the file names (``c=...``).
        max_errors: For ``pymatching`` and ``bposd``: stop a point after this many logical errors.
        metadata_name: Value of ``data=...`` in the result file names.

    Returns:
        The paths of the result files.

    """
    circuit_files = write_circuits(points, build, out_dir / "circuits" / decoder)
    raw = out_dir / "raw"
    if decoder in {"pymatching", "bposd"}:
        return run_sinter(
            decoder,
            points,
            circuit_files,
            raw,
            code,
            max_errors=max_errors,
            metadata_name=metadata_name,
        )
    if decoder == "tesseract":
        return run_tesseract_points(points, circuit_files, raw, code, metadata_name=metadata_name)
    if decoder == "planar":
        return run_planar_points(points, circuit_files, raw)
    msg = f"Unknown decoder {decoder!r}."
    raise ValueError(msg)
