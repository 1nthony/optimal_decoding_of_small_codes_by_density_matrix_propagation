"""Plot style of the paper and quick-look plots of the stored results."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import scienceplots  # noqa: F401  (registers the "science" and "notebook" styles)
from matplotlib.ticker import NullFormatter

from decoding_benchmarks.data_files import csv_to_curves, get_data_filenames, load_results, read_params

if TYPE_CHECKING:
    from collections.abc import Sequence

DECODER_LABELS = {
    "pymatching": "MWPM",
    "bposd": "BP+OSD",
    "tesseract": "Tesseract",
    "planar": "Planar",
    "dmp": "DMP",
}
DECODER_MARKERS = {"pymatching": "*", "bposd": "^", "tesseract": "d", "planar": "s", "dmp": "."}
DISTANCE_COLORS = {3: "#84AED0", 5: "#DA545A"}


def use_paper_style(font_size: int = 20) -> None:
    """Matplotlib settings of the figures of the paper."""
    plt.style.use(["science", "notebook"])
    plt.rcParams["figure.figsize"] = [7, 6]
    mpl.rcParams["mathtext.fontset"] = "stix"
    mpl.rcParams["font.family"] = "STIXGeneral"
    plt.rcParams.update(
        {
            "axes.labelsize": font_size,
            "xtick.labelsize": font_size,
            "ytick.labelsize": font_size,
            "legend.fontsize": font_size,
            "axes.titlesize": font_size,
            "lines.linewidth": 3,
        },
    )


def set_log_ticks(ax: plt.Axes) -> None:
    """Major ticks at the powers of ten and unlabelled minor ticks in between, on log-log axes."""
    xmin, xmax = ax.get_xlim()
    ymin, ymax = ax.get_ylim()

    x_exp_min = int(np.ceil(np.log10(xmin)))
    x_exp_max = int(np.floor(np.log10(xmax)))
    y_exp_min = int(np.ceil(np.log10(ymin)))
    y_exp_max = int(np.floor(np.log10(ymax)))

    # major ticks (powers of 10)
    x_major = [10**e for e in range(x_exp_min, x_exp_max + 1)]
    y_major = [10**e for e in range(y_exp_min, y_exp_max + 1)]

    # minor ticks (2-9 within each decade)
    subs = np.arange(2, 10)
    x_minor = [m * 10**e for e in range(x_exp_min, x_exp_max) for m in subs]
    y_minor = [m * 10**e for e in range(y_exp_min, y_exp_max) for m in subs]

    ax.set_xticks(x_major)
    ax.set_yticks(y_major)
    ax.set_xticks(x_minor, minor=True)
    ax.set_yticks(y_minor, minor=True)

    # hide minor tick labels
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())

    ax.tick_params(which="major", length=6)
    ax.tick_params(which="minor", length=3)


def plot_stored_results(
    ax: plt.Axes,
    folder: Path,
    filterin: Sequence[str],
    filterout: Sequence[str] = (),
) -> None:
    """Quick look at stored logical error rates: sampling decoders (with error bars) and DMP.

    Args:
        ax: The axes.
        folder: Folder of the result files.
        filterin: Substrings the file names must contain.
        filterout: Substrings the file names must not contain.

    """
    for filename in get_data_filenames(filterin=list(filterin), filterout=[*filterout, "from=dmp"], folder=folder):
        params = read_params(filename)
        p, best, low, high = load_results(filename)
        mask = best > 0
        ax.plot(p[mask], best[mask], marker=DECODER_MARKERS[params["dec"]], label=DECODER_LABELS[params["dec"]])
        ax.fill_between(p[mask], low[mask], high[mask], alpha=0.2, color=ax.lines[-1].get_color())
    for filename in get_data_filenames(filterin=[*filterin, "from=dmp"], filterout=list(filterout), folder=folder):
        curves = csv_to_curves(filename)
        x, y = curves[0]
        ax.plot(x, y, color="black", ls=":", marker=".", label="DMP")
        if len(curves) == 2:  # lower and upper bounds  # noqa: PLR2004
            ax.fill_between(curves[1][0], y, curves[1][1], color="black", alpha=0.2)
    ax.loglog()
    ax.set_xlabel(r"Physical error rate, $p$")
    ax.set_ylabel(r"Logical error rate, $\varepsilon_\mathrm{L}$")
    ax.legend(fontsize=10)
