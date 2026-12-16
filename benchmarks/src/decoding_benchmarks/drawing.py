"""Drawings of circuits and matching graphs made with Stim (Figures 11 to 14 of the paper).

The conversion from SVG to PDF uses CairoSVG, which needs the Cairo graphics library
(on macOS: ``brew install cairo``; on Debian/Ubuntu: ``apt install libcairo2``).
"""

from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path
from typing import Callable

import stim


def _svg_to_pdf(svg: str, filename: Path | str) -> None:
    """Convert an SVG string to a PDF file with CairoSVG."""
    if sys.platform == "darwin" and "DYLD_LIBRARY_PATH" not in os.environ and Path("/opt/homebrew/lib").is_dir():
        # Let cairocffi find the Homebrew installation of Cairo on Apple silicon.
        os.environ["DYLD_LIBRARY_PATH"] = "/opt/homebrew/lib"
    import cairosvg  # noqa: PLC0415

    with tempfile.TemporaryDirectory() as tmp:
        file_svg = Path(tmp) / "drawing.svg"
        file_svg.write_text(svg + "\n")
        Path(filename).parent.mkdir(parents=True, exist_ok=True)
        cairosvg.svg2pdf(url=str(file_svg), write_to=str(filename))


def dem_to_pdf(dem: stim.DetectorErrorModel, filename: Path | str) -> None:
    """Save the matching graph of a detector error model (``matchgraph-svg`` diagram) as a PDF file.

    Args:
        dem: The detector error model.
        filename: The output PDF file.

    """
    if not isinstance(dem, stim.DetectorErrorModel):
        msg = "dem must be a stim.DetectorErrorModel"
        raise TypeError(msg)
    _svg_to_pdf(str(dem.diagram("matchgraph-svg")), filename)


def circuit_to_pdf(circuit: stim.Circuit, filename: Path | str) -> None:
    """Save the drawing of a circuit (``timeline-svg`` diagram) as a PDF file.

    Args:
        circuit: The circuit.
        filename: The output PDF file.

    """
    if not isinstance(circuit, stim.Circuit):
        msg = "circuit must be a stim.Circuit"
        raise TypeError(msg)
    _svg_to_pdf(str(circuit.diagram("timeline-svg")), filename)


def transform_detector_coords(
    dem: stim.DetectorErrorModel,
    transform: Callable[[list[float]], list[float]],
) -> stim.DetectorErrorModel:
    """Change the coordinates of the detectors of a detector error model, e.g. to lay out a drawing.

    Args:
        dem: The detector error model.
        transform: Function mapping the coordinates of a detector to new coordinates.

    Returns:
        A flattened copy of ``dem`` with transformed detector coordinates.

    """
    new_dem = stim.DetectorErrorModel()
    for instruction in dem.flattened():
        if instruction.type == "detector":
            new_dem.append("detector", transform(instruction.args_copy()), instruction.targets_copy())
        else:
            new_dem.append(instruction)
    return new_dem


def zoom_circuit(circuit: stim.Circuit, zoom: int = 300) -> object:
    """Display a wide circuit drawing in a notebook, with horizontal scrolling.

    Args:
        circuit: The circuit to display.
        zoom: Width of the drawing in percent of the cell width.

    Returns:
        The display handle.

    """
    from IPython.display import HTML, display  # noqa: PLC0415

    html_content = f"""
    <div style="overflow-x: auto; overflow-y: hidden; background-color: white;">
        <div style="white-space: nowrap;width: {zoom}%;">{circuit.diagram("timeline-svg")}</div>
    </div>
    """
    return display(HTML(html_content))
