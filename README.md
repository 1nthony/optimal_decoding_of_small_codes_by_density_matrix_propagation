# Optimal Decoding of Small Codes by Density Matrix Propagation

Code and data behind the paper *Optimal Decoding of Small Codes by Density Matrix Propagation*.

> **Paper:** TODO: link (arXiv / journal) once available.

## What the paper does

Optimal (maximum-likelihood) decoding under circuit-level noise is generally intractable, so practical
decoders rely on heuristics whose distance from optimality is unclear. The paper introduces
**density matrix propagation (DMP)**: it propagates the density matrix through the memory experiment
to compute the optimal decoding of each syndrome history. It also prunes the syndrome tree, which gives
rigorous upper and lower bounds on the logical error rate when exact computation is too costly.

With DMP as the optimal reference, the paper benchmarks four decoders under circuit-level noise:
minimum-weight perfect matching (MWPM, PyMatching), BP+OSD, Tesseract and Planar. It does this on
three code families:

- the **repetition code** ($d = 3, 5$);
- the **triangular code** $\mathcal{T}$, a cellular-automaton code ($\mathcal{T}_1 = [5,2,3]$, $\mathcal{T}_2 = [9,2,5]$);
- the distance-three **rotated surface code**.

The heuristic decoders stay near-optimal for the repetition and surface codes. BP+OSD, however, degrades
significantly for the triangular code at relevant noise rates. The statistics of the syndrome tree show
that a small fraction of syndrome histories accounts for most of the logical error rate.

## Repository layout

```
.
├── README.md            this file
├── pyproject.toml       Python package of the benchmarks, with pinned direct dependencies
├── requirements.txt     complete pinned environment (Python 3.13.2)
├── .python-version      Python version
├── dmp_decoder/         the DMP decoder
└── benchmarks/          everything else behind the paper
    ├── notebooks/       simulation notebooks (one per code family) and the notebook making the figures
    ├── src/decoding_benchmarks/   circuits, noise models, decoder wrappers, data-file helpers
    ├── data/            circuits, raw results and derived data, by code family and noise model
    ├── figures/         the figures of the paper (PDF), and the sources of the drawings (SVG)
    └── third_party/     the Planar and Tesseract decoders
```

- [`dmp_decoder/README.md`](dmp_decoder/README.md): the DMP decoder, which produced all the DMP results in
  `benchmarks/data` (files tagged `from=dmp`).
- [`benchmarks/README.md`](benchmarks/README.md): the sampling-based decoders, circuits, notebooks, data and figures.
  It includes a table that maps each figure of the paper to the notebook and data files that produce it.

## Installation

You need Python 3.13 (tested with 3.13.2) and, for the drawings of Figures 11–14, the Cairo graphics library
(`brew install cairo` on macOS, `apt install libcairo2` on Debian/Ubuntu).

```bash
git clone https://github.com/1nthony/optimal_decoding_of_small_codes_by_density_matrix_propagation.git
cd optimal_decoding_of_small_codes_by_density_matrix_propagation
python3.13 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

`requirements.txt` pins the complete environment in which the results were produced, including Jupyter.
It also installs the package `decoding_benchmarks` (`benchmarks/src/`) in editable mode, so the notebooks work
from any working directory. For the pinned direct dependencies only, use `pip install -e ".[notebooks]"` instead.

The Tesseract decoder is a command-line program built with Bazel. You only need it to re-run the Tesseract
simulations; see [`benchmarks/README.md`](benchmarks/README.md#tesseract).

## Getting started

```bash
cd benchmarks/notebooks
jupyter lab
```

- `paper_figures.ipynb` remakes the figures of the paper from the stored data, in `benchmarks/figures/`.
  Figure 6 needs a 1 GB data file that is not in git; see [`benchmarks/data/large/README.md`](benchmarks/data/large/README.md).
- `repetition_code_circuit_level.ipynb`, `triangular_code_circuit_level.ipynb` and `surface_code_circuit_level.ipynb`
  check that the code rebuilds the stored circuits and plot the stored results. They re-run the simulations only
  when `RUN_SIMULATIONS = True`, either as a quick smoke test or at the full settings of the paper.

## Code and data availability

`benchmarks/` holds the code that generates the noisy circuits, runs the MWPM, BP+OSD, Tesseract and Planar
decoders and makes the figures, together with the data shown in all figures. `dmp_decoder/` holds the DMP implementation. One data file, used by Figure 6, is too large for git: see [`benchmarks/data/large/README.md`](benchmarks/data/large/README.md).
The decoder settings are given in the appendix "Decoder settings" of the paper.

## Citation

```bibtex
@article{benois2026optimal,
  title={Optimal Decoding of Small Codes by Density Matrix Propagation},
  author={Benois, Anthony and Cussenot, Pierre and Misguich, Gr{\'e}goire and Sangouard, Nicolas and Hansenne, Kiara},
  journal={arXiv preprint arXiv:2606.14455},
  year={2026}
}
```
