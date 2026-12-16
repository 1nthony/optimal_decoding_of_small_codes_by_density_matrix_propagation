# Benchmarks: circuits, sampling decoders, data and figures

This folder holds everything behind the paper except the DMP decoder (see [`../dmp_decoder/`](../dmp_decoder/README.md)):

- the noisy circuits (Stim) of the three code families: repetition, triangular and rotated surface code;
- the runs of the sampling-based decoders: MWPM (PyMatching), BP+OSD (stimbposd/ldpc), Tesseract and Planar;
- the data shown in the figures, including the DMP results, which are stored here too;
- the notebook that makes the figures of the paper.

Installation is described in the [main README](../README.md#installation).

## Layout

```
benchmarks/
├── notebooks/
│   ├── paper_figures.ipynb                   all the figures of the paper made from data or code
│   ├── repetition_code_circuit_level.ipynb   MWPM, BP+OSD, Tesseract, Planar runs (Figure 7)
│   ├── triangular_code_circuit_level.ipynb   MWPM, BP+OSD, Tesseract runs (Figure 3)
│   └── surface_code_circuit_level.ipynb      MWPM, Tesseract runs (Figure 8)
├── src/decoding_benchmarks/                  Python package (installed by requirements.txt)
│   ├── circuits.py      circuits and circuit-level noise models
│   ├── decoders.py      Tesseract and Planar wrappers
│   ├── runs.py          run settings, circuit checks, decoder runs
│   ├── data_files.py    file names (key=value metadata), saving and loading results
│   ├── syndromes.py     statistics of the syndrome tree (Figures 5, 6)
│   ├── drawing.py       Stim drawings to PDF (Figures 11-14)
│   ├── plotting.py      plot style of the paper, quick-look plots
│   └── paths.py         folders of the repository
├── data/
│   ├── repetition_code/circuit_level/{circuits,raw,derived}/
│   ├── triangular_code/circuit_level/{circuits,raw}/
│   ├── surface_code/circuit_level/{circuits,raw}/
│   └── large/           files over 50 MB, not in git (see large/README.md)
├── figures/             figNN_*.pdf: the figures of the paper; figNN_*.svg: sources of the drawings
└── third_party/
    ├── planar/          Planar decoder, vendored (see its README for attribution and license)
    └── tesseract-decoder/   the Tesseract build goes here (not in git, see below)
```

## Figures of the paper: code and data

Figure numbers are those of the final paper (appendix figures continue the main numbering).
Data paths are relative to `benchmarks/data/`. **Produced by** says which code wrote each data file:
a notebook of this folder, or the DMP decoder (`from=dmp` in the file name, code in `../dmp_decoder/`).

| Fig. | Content | Notebook (section) | Data files | Produced by | Output (`benchmarks/figures/`) |
|---|---|---|---|---|---|
| 1 | Temporal degeneracy (diagram) | none: drawn in TikZ in the LaTeX source | none | | none |
| 2 | Triangular codes $\mathcal{T}_1$, $\mathcal{T}_2$ (drawing) | none: Inkscape drawing | none | | `fig02_triangular_code_T1_T2.pdf` (source `.svg`) |
| 3 | Logical error rate, triangular code, (a) $r = 3$, (b) $r = d$ | `paper_figures.ipynb` (Figure 3) | `triangular_code/circuit_level/raw/`: `2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist={3,5},r=3.csv` | DMP | `fig03_triangular_code_logical_error_rates.pdf` |
| | | | `triangular_code/circuit_level/raw/`: `2026-04-15,...,dec=pymatching,dist=3,r=3,...txt`; `2026-04-13`/`2026-04-14,...,dec=bposd,dist={3,5},r={3,5},...txt`; `2026-04-14`/`2026-04-15,...,dec=tesseract,...txt` | `triangular_code_circuit_level.ipynb` | |
| 4 | Pruning: visited syndromes and cutoff for a 30% gap, $\mathcal{T}_2$ | `paper_figures.ipynb` (Figure 4) | `triangular_code/circuit_level/raw/2026-05-29,from=dmp,data=pruning,c=triangular,dist=5,r={2,3},gap=0.3.csv` | DMP | `fig04_triangular_code_pruning.pdf` |
| 5 | Relevant syndrome histories, repetition code, $p = 10^{-3}$ | `paper_figures.ipynb` (Figure 5) | `repetition_code/circuit_level/derived/2026-05-29,from=dmp,data=relevant_syndromes,c=repetition,p=0.001.csv` (the $d = r = 5$ count is checked against `large/...partial_syndromes...pkl` when present) | DMP | `fig05_repetition_code_relevant_syndromes.pdf` |
| 6 | Contributions of the partial syndrome histories, repetition code, $d = r = 5$ | `paper_figures.ipynb` (Figure 6) | `large/2025-12-10,from=dmp,data=partial_syndromes,c=repetition,dist=5,r=5,p=0.001.pkl` (1 GB, not in git) | DMP | `fig06_repetition_code_syndrome_contributions.pdf` |
| 7 | Logical error rate, repetition code, $r = d$ | `paper_figures.ipynb` (Figure 7) | `repetition_code/circuit_level/raw/`: `2025-09-05,from=dmp,...,dist=3,r=3.csv`, `2025-09-08,from=dmp,...,dist=5,r=5.csv` | DMP | `fig07_repetition_code_logical_error_rates.pdf` |
| | | | `repetition_code/circuit_level/raw/`: `2025-09-08,...,dec={pymatching,bposd,tesseract},dist={3,5},...txt`, `2025-09-09,...,dec=planar,...txt` | `repetition_code_circuit_level.ipynb` | |
| 8 | Logical error rate, surface code, $d = r = 3$, average of X- and Z-memory | `paper_figures.ipynb` (Figure 8) | `surface_code/circuit_level/raw/2026-11-10,from=dmp,data=err_rates_{x,z},...csv` | DMP | `fig08_surface_code_logical_error_rates.pdf` |
| | | | `surface_code/circuit_level/raw/`: `2026-11-14,data=err_rates_{x,z},...,dec=pymatching,...txt`, `2026-11-15,...,dec=tesseract,...txt` | `surface_code_circuit_level.ipynb` | |
| 9 | Triangular codes $\mathcal{T}_1$–$\mathcal{T}_3$ (drawing) | none: Inkscape drawing | none | | `fig09_triangular_code_T1_T2_T3.pdf` (source `.svg`) |
| 10 | Logical operators of $\mathcal{T}_8$ (drawing) | none: Inkscape drawing | none | | `fig10_triangular_code_logical_operators.pdf` (source `.svg`) |
| 11 | Matching graph, $\mathcal{T}_1$, $r = d$ | `paper_figures.ipynb` (Figures 11 and 12) | none (circuit built by `circuits.triangular_code_circuit_level`) | | `fig11_triangular_code_matching_graph_d3_stim.pdf`; retouched by hand for the paper: `fig11_triangular_code_matching_graph_d3.pdf` |
| 12 | Matching graph, $\mathcal{T}_2$, $r = d$ | `paper_figures.ipynb` (Figures 11 and 12) | none (same) | | `fig12_triangular_code_matching_graph_d5.pdf` |
| 13 | Circuit, one round, $\mathcal{T}_1$ | `paper_figures.ipynb` (Figures 13 and 14) | none (circuit built by `circuits.triangular_code_noiseless`) | | `fig13_triangular_code_circuit_d3_stim.pdf`; retouched by hand for the paper: `fig13_triangular_code_circuit_d3.pdf` |
| 14 | Circuit, one round, $\mathcal{T}_2$ | `paper_figures.ipynb` (Figures 13 and 14) | none (same) | | `fig14_triangular_code_circuit_d5_stim.pdf`; retouched by hand for the paper: `fig14_triangular_code_circuit_d5.pdf` |

Notes:

- The drawings of Figures 11, 13 and 14 in the paper are the Stim drawings made by the notebook (`*_stim.pdf`),
  retouched by hand in Inkscape: larger vertices (Figure 11) and larger labels (Figures 13, 14). The graph and the
  circuit are the same. Figure 12 is the Stim drawing as is.
- The PDFs in `figures/` are the versions used in the paper; `paper_figures.ipynb` overwrites the ones it makes.
  Remade with the pinned environment, Figures 4, 5 and 6 are byte-identical to the paper's files (apart from the
  creation date) and Figure 12 is pixel-identical. Figures 3, 7 and 8 match by eye; they differ only by shifts of
  less than 0.1 pt in the layout.

## Data

### Organisation

Data are grouped by **code family** (`repetition_code`, `triangular_code`, `surface_code`) and **noise model**
(`circuit_level`: the only noise model of the paper; see the appendix "Noise models"). Inside each:

- `circuits/<decoder>/`: the Stim circuits (`.stim`) that were sampled, one per distance, number of rounds and
  physical error rate. They are the inputs of the sampling decoders. Every simulation notebook checks that the code
  still builds exactly these circuits.
- `raw/`: direct outputs of the simulations: logical error rates of the sampling decoders (`.txt`) and of DMP (`.csv`),
  and the pruning statistics of DMP.
- `derived/`: numbers computed from raw outputs (the counts of Figure 5).

`large/` holds the files over 50 MB, which are kept out of git (see [`data/large/README.md`](data/large/README.md)).

### File names

File names start with the date of the run, followed by comma-separated `key=value` pairs:

```
2026-04-13,data=err_rates,c=triangular,dec=bposd,dist=3,r=3,shots=1.0e+09.txt
2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist=3,r=3.csv
2026-04-13,data=c,dist=3,r=3,noise=0.00015129.stim
```

| Key | Meaning | Values |
|---|---|---|
| `from` | code that produced the file, when it is not a notebook of this folder | `dmp`: the DMP decoder |
| `data` | kind of data | `err_rates` (logical error rate), `err_rates_x` / `err_rates_z` (X-/Z-memory of the surface code), `pruning`, `relevant_syndromes`, `partial_syndromes`, `c` (circuit) |
| `c` | code family | `repetition`, `triangular`, `surface_code` |
| `dec` | decoder | `pymatching` (MWPM), `bposd` (BP+OSD), `tesseract`, `planar`, `dmp` |
| `dist` | code distance $d$ | |
| `r` | number of rounds of syndrome extraction | |
| `shots` | largest number of samples per physical error rate in the file | |
| `noise`, `p` | physical error rate $p$ | |
| `exp` | memory experiment of the surface code | `x`, `z` |
| `gap` | target relative gap between the DMP bounds | `0.3` |

`data_files.read_params` parses a name into a dictionary (skipping the date). `data_files.get_data_filenames`
selects files by substrings of their names: for example, `filterin=["triangular", "data=err_rates,"]` with
`filterout=["from=dmp"]` selects the sampling-decoder results of the triangular code.

### File formats

- Sampling decoders (`.txt`, written by `numpy.savetxt`): header `# p_noise, p_best, p_low, p_high`, one row per
  physical error rate. `p_best` is the fraction of logical errors and `[p_low, p_high]` its error bar: the range of
  rates whose likelihood is within a factor 1000 of the best one (`sinter.fit_binomial`, `max_likelihood_factor=1000`).
  These are the shaded regions of the figures.
- DMP logical error rates (`.csv`): first column $p$, second column the logical error rate. The file for
  $\mathcal{T}_2$, $r = 3$ has two columns, `e_low` and `e_up`: lower and upper bounds from the pruned tree.
  Some files have generic headers (`Column1`, `Column2`).
- DMP pruning (`.csv`, UTF-8 with byte-order mark): `p, gap, cutoff, percent_kept`.
- Relevant syndromes (`.csv`): `dist, r, len_syndrome, n_syndromes_total, n_syndromes_relevant`.
- Partial syndromes (`.pkl`): see [`data/large/README.md`](data/large/README.md).

### Provenance and settings of the sampling runs

Each simulation notebook defines its runs at the top (`POINTS`): every circuit, with its distance, number of rounds,
physical error rate and number of shots. MWPM and BP+OSD run through `sinter` (all CPU cores); Tesseract runs as a
command-line program with 8 threads; Planar runs in parallel processes. All decoders use their default parameters
(see the appendix "Decoder settings" of the paper).

| Code | Decoder | $(d, r)$ | Shots per $p$ | Stop after | Notebook |
|---|---|---|---|---|---|
| repetition | MWPM | (3, 3), (5, 5) | $10^8$ | | `repetition_code_circuit_level.ipynb` |
| repetition | BP+OSD | (3, 3), (5, 5) | $10^8$ | 2000 errors | same |
| repetition | Tesseract | (3, 3), (5, 5) | $10^8$; $10^6$ for the 3 largest $p$ | | same |
| repetition | Planar | (3, 3), (5, 5) | $10^7$; $10^6$ for the 2 largest $p$ | | same |
| triangular | MWPM | (3, 3) | $10^9$ | 20 000 errors | `triangular_code_circuit_level.ipynb` |
| triangular | BP+OSD | (3, 3), (5, 3), (5, 5) | $10^9$ | 2000 errors | same |
| triangular | Tesseract | (3, 3), (5, 3), (5, 5) | $10^9$; $10^7$ and $10^5$ at the largest $p$ (see `TESSERACT_SHOTS`) | | same |
| surface (X and Z) | MWPM | (3, 3) | $10^8$ | | `surface_code_circuit_level.ipynb` |
| surface (X and Z) | Tesseract | (3, 3) | $10^8$; $10^6$ for the 6 largest $p$ | | same |

The result files do not record the number of shots of each point, only the largest one (`shots=` in the name).
The per-point numbers above, and the `max_errors` settings, were reconstructed from the stored error bars.
Tesseract and Planar become slow at large $p$, which is why fewer shots were used there.

Sampling is random (no fixed seed), so a re-run gives statistically consistent, not identical, numbers.

The triangular code is called `ldpc` in earlier versions of this code; it is `triangular` here, as in the paper.

## Running the notebooks

Every notebook runs top to bottom from the stored data, from any working directory:

```bash
cd benchmarks/notebooks
jupyter nbconvert --to notebook --execute --output-dir /tmp/executed paper_figures.ipynb
```

The three simulation notebooks have three modes, set at the top or with environment variables of the same names:

| `RUN_SIMULATIONS` | `SMOKE_TEST` | What runs | Output |
|---|---|---|---|
| `False` (default) | | check of the stored circuits, plots of the stored results | nothing written |
| `True` | `True` (default) | also every decoder on the 2 largest $p$ of the smallest distance, with $10^2$–$10^4$ shots (about a minute) | temporary folder, deleted afterwards |
| `True` | `False` | the full runs of the paper (days of CPU time at $10^8$–$10^9$ shots) | new circuits in `data/<code>/circuit_level/circuits/`, new results in `.../raw/`, dated today |

For example, the smoke test of the repetition code without Tesseract:

```bash
RUN_SIMULATIONS=1 SMOKE_TEST=1 DECODERS=pymatching,bposd,planar \
  jupyter nbconvert --to notebook --execute --output-dir /tmp/executed repetition_code_circuit_level.ipynb
```

Other environment variables: `DECODERS` (comma-separated list of the decoders to run), `TESSERACT_BIN` (path of the
Tesseract binary) and `DECODING_BENCHMARKS_DIR` (path of this `benchmarks/` folder, if the package is not used from this checkout).

`paper_figures.ipynb` selects the data shown in the paper by the dates in the file names (e.g. `"2026-04"`).
New runs carry the date of the day they were made, so they are not plotted until these filters are changed.

The circuits stored for the triangular code with $d = 3$ list the coordinates of their detectors in a different
order from the code here: $(c_1, c_2, c_0)$ instead of $(c_0, c_1, c_2)$. The coordinates only lay out the drawings
and do not change the decoding; apart from them, the circuits are identical. The notebook checks them with
`ignore_detector_coords=True`.

## Decoders

### MWPM and BP+OSD

PyMatching 2.2.2 and stimbposd 0.0.1 (with ldpc 0.1.60) are Python packages, installed by `requirements.txt`.
They run through `sinter.collect`.

### Tesseract

Tesseract is not a Python package: the notebooks call its command-line program, built with [Bazel](https://bazel.build).
The paper used commit [`becf5a345a82671d8749dd759ff7bec6332ba74f`](https://github.com/quantumlib/tesseract-decoder/commit/becf5a345a82671d8749dd759ff7bec6332ba74f)
of <https://github.com/quantumlib/tesseract-decoder> (2025-05-19, Apache-2.0 license). To build it where the notebooks look for it:

```bash
cd benchmarks/third_party
git clone https://github.com/quantumlib/tesseract-decoder.git
cd tesseract-decoder
git checkout becf5a345a82671d8749dd759ff7bec6332ba74f
bazel build src:all
ls bazel-bin/src/tesseract   # the binary used by decoding_benchmarks.decoders.run_tesseract
```

The binary can also live anywhere else: set `TESSERACT_BIN=/path/to/tesseract`. It is called as
`tesseract --circuit <file.stim> --sample-num-shots <N> --threads 8`, with all other parameters at their defaults.
`benchmarks/third_party/tesseract-decoder/` is ignored by git.

These build steps were not tested from a fresh clone while preparing this repository. The notebooks were tested
with a binary built from the commit above.

### Planar

Planar is vendored in `third_party/planar/` (unmodified files from <https://github.com/CHY-i/planar>, commit `93d6c64`).
See [`third_party/planar/README.md`](third_party/planar/README.md) for its authors and license status.
It needs the circuit with the CNOT noise written as `DEPOLARIZE2` (`circuits.repetition_code_circuit_level_depolarize2`),
which is the same noise model.

## Code and data availability statement of the paper

> The code used to generate the noisy circuits, to run the MWPM, BP+OSD, Tesseract and Planar decoders, and to
> produce the figures, together with the data shown in all figures, is publicly available at TODO.
> The implementation of DMP is available at TODO.

This folder is the first part: circuits (`src/decoding_benchmarks/circuits.py`, `data/*/circuit_level/circuits/`),
runs of the four sampling decoders (`notebooks/*_circuit_level.ipynb`), figures (`notebooks/paper_figures.ipynb`),
and the data of all figures (`data/`). The one exception is the 1 GB file of Figure 6, which will be downloadable from TODO.
The DMP implementation will be added to `../dmp_decoder/`.
