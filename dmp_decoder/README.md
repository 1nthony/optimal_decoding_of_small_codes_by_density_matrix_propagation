# DMP decoder

The implementation of the density matrix propagation (DMP) decoder will be added to this folder.

DMP computes the optimal (maximum-likelihood) decoding of every syndrome history of a memory experiment.
It propagates the density matrix through the noisy syndrome-extraction circuit, so it needs no detector
error model and no decomposition of hyperedges. When the syndrome tree is pruned, it returns rigorous
lower and upper bounds on the logical error rate (see the paper, Section "Density matrix propagation decoding").

## Data produced by DMP

All DMP results in this repository were computed with this decoder. Their file names carry `from=dmp`
(and `dec=dmp` for logical error rates). They are stored with the rest of the data in `../benchmarks/data/`:

| Figure | File (`benchmarks/data/...`) | Content |
|---|---|---|
| 3 | `triangular_code/circuit_level/raw/2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist=3,r=3.csv` | logical error rate vs $p$, $\mathcal{T}_1$, $r = 3$ (exact) |
| 3 | `triangular_code/circuit_level/raw/2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist=5,r=3.csv` | lower and upper bounds (`e_low`, `e_up`) vs $p$, $\mathcal{T}_2$, $r = 3$ (pruned tree) |
| 4 | `triangular_code/circuit_level/raw/2026-05-29,from=dmp,data=pruning,c=triangular,dist=5,r=2,gap=0.3.csv` | pruning cutoff and percentage of visited syndrome histories for a 30% gap, $\mathcal{T}_2$, $r = 2$ |
| 4 | `triangular_code/circuit_level/raw/2026-05-29,from=dmp,data=pruning,c=triangular,dist=5,r=3,gap=0.3.csv` | same, $r = 3$ |
| 5 | `repetition_code/circuit_level/derived/2026-05-29,from=dmp,data=relevant_syndromes,c=repetition,p=0.001.csv` | number of syndrome histories needed to reach the logical error rate within 1% |
| 6 (and 5) | `large/2025-12-10,from=dmp,data=partial_syndromes,c=repetition,dist=5,r=5,p=0.001.pkl` (1 GB, not in git) | every partial syndrome history of the repetition code, $d = r = 5$, $p = 10^{-3}$, with its probability and contribution to the logical error rate |
| 7 | `repetition_code/circuit_level/raw/2025-09-05,from=dmp,data=err_rates,c=repetition,dec=dmp,dist=3,r=3.csv` | logical error rate vs $p$, repetition code, $d = r = 3$ (exact) |
| 7 | `repetition_code/circuit_level/raw/2025-09-08,from=dmp,data=err_rates,c=repetition,dec=dmp,dist=5,r=5.csv` | same, $d = r = 5$ |
| 8 | `surface_code/circuit_level/raw/2026-11-10,from=dmp,data=err_rates_x,c=surface_code,dec=dmp,dist=3,r=3.csv` | logical error rate vs $p$, rotated surface code, $d = r = 3$, X-memory (exact) |
| 8 | `surface_code/circuit_level/raw/2026-11-10,from=dmp,data=err_rates_z,c=surface_code,dec=dmp,dist=3,r=3.csv` | same, Z-memory |

The DMP data points of Figure 3 took over 125 000 hours on a single workstation CPU. The noise models are
described in the appendix "Noise models" of the paper.

For Figure 5, only the table for $d = r = 5$ is stored (`large/...pkl`); `paper_figures.ipynb` recomputes the
count for $d = r = 5$ from it. The counts for $d = 3$, $r = 3$ (63) and $d = 5$, $r = 3$ (3119) are stored
without the tables they were computed from. TODO: confirm that they come from DMP runs, and store those tables if they are available.

See `../benchmarks/README.md` for the naming of the data files and for the figure → notebook → data table.
