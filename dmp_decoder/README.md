# DMP decoder

DMP computes the optimal (maximum-likelihood) decoding of every syndrome history of a memory experiment.
It propagates the density matrix through the noisy syndrome-extraction circuit, so it needs no detector
error model and no decomposition of hyperedges. It explores the syndrome tree depth first. When the tree is
pruned, it returns rigorous lower and upper bounds on the logical error rate (see the paper, Section
"Density matrix propagation decoding"). The implementation is in Julia (≥ 1.10).

```
dmp_decoder/
├── repetition/      repetition code [d,1,d]          dmp_repetition.jl
├── triangular_T1/   triangular code T1 = [5,2,3]     dmp_T1.jl
├── triangular_T2/   triangular code T2 = [9,2,5]     dmp_T2_core.jl, params.jl, run_T2.jl, run_T2.sh (Slurm)
└── surface/         rotated surface code [[9,1,3]]   dmp_surface_circuit.jl, params_surface.jl, run_surface.jl, run_surface.pbs (PBS)
```

## Installation

`triangular_T2/Project.toml` and `Manifest.toml` pin the packages of the repetition, T1 and T2 scripts.
The manifest is the environment of the $\mathcal{T}_2$ cluster runs (Julia 1.12.4); other Julia versions warn
that it was resolved with a different version, and work (tested with Julia 1.13.4). From this folder, once:

```bash
julia --project=triangular_T2 -e 'using Pkg; Pkg.instantiate()'
```

`surface/` has its own environment, with Julia standard libraries only (nothing to install).

## Data produced by DMP

All DMP results of the paper were computed with this code. Their file names carry `from=dmp` (and `dec=dmp`
for logical error rates), and they are stored with the rest of the data in `../benchmarks/data/`
(see `../benchmarks/README.md` for the naming of the files). Commands are run from this folder; `-t 8` uses
8 threads.

| Figure | File (`benchmarks/data/...`) | Content | Command |
|---|---|---|---|
| 3 | `triangular_code/circuit_level/raw/2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist=3,r=3.csv` | logical error rate vs $p$, $\mathcal{T}_1$, $r = 3$ (exact) | `julia -t 8 --project=triangular_T2 triangular_T1/dmp_T1.jl` |
| 3 | `triangular_code/circuit_level/raw/2026-04-08,from=dmp,data=err_rates,c=triangular,dec=dmp,dist=5,r=3.csv` | lower and upper bounds (`e_low`, `e_up`) vs $p$, $\mathcal{T}_2$, $r = 3$: the smallest cutoff of each sweep below | T2, see below |
| 4 | `triangular_code/circuit_level/raw/2026-05-29,from=dmp,data=pruning,c=triangular,dist=5,r={2,3},gap=0.3.csv` | pruning cutoff and percentage of visited syndrome histories for a gap of about 30%, $\mathcal{T}_2$, taken from the sweeps below | T2, see below |
| 3, 4 | `triangular_code/circuit_level/raw/2026-03-24,from=dmp,data=pruning_sweeps,c=triangular,dist=5.csv` | all pruning sweeps of $\mathcal{T}_2$: `r, p, cutoff, log_err, upperbound, gap, percent_kept, elapsed_time_s` | T2, see below |
| 5, 6 | `large/2025-12-10,from=dmp,data=partial_syndromes,c=repetition,dist=5,r=5,p=0.001.pkl` (1 GB, not in git) | every partial syndrome history of the repetition code, $d = r = 5$, $p = 10^{-3}$ | `DMP_D=5 DMP_R=5 julia -t 8 --project=triangular_T2 repetition/dmp_repetition.jl tree 1e-3`, then the conversion below |
| 5 | `repetition_code/circuit_level/derived/2026-05-29,from=dmp,data=relevant_syndromes,c=repetition,p=0.001.csv` | number of syndrome histories needed to reach the logical error rate within 1% | same command with `DMP_D`, `DMP_R` = 3, 3; 5, 3; 5, 5, then `relevant_syndromes_count` |
| 7 | `repetition_code/circuit_level/raw/2025-09-05,from=dmp,data=err_rates,c=repetition,dec=dmp,dist=3,r=3.csv` | logical error rate vs $p$, repetition code, $d = r = 3$ (exact) | `DMP_D=3 DMP_R=3 julia -t 8 --project=triangular_T2 repetition/dmp_repetition.jl P1 P2 …` |
| 7 | `repetition_code/circuit_level/raw/2025-09-08,from=dmp,data=err_rates,c=repetition,dec=dmp,dist=5,r=5.csv` | same, $d = r = 5$ | same with `DMP_D=5 DMP_R=5` |
| 8 | `surface_code/circuit_level/raw/2026-11-10,from=dmp,data=err_rates_{x,z},c=surface_code,dec=dmp,dist=3,r=3.csv` | logical error rate vs $p$, rotated surface code, $d = r = 3$, X- and Z-memory (exact) | surface code, see below |

The DMP data points of Figure 3 took over 125 000 hours on a single workstation CPU. The noise models are
described in the appendix "Noise models" of the paper.

## Repetition code and $\mathcal{T}_1$

Single scripts. The distance (`DMP_D`, repetition code only) and the number of noisy rounds `r` (`DMP_R`)
are environment variables, by default 3 and 3. The physical error rates are the command-line arguments
(default: the values in `main()`). The output `log_err_d<d>_r<r>.csv` (repetition code) or
`log_err_T1_r<r>.csv` ($\mathcal{T}_1$), with columns `p, log_err`, is written next to the script. The threads
share the branches of the first round. With the commands of the table, both scripts reproduce the stored
files for $d = r = 3$ and $\mathcal{T}_1$ to machine precision.

`dmp_repetition.jl tree P` writes the whole syndrome tree at $p$ = `P`, without pruning, to
`partial_syndromes_d<d>_r<r>_p<P>.csv`: one row per partial syndrome history of length
$d - 1, 2(d - 1), \dots, (r + 1)(d - 1)$, with the columns of `../benchmarks/data/large/README.md`
(`syndrome, len_syndrome, p_s, p_fail, prod`). For $d = r = 5$ it has 17 895 696 rows (about 1 GB). The table
of Figure 6 is this file saved with pandas:

```python
import pandas as pd
df = pd.read_csv("partial_syndromes_d5_r5_p0.001.csv", dtype={"syndrome": str})
df.to_pickle("2025-12-10,from=dmp,data=partial_syndromes,c=repetition,dist=5,r=5,p=0.001.pkl")
```

`decoding_benchmarks.syndromes.relevant_syndromes_count` applied to the tables for $(d, r) = (3, 3)$ and
$(5, 3)$ gives the stored counts of Figure 5, 63 and 3119.

## $\mathcal{T}_2$ (pruned, distributed)

`dmp_T2_core.jl` holds the circuit, the noise and the pruned depth-first search, and `params.jl` the code
parameters. `run_T2.jl R PEXP CUTOFFS` runs `r` = `R` noisy rounds at $p = 10^{-\mathrm{PEXP}}$ for a
comma-separated list of cutoffs. It shares the branches of the first two rounds among Julia workers (one per
Slurm task, or `NWORKERS` local ones) and appends one row per cutoff to
`triangular_T2/results/pruning_ps_r<R>plus1_p10-<PEXP>.csv`, with columns
`cutoff, log_err, upperbound, gap, percent_kept, elapsed_time`:

```bash
cd triangular_T2
mkdir -p logs && sbatch run_T2.sh 3 3.0 1e-8,1e-10,1e-12      # Slurm: r = 3, p = 1e-3, three cutoffs
NWORKERS=6 julia --project=. run_T2.jl 2 3.0 1e-4             # local, 6 worker processes
```

`log_err` and `upperbound` are the lower and upper bounds of the logical error rate (equal for cutoff 0),
`gap = (upperbound - log_err) / log_err`, and `percent_kept` is the percentage of complete syndrome
histories that were not pruned. The sweeps of the paper are collected in the `pruning_sweeps` file of the
table above. A single point at $r = 3$ takes between about 1 400 and 30 000 CPU hours.

## Surface code

`dmp_surface_circuit.jl` holds the circuit of Stim's `surface_code:rotated_memory_{z,x}` memory experiment,
the circuit-level noise of the appendix "Noise models" and the depth-first search, and `params_surface.jl`
the code parameters. To keep the cost low, the density matrix is stored as a sparse set of offsets and the
symmetry of the first round is used (see the appendix "Surface code"). `run_surface.jl B R PEXP CUTOFFS`
runs the Z- (`B = z`) or X-memory (`B = x`) experiment with `r` = `R` noisy rounds at
$p = 10^{-\mathrm{PEXP}}$ for a comma-separated list of cutoffs. It shares the branches of the first round
among `NWORKERS` local Julia workers (one per extra CPU in a PBS job) and appends one row per cutoff to
`surface/results/surface_<B>_r<R>plus1_p10-<PEXP>.csv`, with the columns of $\mathcal{T}_2$:

```bash
cd surface
qsub -l select=1:ncpus=9:mem=24gb -v RUN_ARGS="z 3 3.0 0" run_surface.pbs   # PBS: Z-memory, r = 3, p = 1e-3, exact
NWORKERS=6 julia --project=. run_surface.jl x 3 3.0 0                       # local, 6 worker processes
```

The data of Figure 8 are the exact runs (cutoff 0) with `R = 3`, `B = z` and `x`, and `PEXP` = 1.0, 1.5, …, 5.5.
