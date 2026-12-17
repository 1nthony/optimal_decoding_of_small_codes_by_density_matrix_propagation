# Large data files (not in git)

Files of this folder are larger than 50 MB and are excluded from git (see `.gitignore`); only this README is tracked.

| File | Size | SHA-256 | Produced by | Used by |
|---|---|---|---|---|
| `2025-12-10,from=dmp,data=partial_syndromes,c=repetition,dist=5,r=5,p=0.001.pkl` | 1 051 176 446 bytes (1.05 GB) | `3b23cb480e3b5048d94821bd955bdd4deb018b50b6b066a8011bf4573ad16510` | DMP decoder (`dmp_decoder/`) | Figure 6; check of the $d = r = 5$ count of Figure 5 (`notebooks/paper_figures.ipynb`) |

Without this file, `paper_figures.ipynb` skips Figure 6 with a warning and makes all the other figures.

## `data=partial_syndromes`: the syndrome tree of the repetition code

The complete syndrome tree computed by DMP for the distance-five repetition code with $r = 5$ rounds of
syndrome extraction under circuit-level noise at $p = 10^{-3}$, without pruning. Each round adds $d - 1 = 4$
syndrome bits, so the complete syndrome histories have $(r + 1)(d - 1) = 24$ bits.

It is a pandas `DataFrame` (written with pandas 2.2.3, read with `pandas.read_pickle`) with one row per node of the tree,
i.e. per partial syndrome history of length 4, 8, ..., 24: $2^4 + 2^8 + \dots + 2^{24} = 17\,895\,696$ rows.
Columns:

| Column | Meaning |
|---|---|
| `syndrome` | the partial syndrome history, as a string of `0` and `1` |
| `len_syndrome` | its length (4, 8, 12, 16, 20 or 24) |
| `p_s` | its probability $p_s$ |
| `p_fail` | probability of a logical failure given it, $p(\mathrm{fail} \mid s)$, under optimal decoding |
| `prod` | its contribution to the logical error rate, $p_s \, p(\mathrm{fail} \mid s)$ |

For the complete histories (length 24), the sum of `prod` is the logical error rate.
`decoding_benchmarks.syndromes` reads this table. It builds the contribution of every prefix of a history
(`contribution_paths`) and counts the histories needed to reach the logical error rate within 1%
(`relevant_syndromes_count`, 19 956 histories, as in Figure 5).

Two other files were derived from this table during the work on the paper. They are not needed, because the
notebook recomputes what it uses from the table: `_rewards_dict.pkl` (640 MB, the mapping `syndrome → prod`) and
`_evolution_reward_tree.npz` (178 MB, the output of `contribution_paths` for all $2^{24}$ histories).

### Regenerating it

Run the DMP decoder on the repetition code with $d = 5$, $r = 5$, $p = 10^{-3}$ and no pruning, which stores every node of the
syndrome tree with the columns above (see `dmp_decoder/README.md`). From `dmp_decoder/`:

```bash
julia --project=triangular_T2 -e 'using Pkg; Pkg.instantiate()'
DMP_D=5 DMP_R=5 julia -t 8 --project=triangular_T2 repetition/dmp_repetition.jl tree 1e-3
```

This writes `dmp_decoder/repetition/partial_syndromes_d5_r5_p0.001.csv` (about 1 GB), which is saved as the table of this folder with pandas:

```python
import pandas as pd
df = pd.read_csv("dmp_decoder/repetition/partial_syndromes_d5_r5_p0.001.csv", dtype={"syndrome": str})
df.to_pickle("benchmarks/data/large/2025-12-10,from=dmp,data=partial_syndromes,c=repetition,dist=5,r=5,p=0.001.pkl")
```
