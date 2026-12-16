"""Statistics of the syndrome histories explored by DMP (Figures 5 and 6 of the paper).

The input is the table of partial syndrome histories of the distance-five repetition code with
``r = 5`` rounds at ``p = 1e-3``, computed by the DMP decoder (see ``data/large/README.md``).
It has one row per node of the syndrome tree, with columns

- ``syndrome``: the partial syndrome history, as a string of bits;
- ``len_syndrome``: its length (4, 8, ..., 24);
- ``p_s``: its probability;
- ``p_fail``: the probability of a logical failure given it, ``p(fail | s)``;
- ``prod``: the contribution ``p_s * p(fail | s)`` to the logical error rate.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def contribution_paths(df: pd.DataFrame, chunk: int = 4, histories: np.ndarray | None = None) -> np.ndarray:
    """Contribution ``p_s p(fail|s)`` of every prefix of complete syndrome histories.

    A complete history is identified by the integer whose binary expansion is its bits.
    Column ``k`` of the result holds the contribution of its prefix of length ``chunk * (k + 1)``.

    Args:
        df: The table of partial syndrome histories (see the module docstring).
        chunk: Number of syndrome bits added per round.
        histories: Integers of the complete histories to follow (default: all ``2**n`` of them).

    Returns:
        Array of shape ``(len(histories), n // chunk)``, where ``n`` is the length of the complete histories.

    """
    lengths = sorted(df["len_syndrome"].unique())
    n = lengths[-1]
    if lengths != list(range(chunk, n + 1, chunk)):
        msg = f"Unexpected syndrome lengths {lengths}."
        raise ValueError(msg)
    full = np.arange(2**n, dtype=np.int64) if histories is None else np.asarray(histories, dtype=np.int64)
    paths = np.empty((len(full), len(lengths)))
    for k, length in enumerate(lengths):
        level = df[df["len_syndrome"] == length]
        values = np.empty(2**length)
        values[[int(s, 2) for s in level["syndrome"]]] = level["prod"].to_numpy()
        paths[:, k] = values[full >> (n - length)]
    return paths


def relevant_syndromes_count(df: pd.DataFrame, length: int, tolerance: float = 0.01, num: int = 500) -> int:
    """Number of most-contributing syndrome histories needed to reach the logical error rate within ``tolerance``.

    The histories of the given length are sorted by decreasing contribution; the number is the
    first of ``num`` geometrically spaced counts for which the partial sum is within the relative
    ``tolerance`` of the logical error rate (the procedure used for Figure 5).

    Args:
        df: The table of partial syndrome histories.
        length: Length of the complete syndrome histories.
        tolerance: Tolerated relative error on the logical error rate.
        num: Number of geometrically spaced counts that are tested.

    Returns:
        The number of syndrome histories.

    """
    contributions = np.sort(df.loc[df["len_syndrome"] == length, "prod"].to_numpy())[::-1]
    counts = np.geomspace(1, len(contributions), num=num, dtype=int)
    cumulative = np.cumsum(contributions)
    relative_error = (cumulative[-1] - cumulative[counts - 1]) / cumulative[-1]
    return int(counts[np.nonzero(relative_error < tolerance)[0][0]])
