# Planar decoder (third-party code)

This folder holds an unmodified copy of part of the **Planar** decoder. Planar does exact maximum-likelihood
decoding of codes with a planar matching graph. It is used here for the repetition code (Figure 7 of the paper,
reference "Planar" in the appendix "Decoder settings").

- **Authors:** Dongyang Feng, Hanyan Cao, Pan Zhang.
- **Paper:** D. Feng, H. Cao and P. Zhang, *Planar: A software for exact decoding quantum error correction codes
  with planar structure*, Chinese Physics B **34**, 050311 (2025), doi:[10.1088/1674-1056/adcb26](https://doi.org/10.1088/1674-1056/adcb26).
- **Source:** <https://github.com/CHY-i/planar>, branch `main`, commit `93d6c648b58d5cdd3394e9fd139f97000d483679`.
  The files below are byte-identical to that commit.

| File here | File upstream |
|---|---|
| `planar/__init__.py`, `planar/kacward.py`, `planar/planar_decoder.py`, `planar/utils.py` | same paths |
| `experiments/codes.py` (only the class `rep_cir` is used) | `experiments/codes.py` |

The rest of the upstream repository (other experiment scripts and notebooks) is not included.
`decoding_benchmarks.decoders.run_planar_repetition_code` imports these files; nothing needs to be installed.
