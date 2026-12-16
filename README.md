# atr-note-code

Code that reproduces every number, table and figure of

> T. E. Lund, R. Sangill, M. S. Vinding. **The arctan-ratio contrast: MP2RAGE R1 mapping without R1-nulling.**
> arXiv:[2612.24515](https://arxiv.org/abs/2612.24515) [physics.med-ph], 2026; doi:[10.48550/arXiv.2612.24515](https://doi.org/10.48550/arXiv.2612.24515).

from the public data set, with the R1 maps made by [atr-toolbox](https://github.com/torbenelund/atr-toolbox).

## What you need

* MATLAB R2021a or later (tested with R2025a), with the Image Processing Toolbox and the Statistics and Machine
  Learning Toolbox.
* [atr-toolbox](https://github.com/torbenelund/atr-toolbox), the version in `requirements.json`.
* The data set `ds-atr-mp2rage` from OpenNeuro ([ds009211](https://openneuro.org/datasets/ds009211), version 1.0.1, doi:[10.18112/openneuro.ds009211.v1.0.1](https://doi.org/10.18112/openneuro.ds009211.v1.0.1)), with its derivatives
  `derivatives/atr-toolbox` (R1 maps, B1+ maps, tissue maps, NLM-filtered maps and FatNav motion estimates).

## Reproduce the paper

```matlab
cd atr-note-code
reproduce('Data', '/path/to/ds-atr-mp2rage', 'Toolbox', '/path/to/atr-toolbox');
```

The paths are stored in `config/paths.json`, so later runs need only `reproduce()`. Everything is written to
`output/`:

| Folder | Content |
|---|---|
| `output/tex/atr_keys.tex` | every number of the paper as a LaTeX key (`\atrset{key}{value}`) |
| `output/tables/` | the LaTeX bodies of the tables |
| `output/figures/` | Figures 1-4 and the supplementary versions of Figure 3 (PDF and PNG) |
| `output/results/` | intermediate results (JSON) |
| `output/reproduce_report.csv` | each key with its reproduced and published value |

At the end, `reproduce` compares every key with the published value (`tests/reference_keys.tex`) and lists any
that differ. `reproduce('Figures', false)` skips the figures.

To make the derivatives yourself from the complex images of the data set:

```matlab
atr.run_bids('/path/to/ds-atr-mp2rage', 'EtaLine', ..., 'NLMSeries', {'A600', 'B600', 'C600'}, ...
    'NLMReference', {'A900', 'B900', 'C900'}, 'NLMKappa', ...);
```

with the eta(R1) lines and NLM strengths of the papers (see the toolbox documentation); this takes about 20 minutes.

## Files

| File | Writes |
|---|---|
| `reproduce.m` | runs everything in order and compares the keys |
| `note_setup.m` | the paths (data set, derivatives, toolbox, output) |
| `analysis/constant_keys.m` | the method constants the paper quotes |
| `analysis/tissue_r1_ranges.m` | R1 ranges of CSF, GM and WM |
| `analysis/protocol_table.m` | Table 1 (protocols) and their model properties |
| `analysis/boundary_voxels.m` | voxels near the ends of the ATR segment |
| `analysis/paper_numbers.m` | tables of R1-nulling and median R1 |
| `analysis/acquisition_keys.m` | acquisition facts from the sidecars |
| `analysis/fatnav_motion.m` | motion during the scans (FatNav) |
| `analysis/pd_fit.m` | receive field and PD fit used by Figure 4 |
| `figures/fig1_principle.m` ... `fig4_lookup_failures.m` | Figures 1-4 |
| `collect_keys.m` | collects the keys into one file |
| `+note/` | reading the data set, LaTeX keys and tables, figure style, utilities |
| `config/` | protocols, analysis settings and the subjects and protocols shown in Figures 3 and 4 |
| `tests/reference_keys.tex` | the published values of the keys the paper uses |

## Citing

Please cite the paper and the archived version of this repository (Zenodo DOI to be added). The R1 maps are made
with atr-toolbox; please cite it as given in its README.

## Acknowledgements

As described in the paper, the code was developed with the assistance of Claude Code (Anthropic; Claude Opus 5.5),
following the Frame–Explore–Refine–Commit (FERC) framework. The author defined the methods, reviewed and validated
all code against the published results, and takes full responsibility for it.

## Licence

MIT (see `LICENSE`).
