# atr-note-code

Code that reproduces every number, table and figure of

> T. E. Lund, R. Sangill, M. S. Vinding. **The arctan-ratio contrast: MP2RAGE R1 mapping without R1-nulling.**
> arXiv:[2612.24515](https://arxiv.org/abs/2612.24515) [physics.med-ph], 2026; doi:[10.48550/arXiv.2612.24515](https://doi.org/10.48550/arXiv.2612.24515).

from the public data set, with the R1 maps made by [atr-toolbox](https://github.com/torbenelund/atr-toolbox).

## What you need

* MATLAB R2021a or later (tested with R2025a), with the Image Processing Toolbox and the Statistics and Machine
  Learning Toolbox.
* [atr-toolbox](https://github.com/torbenelund/atr-toolbox), the version in `requirements.json`.
* The data set `ds-atr-mp2rage` from OpenNeuro ([ds009211](https://openneuro.org/datasets/ds009211), version 1.0.1,
  doi:[10.18112/openneuro.ds009211.v1.0.1](https://doi.org/10.18112/openneuro.ds009211.v1.0.1)), with its
  derivatives `derivatives/atr-toolbox` (R1 maps, B1+ maps, tissue maps, NLM-filtered maps and FatNav motion
  estimates).

## Reproduce the paper

```matlab
cd atr-note-code
reproduce('Data', '/path/to/ds-atr-mp2rage', 'Toolbox', '/path/to/atr-toolbox');
```

The paths are stored in `config/paths.json` (not part of the repository), so later runs need only `reproduce()`. Everything is written to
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

| File | What it does |
|---|---|
| `reproduce.m` | runs every step in order, collects the keys and compares them with the published values |
| `+note/config.m` | the paths (data set, derivatives, toolbox, output) and the settings in `config/` |
| `+note/data.m` | reads the data set and its derivatives: images, R1 and tissue maps, look-up tables |
| `+note/numbers.m` | the numbers and tables of the paper: constants, tissue R1 ranges, Table 1, boundary voxels, R1-nulling and medians, acquisition facts, FatNav motion, the PD fit used by Figure 4 |
| `+note/tex.m` | LaTeX keys and table bodies; collects and reads the keys |
| `+note/util.m` | smoothing, percentiles, turning points of a curve, receive-field fit |
| `+note/fig.m` | figure style and drawing helpers |
| `figures/fig1_principle.m` ... `fig4_lookup_failures.m` | Figures 1-4 and the supplementary versions of Figure 3 |
| `config/` | protocols, analysis settings and the subjects and regions shown in Figures 3 and 4 |
| `tests/reference_keys.tex` | the published values of the keys the paper uses |

`help note.numbers` (and the same for the other modules) lists the functions of each module; `help
note.numbers.<name>` tells what a step reads and writes.

## Citing

Please cite the paper and the archived version of this repository that you used (each version has its own DOI on
Zenodo; all versions: doi:[10.5281/zenodo.25207995](https://doi.org/10.5281/zenodo.25207995)). The R1 maps are made
with atr-toolbox;
please cite it as given in its README.

## Acknowledgements

As described in the paper, the code was developed with the assistance of Claude Code (Anthropic; Claude Opus 5.5),
following the Frame–Explore–Refine–Commit (FERC) framework. The author defined the methods, reviewed and validated
all code against the published results, and takes full responsibility for it.

## Licence

MIT (see `LICENSE`).
