# Changelog

## 2.0.0

The results are unchanged: every key, table, results file and figure is identical to version 1.0.0 (checked bit for
bit on ds009211 1.0.1).

### Changed

* Needs atr-toolbox 2.0.0 (new module names, e.g. `atr.model.signal`, `atr.io.read_image`).
* Fewer, deeper modules: `+note/config.m` (paths and settings), `+note/data.m` (reading the data set),
  `+note/numbers.m` (all numbers and tables of the paper), `+note/tex.m` (keys, tables, collecting and reading keys),
  `+note/util.m`, `+note/fig.m`. `note_setup.m`, `collect_keys.m`, `+note/io.m` and `analysis/` are gone;
  `note_setup()` is now `note.config.setup()`.
* Help texts in one pattern (usage, Inputs, Options, Outputs); full variable names; error ids `note:...`.
* The figures read eta and the tissue and brain thresholds from `config/analysis.json`.
* The subjects and the protocols of each session are read from `config/protocols.json`.
* Optional inputs are Name-Value options, validated in `arguments` blocks: `note.data.derivative(..., 'Suffix', s)`,
  `note.config.protocols(config, 'Session', s)`, `note.numbers.pd_fit(config, 'Session', s)`,
  `fig3_histograms(config, 'Role', r)`, `fig4_lookup_failures(config, 'ParameterFile', f)`,
  `note.fig.save_figure(..., 'Resolution', dpi)`, `note.fig.draw_frame(ax, 'LineWidth', w, 'Colour', c)`,
  `note.fig.nice_ticks(high, 'MaxBins', n)`, `note.fig.colour_strip(..., 'Orientation', o)` and
  `note.util.fit_receive(..., 'SigmaVoxels', s, 'Iterations', n)`. Every public function has an `arguments` block.

### Fixed

* `note.config.setup`: `~` in paths is expanded; a new data set clears stale derivative and output paths.
* Table S1: the session breaks come from the protocol list, not from the protocol names.
* FatNav motion: the help text cites one reference (Jenkinson et al. 2002) and says, as computed, that the sphere is
  centred on the world origin.

## 1.0.0

Version cited in the paper (doi:10.5281/zenodo.25207996).
