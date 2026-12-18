function report = reproduce(options)
%REPRODUCE All numbers, tables and figures of the ATR paper from the data set, compared with the published values.
%   report = reproduce('Data', bidsRoot, 'Toolbox', toolboxFolder)
%   report = reproduce(..., Name, Value)
%   report = reproduce()
%
%   Runs, in the order of their dependencies, every step that writes a key (a number of the paper), a table or a
%   figure; collects the keys into <Out>/tex/atr_keys.tex; and compares every key with the published value in
%   tests/reference_keys.tex. The paths are stored by note.config.setup, so later runs need no options.
%
%   Options
%     'Data'         folder of the BIDS data set (OpenNeuro ds009211)
%     'Toolbox'      folder of atr-toolbox (the version in requirements.json)
%     'Derivatives'  folder of the atr-toolbox derivatives (default <Data>/derivatives/atr-toolbox)
%     'Out'          output folder (default <repository>/output)
%     'Figures'      also make the figures (default true; false is faster)
%
%   Outputs
%     report         table of the keys: key, reproduced and published value, and whether they are the same; also
%                    written to <Out>/reproduce_report.csv
%
%   Example
%     report = reproduce('Data', '~/data/ds009211', 'Toolbox', '~/code/atr-toolbox');
%
%   See also note.config.setup, note.numbers, note.tex.collect_keys.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.Figures (1, 1) logical  = true
    options.Data (1, :) char        = ''
    options.Toolbox (1, :) char     = ''
    options.Derivatives (1, :) char = ''
    options.Out (1, :) char         = ''
end
addpath(fileparts(mfilename('fullpath')));
config = note.config.setup('Data', options.Data, 'Toolbox', options.Toolbox, ...
    'Derivatives', options.Derivatives, 'Out', options.Out);

% --- the steps in the order of their dependencies: tissue ranges -> protocol table -> boundary voxels; the
%     figures read the tissue ranges, Figure 4 also the PD fit ---
steps = {@note.numbers.constants, @note.numbers.tissue_r1_ranges, @note.numbers.protocol_table, ...
    @note.numbers.boundary_voxels, @note.numbers.paper_numbers, @note.numbers.acquisition, ...
    @note.numbers.fatnav_motion, @note.numbers.pd_fit};
if options.Figures
    steps = [steps, {@fig1_principle, @fig2_transfer_curves, @fig3_histograms, @fig4_lookup_failures}];
end
% run each step with its timing; every step writes its own outputs to the work folder
for iStep = 1:numel(steps)
    startTime = tic;
    steps{iStep}(config);
    fprintf('%-34s %6.1f s\n', func2str(steps{iStep}), toc(startTime));
    close all
end
% all keys in one file, tex/atr_keys.tex
keyFile = note.tex.collect_keys(config);

% --- every reproduced key against the published value ---
reproduced = note.tex.read_keys(keyFile);
reference  = note.tex.read_keys(fullfile(config.repoRoot, 'tests', 'reference_keys.tex'));
keys       = reproduced.keys(isKey(reference.map, reproduced.keys));
values     = cellfun(@(key) reproduced.map(key), keys, 'UniformOutput', false);
published  = cellfun(@(key) reference.map(key), keys, 'UniformOutput', false);
report     = table(keys, values, published, strcmp(values, published), ...
    'VariableNames', {'key', 'reproduced', 'published', 'same'});

% --- summary; keys without a published value are not expected ---
missing = setdiff(reproduced.keys, keys);
fprintf('\n%d keys reproduced: %d identical, %d different; %d keys without a published value.\n', ...
    height(report), nnz(report.same), nnz(~report.same), numel(missing));
if any(~report.same)
    disp(report(~report.same, :));
end
writetable(report, fullfile(config.work, 'reproduce_report.csv'));
end
