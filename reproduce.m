function report = reproduce(options)
%REPRODUCE All numbers, tables and figures of the ATR paper from the data set, compared with the published values.
%   report = reproduce() runs, in the order of their dependencies, every function that writes a key (a number of
%   the paper), a table or a figure; collects the keys into output/tex/atr_keys.tex; and compares every key with
%   the published value in tests/reference_keys.tex. The paths are set once with note_setup.
%   reproduce('Figures', false) skips the figures (faster); reproduce('Data', ..., 'Toolbox', ...) sets the paths.
%   report is a table of the keys with their reproduced and published values and whether they agree.
%
%   Example
%     reproduce('Data', '~/data/ds-atr-mp2rage', 'Toolbox', '~/code/atr-toolbox');
%
%   See also note_setup, collect_keys.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.Figures (1, 1) logical  = true
    options.Data (1, :) char        = ''
    options.Toolbox (1, :) char     = ''
    options.Derivatives (1, :) char = ''
    options.Out (1, :) char         = ''
end
config = note_setup('Data', options.Data, 'Toolbox', options.Toolbox, 'Derivatives', options.Derivatives, 'Out', ...
    options.Out);

% --- the steps; order matters: tissue ranges -> protocol table -> boundary voxels; the figures read the tissue
%     ranges and Figure 4 the PD fit ---
steps = {@constant_keys, @tissue_r1_ranges, @protocol_table, @boundary_voxels, @paper_numbers, ...
    @acquisition_keys, @fatnav_motion, @pd_fit};
if options.Figures
    steps = [steps, {@fig1_principle, @fig2_transfer_curves, @fig3_histograms, @fig4_lookup_failures}];
end
% run the steps in order, with the time of each
for k = 1:numel(steps)
    started = tic;
    steps{k}(config);
    fprintf('%-22s %6.1f s\n', func2str(steps{k}), toc(started));
    close all
end
% all keys into tex/atr_keys.tex
keyFile = collect_keys(config);

% --- every reproduced key against the published value ---
new       = read_keys(keyFile);
reference = read_keys(fullfile(config.repoRoot, 'tests', 'reference_keys.tex'));
keys      = new.keys(isKey(reference.map, new.keys));
value     = cellfun(@(k) new.map(k), keys, 'UniformOutput', false);
published = cellfun(@(k) reference.map(k), keys, 'UniformOutput', false);
report    = table(keys, value, published, strcmp(value, published), ...
    'VariableNames', {'key', 'reproduced', 'published', 'same'});
% keys written without a published value (none expected)
missing = setdiff(new.keys, keys);
fprintf('\n%d keys reproduced: %d identical, %d different; %d keys without a published value.\n', ...
    height(report), nnz(report.same), nnz(~report.same), numel(missing));
if any(~report.same)
    disp(report(~report.same, :));
end
writetable(report, fullfile(config.work, 'reproduce_report.csv'));
end

function K = read_keys(file)
% Keys of \atrset{key}{value} lines (value as printed in the paper).
% key and value of every \atrset line
fileLines = readlines(file);
tokens    = regexp(fileLines, '^\\atrset\{([^}]*)\}\{(.*)\}\s*$', 'tokens', 'once');
tokens    = tokens(~cellfun(@isempty, tokens));
K.keys    = cellfun(@(token) char(token(1)), tokens, 'UniformOutput', false);
K.map     = containers.Map(K.keys, cellfun(@(token) char(token(2)), tokens, 'UniformOutput', false));
end
