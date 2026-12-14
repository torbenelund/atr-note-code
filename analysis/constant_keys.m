function keys = constant_keys(config)
%CONSTANT_KEYS Write the method constants that the ATR paper quotes as const/... keys.
%   keys = constant_keys(config) flattens config/analysis.json (nested fields joined with '/', vectors as
%   key/1, key/2, ...), keeps the constants the text quotes (list below) and writes them with
%   note.tex.write_keys, e.g. \atr{const/tissueThreshold} -> 0.9.
%
%   Reads:  config/analysis.json
%   Writes: tex/keys_constants.tex

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
end
% all constants of config/analysis.json as key/value pairs
parameters = note.io.analysis_config(config);
keys       = flatten(parameters, 'const');
% constants quoted in the text (a field selects all its entries)
quoted = {'eta', 'B1Variation', 'tissueThreshold', 'csfStrictThreshold', 'uniBranchR1', 'brainThreshold', ...
    'foldRange', 'modelR1Range/2', 'lutR1Range', 'lutR1Step', 'nlmWMCoreThreshold', 'nulling/window', ...
    'nulling/neighbourhood', 'r1DiffThreshold', 'boundary', 'lutWeights'};
% keep a key if it is a quoted constant or one of its entries
inText = cellfun(@(k) any(strcmp(k, strcat('const/', quoted)) | startsWith(k, strcat('const/', quoted, '/'))), ...
    keys(:, 1));
keys = keys(inText, :);
note.tex.write_keys(fullfile(config.work, 'tex', 'keys_constants.tex'), keys, 'constant_keys');
end

function keys = flatten(value, prefix)
% Flatten a struct into keys: nested fields joined with '/', vector entries numbered /1, /2, ...
keys = cell(0, 2);
if isstruct(value) && numel(value) > 1  % struct array: number its elements
    for k = 1:numel(value)
        keys = [keys; flatten(value(k), sprintf('%s/%d', prefix, k))]; %#ok<AGROW>
    end
elseif isstruct(value)  % struct: one level per field
    for field = fieldnames(value)'
        if startsWith(field{1}, 'x_')                       % _comment (text values are not keys)
            continue
        end
        keys = [keys; flatten(value.(field{1}), [prefix '/' field{1}])]; %#ok<AGROW>
    end
elseif isnumeric(value) && isscalar(value)  % number: one key
    keys = {prefix, sprintf('%g', value)};
elseif isnumeric(value)  % vector: one key per entry
    for k = 1:numel(value)
        keys = [keys; {sprintf('%s/%d', prefix, k), sprintf('%g', value(k))}]; %#ok<AGROW>
    end
end
end
