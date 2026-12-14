function result = protocol_table(config)
%PROTOCOL_TABLE ATR paper, Table 1 and the model numbers of the Methods: folds, kinks, wraps, B1+ sensitivity.
%   result = protocol_table(config) evaluates the signal model of the six protocols of the ATR paper (B1+ = 1,
%   eta from config/analysis.json) on an R1 grid up to 2 s^-1 and returns, per protocol, the UNI folds, the DSR
%   kinks and the ATR wraps (R1 where S2 changes sign). It also computes
%     - the number of folds and kinks within the fold range (the rows of Table S1) and their position relative
%       to the tissue ranges (within CSF, WM; between CSF and GM; between GM and WM);
%     - the B1+ sensitivity: the R1 assigned by the B1+ = 1 ATR look-up to GM and WM (R1 0.7 and 1.2 s^-1) when
%       the true B1+ is 0.9 or 1.1, in per cent.
%   It writes the body of Table 1, the keys of these numbers and a JSON file.
%
%   Reads:  config/protocols.json; config/analysis.json; results/tissue_r1_ranges.json
%   Writes: tables/tab_protocols.tex; tex/keys_protocol_table.tex; results/protocol_table.json
%
%   See also atr.signal, note.util.turning_points, note.tex.write_keys.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
end
% --- the six protocols of the ATR paper; R1 grid of the model curves ---
parameters = note.io.analysis_config(config);
ranges     = note.io.tissue_ranges(config);
names      = {'A900', 'B900', 'C900', 'A600', 'B600', 'C600'};
sessions   = {'ses-1', 'ses-1', 'ses-1', 'ses-2', 'ses-2', 'ses-2'};
R1         = (parameters.modelR1Range(1):parameters.modelR1Step:parameters.modelR1Range(2))';

% Table 1 rows, keys, model properties per protocol, fold/kink positions in the fold range
rows      = {};
keys      = cell(0, 2);
result    = struct('name', {}, 'uniFolds', {}, 'dsrKinks', {}, 'atrWraps', {}, 'b1Sensitivity', {});
positions = zeros(0, 1);
for k = 1:numel(names)
    % model curves of the protocol at B1+ = 1 and eta 0.96
    protocols = note.io.protocols(config, sessions{k});
    protocols = protocols(strcmp({protocols.name}, names{k}));
    signals   = model(protocols, R1, 1, parameters.eta);
    % UNI and DSR contrasts; their turning points are the folds and kinks
    [uni, dsr]  = atr.contrasts(signals(:, 1), signals(:, 2));
    folds       = R1(note.util.turning_points(uni))';
    kinks       = R1(note.util.turning_points(dsr))';
    wraps       = R1(find(diff(sign(signals(:, 2))) ~= 0) + 1)';  % R1 where INV2 changes sign: the ATR angle wraps
    sensitivity = b1_sensitivity(protocols, parameters, R1);  % R1 error of the ATR look-up when B1+ deviates
    result(k)   = struct('name', names{k}, 'uniFolds', folds, 'dsrKinks', kinks, 'atrWraps', wraps, ...
        'b1Sensitivity', sensitivity);
    % folds and kinks in the R1 range of brain tissue
    inRange   = @(v) v(v > parameters.foldRange(1) & v < parameters.foldRange(2));
    positions = [positions; inRange(folds)'; inRange(kinks)']; %#ok<AGROW>

    % Table 1 row
    if mod(k, 3) == 1 && k > 1
        rows{end + 1} = '\midrule'; %#ok<AGROW>
    end
    rows{end + 1} = sprintf('\\prot{%s}{%s} & %g & %g/%g & %g/%g & %g & %s & %s & %s & %s', names{k}(1), ...
        names{k}(2:end), protocols.TR_s, protocols.TI_ms, protocols.FA_deg, protocols.ES_ms, ...
        partial_fourier_fraction(protocols.pf_slice), ...
        list_or_dash(folds), list_or_dash(kinks), list_or_dash(wraps)); %#ok<AGROW>
    if strcmp(names{k}, 'A900')                  % the text quotes the fold and kink positions of A900
        % keys fold/A900/uni1, uni2, dsr1, ...
        position = @(kind, v) arrayfun(@(i) {sprintf('fold/A900/%s%d', kind, i), note.tex.num(v(i), 2)}, 1:numel(v), ...
            'UniformOutput', false);
        keyValue = [position('uni', folds), position('dsr', kinks)];
        keys     = [keys; vertcat(keyValue{:})]; %#ok<AGROW>
    end
end

% folds and kinks relative to the tissue ranges
% count the positions per tissue range and in the gaps between them
counts = struct('inCSF', sum(positions >= ranges.CSF(1) & positions <= ranges.CSF(2)), ...
    'inGM', sum(positions >= ranges.GM(1) & positions <= ranges.GM(2)), ...
    'inWM', sum(positions >= ranges.WM(1) & positions <= ranges.WM(2)), ...
    'CSFGM', sum(positions > ranges.CSF(2) & positions < ranges.GM(1)), ...
    'GMWM', sum(positions > ranges.GM(2) & positions < ranges.WM(1)), ...
    'aboveWM', sum(positions > ranges.WM(2)));
% keys: largest wrap position, B1+ sensitivity of B600 against the others, and counts in words
allWraps        = [result.atrWraps];
sensitivityB600 = result(strcmp({result.name}, 'B600')).b1Sensitivity;
others          = result(~strcmp({result.name}, 'B600'));
othersMax       = max(arrayfun(@(entry) max(abs([entry.b1Sensitivity.GM, entry.b1Sensitivity.WM])), others));
keys            = [keys; {'wrap/max', note.tex.num(max(allWraps), 2); ...
    'b1sens/B600/GM', sprintf('%.0f', max(abs(sensitivityB600.GM))); ...
    'b1sens/B600/WM', sprintf('%.0f', max(abs(sensitivityB600.WM))); ...
    'b1sens/others/max', sprintf('%.0f', othersMax); 'folds/countword', note.tex.word(numel(positions)); ...
    'folds/inCSFword', note.tex.word(counts.inCSF); 'folds/inWMword', note.tex.word(counts.inWM); ...
    'folds/CSFGMword', note.tex.word(counts.CSFGM); 'folds/GMWMword', note.tex.word(counts.GMWM)}];
% keys: the 10th and 90th percentiles of the tissue R1 ranges
for tissue = {'CSF', 'GM', 'WM'}
    keys = [keys; {sprintf('range/%s/p10', tissue{1}), note.tex.num(ranges.(tissue{1})(1), 2); ...
        sprintf('range/%s/p90', tissue{1}), note.tex.num(ranges.(tissue{1})(2), 2)}]; %#ok<AGROW>
end
% keys: matrix, number of partitions and partitions before the k-space centre, per session
for session = {'ses-1', 'ses-2'}
    protocolSet = note.io.protocols(config, session{1});
    protocolSet = protocolSet(1);
    keys = [keys; {sprintf('prot/%s/matrix', session{1}), sprintf('%d\\times%d\\times%d', protocolSet.matrix); ...
        sprintf('prot/%s/partitions', session{1}), sprintf('%d', ...
        round(protocolSet.matrix(3) * protocolSet.pf_slice)); ...
        sprintf('prot/%s/beforeCentre', session{1}), sprintf('%d', round(protocolSet.nPart(1)))}]; %#ok<AGROW>
end

% --- outputs: Table 1, the keys and results/protocol_table.json (read by boundary_voxels) ---
summary = struct('protocols', result, 'positionsInFoldRange', positions', 'counts', counts, ...
    'tissueRanges', ranges, 'b1SensitivityOthersMax', othersMax);
note.tex.write_table(fullfile(config.work, 'tables', 'tab_protocols.tex'), rows, 'protocol_table');
note.tex.write_keys(fullfile(config.work, 'tex', 'keys_protocol_table.tex'), keys, 'protocol_table');
resultsFolder = fullfile(config.work, 'results');
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end
writelines(jsonencode(summary, 'PrettyPrint', true), fullfile(resultsFolder, 'protocol_table.json'));
end

% =============================================================================================================

function signals = model(protocol, R1, B1, eta)
% Model INV1 and INV2 signals of a protocol for the R1 values, at one B1+ and eta.
signals = atr.signal(struct('TR', protocol.TR_s, 'TI', protocol.TI_ms(:)' / 1e3, 'FA', protocol.FA_deg(:)', 'ES', ...
    protocol.ES_ms / 1e3, ...
    'nPart', protocol.nPart), R1, 'B1', B1, 'Eta', eta);
end

function sensitivity = b1_sensitivity(protocol, parameters, R1)
% Per cent change of the R1 assigned by the B1+ = 1 ATR look-up when the true B1+ deviates.
% ATR look-up of the protocol at B1+ = 1
S1             = model(protocol, R1, 1, parameters.eta);
[~, ~, atrLookupTable] = atr.contrasts(S1(:, 1), S1(:, 2));
% typical GM and WM R1; the signal at each deviating B1+ is looked up in the B1+ = 1 table
truth       = [parameters.b1Sensitivity.R1GM, parameters.b1Sensitivity.R1WM];
sensitivity = struct('B1', parameters.B1Variation(:)', 'GM', zeros(1, numel(parameters.B1Variation)), ...
    'WM', zeros(1, numel(parameters.B1Variation)));
tissues = {'GM', 'WM'};
for iB1 = 1:numel(parameters.B1Variation)
    signals          = model(protocol, truth(:), parameters.B1Variation(iB1), parameters.eta);
    [~, ~, atrValue] = atr.contrasts(signals(:, 1), signals(:, 2));
    for iTissue = 1:2
        distance             = abs(mod(atrLookupTable - atrValue(iTissue) + 0.5, 1) - 0.5);        % circular distance
        % nearest ATR angle in the look-up (the angle is circular, period 1)
        [~, i]               = min(distance);
        sensitivity.(tissues{iTissue})(iB1) = 100 * (R1(i) / truth(iTissue) - 1);
    end
end
end

function listText = list_or_dash(values)
% Positions as a list for Table 1, or a dash if there are none.
if isempty(values)
    listText = '---';
else
    listText = note.tex.num(values, 2);
end
end

function fractionText = partial_fourier_fraction(partialFourier)
% Partial Fourier as a fraction in eighths, e.g. 0.75 -> '6/8'.
[n, denominator] = rat(partialFourier);
fractionText     = sprintf('%d/%d', n * 8 / denominator, 8);
end
