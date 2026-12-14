function result = boundary_voxels(config)
%BOUNDARY_VOXELS Tissue composition of the voxels near the folds and kinks at the CSF/GM boundary.
%   result = boundary_voxels(config) takes the UNI folds and DSR kinks that lie between the CSF and GM ranges (from
%   protocol_table) and, for each such protocol and subject, the brain voxels (c1 + c2 + c3 > 0.5) whose ATR R1
%   (B1+ = 1, eta 0.96) lies within +-halfWidth of the position. It reports the share of these voxels that are
%   mixtures of GM and CSF (c1 and c3 > mixThreshold), mainly GM (c1 > 0.9), mainly CSF (c3 > 0.9) and WM
%   (c2 > wmThreshold), and writes the ranges over protocols and subjects as keys.
%
%   Reads:  config/protocols.json; config/analysis.json; results/protocol_table.json; results/tissue_r1_ranges.json;
%           derivatives/r1 (ATR R1 maps); derivatives/segR1
%   Writes: tex/keys_boundary_voxels.tex; results/boundary_voxels.json
%
%   See also protocol_table.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
end
% --- settings: half-width of the R1 window around a position and the tissue thresholds ---
parameters = note.io.analysis_config(config);
halfWidth  = parameters.boundary.halfWidth;
mixT       = parameters.boundary.mixThreshold;
wmT        = parameters.boundary.wmThreshold;
ranges     = note.io.tissue_ranges(config);  % R1 ranges of CSF, GM and WM (tissue_r1_ranges)
% fold and kink positions per protocol (protocol_table)
protocolTable = jsondecode(fileread(fullfile(config.work, 'results', 'protocol_table.json')));
subjects      = {'sub-01', 'sub-02', 'sub-03'};
result   = struct('protocol', {}, 'subject', {}, 'position', {}, 'n', {}, 'mixed', {}, 'GM', {}, 'CSF', {}, 'WM', {});
% per protocol: positions between the CSF and the GM range, where voxels mix CSF and GM
for k = 1:numel(protocolTable.protocols)
    entry     = protocolTable.protocols(k);
    positions = [entry.uniFolds(:); entry.dsrKinks(:)];
    positions = positions(positions > ranges.CSF(2) & positions < ranges.GM(1));
    if isempty(positions)
        continue
    end
    % 0.6 mm protocols belong to session 2
    session = 'ses-1';
    if endsWith(entry.name, '600')
        session = 'ses-2';
    end
    protocols = note.io.protocols(config, session);
    protocols = protocols(strcmp({protocols.name}, entry.name));
    for subject = subjects
        % ATR R1 map (1D look-up) and tissue probabilities of this subject and series
        R1 = note.io.read_nifti(note.io.find_derivative(config, subject{1}, protocols, 'ATR1D'));
        tissueProbability  = cell(1, 3);
        for n = 1:3
            tissueProbability{n} = note.io.read_nifti(note.io.tissue_file(config, subject{1}, protocols, n));
        end
        % brain mask: the tissue probabilities sum to more than brainThreshold
        brain = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) > parameters.brainThreshold;
        for x = positions'
            % brain voxels whose R1 lies within +-halfWidth of the position
            near  = brain & abs(R1 - x) <= halfWidth;
            nNear = nnz(near);
            % percentage of these voxels that are mixed CSF/GM, pure GM, pure CSF or WM
            result(end + 1) = struct('protocol', entry.name, 'subject', subject{1}, 'position', x, 'n', nNear, ...
                'mixed', 100 * nnz(near & tissueProbability{1} > mixT & tissueProbability{3} > mixT) / nNear, ...
                'GM', 100 * nnz(near & tissueProbability{1} > parameters.tissueThreshold) / nNear, ...
                'CSF', 100 * nnz(near & tissueProbability{3} > parameters.tissueThreshold) / nNear, ...
                'WM', 100 * nnz(near & tissueProbability{2} > wmT) / nNear); %#ok<AGROW>
        end
    end
end
% --- keys: the number of positions and the range of the mixed share; JSON with all numbers ---
mixed = [result.mixed];
keys  = {'boundary/countword', note.tex.word(numel(unique([result.position]))); ...
    'boundary/mixed/min', sprintf('%.0f', min(mixed)); 'boundary/mixed/max', sprintf('%.0f', max(mixed))};
note.tex.write_keys(fullfile(config.work, 'tex', 'keys_boundary_voxels.tex'), keys, 'boundary_voxels');
writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'boundary_voxels.json'));
end
