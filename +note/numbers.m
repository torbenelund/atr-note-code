classdef numbers
%NUMBERS The numbers and tables of the ATR paper: each step writes keys, tables or results for the next.
%   note.numbers.constants          method constants that the text quotes (const/... keys)
%   note.numbers.tissue_r1_ranges   R1 ranges of CSF, GM and WM over the six series of the paper
%   note.numbers.protocol_table     Table 1: folds, kinks and wraps of the model; B1+ sensitivity
%   note.numbers.boundary_voxels    tissue composition of the voxels at folds between CSF and GM
%   note.numbers.paper_numbers      Tables S1 and S2: nulling ratios and tissue medians of the look-ups
%   note.numbers.acquisition        acquisition facts (field of view, GRAPPA, scan time, ...) per session
%   note.numbers.fatnav_motion      head motion per subject from the FatNav transforms
%   note.numbers.pd_fit             tissue proton density from the radius of the signal pair (Figure 4)
%   help note.numbers.<name> gives the details of each; reproduce runs them in this order.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function keys = constants(config)
        %CONSTANTS Method constants that the ATR paper quotes, as const/... keys.
        %   keys = note.numbers.constants(config)
        %
        %   Flattens config/analysis.json (nested fields joined with '/', vector entries numbered /1, /2, ...) and
        %   keeps the constants the text quotes, e.g. \atr{const/tissueThreshold} gives 0.9.
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     keys     n x 2 cell {key, value} written to tex/keys_constants.tex

        arguments
            config (1, 1) struct = note.config.setup()
        end
        parameters = note.config.analysis(config);
        keys       = flatten(parameters, 'const');

        % --- the constants quoted in the text (a field selects all its entries) ---
        quoted = {'eta', 'B1Variation', 'tissueThreshold', 'csfStrictThreshold', 'uniBranchR1', 'brainThreshold', ...
            'foldRange', 'modelR1Range/2', 'lutR1Range', 'lutR1Step', 'nlmWMCoreThreshold', 'nulling/window', ...
            'nulling/neighbourhood', 'r1DiffThreshold', 'boundary', 'lutWeights'};
        inText = cellfun(@(key) any(strcmp(key, strcat('const/', quoted)) ...
            | startsWith(key, strcat('const/', quoted, '/'))), keys(:, 1));
        keys   = keys(inText, :);
        note.tex.write_keys(fullfile(config.work, 'tex', 'keys_constants.tex'), keys, 'constant_keys');
        end

        function ranges = tissue_r1_ranges(config)
        %TISSUE_R1_RANGES Typical R1 ranges of CSF, GM and WM (shaded in Figures 2 and 3, used to place the folds).
        %   ranges = note.numbers.tissue_r1_ranges(config)
        %
        %   Pools the ATR1D R1 (B1+ = 1, eta 0.96) of the six series of the paper in all subjects and takes the
        %   percentiles of config/analysis.json (tissueRange) in CSF (c3 > csfStrictThreshold, to limit partial
        %   volume), GM (c1 > tissueThreshold) and WM (c2 > tissueThreshold). Every series has the same weight: it
        %   contributes samplesPerSeries quantiles of its R1 values, so the 0.6 mm series with more voxels do not
        %   dominate, and the result is deterministic.
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     ranges   struct .CSF, .GM, .WM, each with nSeries, the percentiles (p5, p10, p90, p95) and median
        %              [s^-1]; written to results/tissue_r1_ranges.json, with keys in tex/keys_tissue_r1_ranges.tex
        %
        %   See also note.data.tissue_ranges.

        arguments
            config (1, 1) struct = note.config.setup()
        end
        parameters = note.config.analysis(config);
        study      = note.config.study(config);
        percents   = parameters.tissueRange.percentiles(:)';
        tissues    = {'GM', 'WM', 'CSF'};
        thresholds = [parameters.tissueThreshold, parameters.tissueThreshold, parameters.csfStrictThreshold];
        values     = {[], [], []};

        % --- the ATR R1 of pure GM, WM and CSF, the same number of quantiles from every series ---
        for iSession = 1:size(study.sessions, 1)
            for name = study.sessions{iSession, 2}
                protocol = note.config.protocol(config, name{1}, study.sessions{iSession, 1});
                for subject = study.subjects
                    R1                = note.data.read(note.data.derivative(config, subject{1}, protocol, 'ATR1D'));
                    tissueProbability = note.data.tissue_maps(config, subject{1}, protocol);
                    for iTissue = 1:3
                        tissueR1        = R1(tissueProbability{iTissue} > thresholds(iTissue) & R1 > 0);
                        tissueR1        = note.util.percentile(tissueR1, ...
                            linspace(0, 100, parameters.tissueRange.samplesPerSeries));
                        values{iTissue} = [values{iTissue}; tissueR1(:)];
                    end
                end
            end
        end

        % --- percentiles of the pooled values (p10 and p90 bound the tissue ranges) ---
        ranges = struct();
        for iTissue = 1:3
            percentileValues = note.util.percentile(values{iTissue}, percents);
            entry            = struct('nSeries', numel(values{iTissue}) / parameters.tissueRange.samplesPerSeries);
            for iPercent = 1:numel(percents)
                entry.(sprintf('p%g', percents(iPercent))) = percentileValues(iPercent);
            end
            entry.median              = median(double(values{iTissue}));
            ranges.(tissues{iTissue}) = entry;
        end

        % --- keys: the bounding percentiles as ordinals; the JSON is read by the later steps ---
        keys = {
            'range/lowerpct', note.tex.ordinal(parameters.tissueRange.lower)
            'range/upperpct', note.tex.ordinal(parameters.tissueRange.upper)};
        writelines(jsonencode(ranges, 'PrettyPrint', true), fullfile(config.work, 'results', 'tissue_r1_ranges.json'));
        note.tex.write_keys(fullfile(config.work, 'tex', 'keys_tissue_r1_ranges.tex'), keys, 'tissue_r1_ranges');
        end

        function result = protocol_table(config)
        %PROTOCOL_TABLE Table 1 and the model numbers of the Methods: folds, kinks, wraps and B1+ sensitivity.
        %   result = note.numbers.protocol_table(config)
        %
        %   Evaluates the signal model of the six protocols of the paper (B1+ = 1, eta of config/analysis.json) on an
        %   R1 grid up to 2 s^-1 and finds per protocol the UNI folds, the DSR kinks and the ATR wraps (R1 where INV2
        %   changes sign). It counts the folds and kinks in the fold range and places them relative to the tissue
        %   ranges (in CSF, in WM, between CSF and GM, between GM and WM), and computes the B1+ sensitivity: the
        %   per cent R1 error of the B1+ = 1 ATR look-up for GM and WM (R1 0.7 and 1.2 s^-1) when B1+ is 0.9 or 1.1.
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     result   struct array, one per protocol: name, uniFolds, dsrKinks, atrWraps [s^-1], b1Sensitivity
        %              [%]; written with the counts to results/protocol_table.json. Also writes
        %              tables/tab_protocols.tex (Table 1) and tex/keys_protocol_table.tex
        %
        %   See also note.util.turning_points, note.numbers.boundary_voxels.

        arguments
            config (1, 1) struct = note.config.setup()
        end
        parameters = note.config.analysis(config);
        ranges     = note.data.tissue_ranges(config);
        study      = note.config.study(config);
        R1         = (parameters.modelR1Range(1):parameters.modelR1Step:parameters.modelR1Range(2))';

        % --- per protocol: model curves, their turning points, the Table 1 row ---
        rows      = {};
        keys      = cell(0, 2);
        result    = struct('name', {}, 'uniFolds', {}, 'dsrKinks', {}, 'atrWraps', {}, 'b1Sensitivity', {});
        positions = zeros(0, 1);
        inRange   = @(values) values(values > parameters.foldRange(1) & values < parameters.foldRange(2));
        for iSession = 1:size(study.sessions, 1)
            if iSession > 1
                rows{end + 1} = '\midrule'; %#ok<AGROW>
            end
            for name = study.sessions{iSession, 2}
                protocol = note.config.protocol(config, name{1}, study.sessions{iSession, 1});

                % UNI folds, DSR kinks and ATR wraps (R1 where INV2 changes sign) at B1+ = 1
                signals     = model_signals(protocol, R1, 1, parameters.eta);
                [uni, dsr]  = atr.model.contrasts(signals(:, 1), signals(:, 2));
                folds       = R1(note.util.turning_points(uni))';
                kinks       = R1(note.util.turning_points(dsr))';
                wraps       = R1(find(diff(sign(signals(:, 2))) ~= 0) + 1)';
                sensitivity = b1_sensitivity(protocol, parameters, R1);
                result(end + 1) = struct('name', name{1}, 'uniFolds', folds, 'dsrKinks', kinks, ...
                    'atrWraps', wraps, 'b1Sensitivity', sensitivity); %#ok<AGROW>
                positions = [positions; inRange(folds)'; inRange(kinks)']; %#ok<AGROW>

                % Table 1 row: protocol, TR, TI1/TI2, FA1/FA2, ES, partial Fourier, folds, kinks, wraps
                rows{end + 1} = sprintf('\\prot{%s}{%s} & %g & %g/%g & %g/%g & %g & %s & %s & %s & %s', ...
                    name{1}(1), name{1}(2:end), protocol.TR_s, protocol.TI_ms, protocol.FA_deg, protocol.ES_ms, ...
                    partial_fourier_fraction(protocol.pf_slice), list_or_dash(folds), list_or_dash(kinks), ...
                    list_or_dash(wraps)); %#ok<AGROW>

                % the text quotes the fold and kink positions of A900: keys fold/A900/uni1, ..., dsr1, ...
                if strcmp(name{1}, 'A900')
                    positionKeys = @(kind, values) arrayfun(@(iValue) {sprintf('fold/A900/%s%d', kind, iValue), ...
                        note.tex.num(values(iValue), 2)}, 1:numel(values), 'UniformOutput', false);
                    keyValues    = [positionKeys('uni', folds), positionKeys('dsr', kinks)];
                    keys         = [keys; vertcat(keyValues{:})]; %#ok<AGROW>
                end
            end
        end

        % --- folds and kinks in and between the tissue ranges (ranges.<tissue> = [p10 p90]) ---
        counts = struct('inCSF', sum(positions >= ranges.CSF(1) & positions <= ranges.CSF(2)), ...
            'inGM', sum(positions >= ranges.GM(1) & positions <= ranges.GM(2)), ...
            'inWM', sum(positions >= ranges.WM(1) & positions <= ranges.WM(2)), ...
            'CSFGM', sum(positions > ranges.CSF(2) & positions < ranges.GM(1)), ...
            'GMWM', sum(positions > ranges.GM(2) & positions < ranges.WM(1)), ...
            'aboveWM', sum(positions > ranges.WM(2)));

        % --- keys: largest wrap, B1+ sensitivity of B600 against the others, the counts in words ---
        allWraps        = [result.atrWraps];
        sensitivityB600 = result(strcmp({result.name}, 'B600')).b1Sensitivity;
        others          = result(~strcmp({result.name}, 'B600'));
        othersMax       = max(arrayfun(@(entry) max(abs([entry.b1Sensitivity.GM, entry.b1Sensitivity.WM])), others));
        % one row per key: {key, value as text}
        keys = [keys; {
            'wrap/max',          note.tex.num(max(allWraps), 2)
            'b1sens/B600/GM',    sprintf('%.0f', max(abs(sensitivityB600.GM)))
            'b1sens/B600/WM',    sprintf('%.0f', max(abs(sensitivityB600.WM)))
            'b1sens/others/max', sprintf('%.0f', othersMax)
            'folds/countword',   note.tex.word(numel(positions))
            'folds/inCSFword',   note.tex.word(counts.inCSF)
            'folds/inWMword',    note.tex.word(counts.inWM)
            'folds/CSFGMword',   note.tex.word(counts.CSFGM)
            'folds/GMWMword',    note.tex.word(counts.GMWM)}];

        % --- keys: the bounds of the tissue R1 ranges ---
        for tissue = {'CSF', 'GM', 'WM'}
            keys = [keys; {
                sprintf('range/%s/p10', tissue{1}), note.tex.num(ranges.(tissue{1})(1), 2)
                sprintf('range/%s/p90', tissue{1}), note.tex.num(ranges.(tissue{1})(2), 2)}]; %#ok<AGROW>
        end

        % --- keys: matrix, partitions and partitions before the k-space centre, per session ---
        for session = {'ses-1', 'ses-2'}
            sessionProtocols = note.config.protocols(config, 'Session', session{1});
            firstProtocol    = sessionProtocols(1);
            keys = [keys; {
                sprintf('prot/%s/matrix', session{1}),       sprintf('%d\\times%d\\times%d', firstProtocol.matrix)
                sprintf('prot/%s/partitions', session{1}),   sprintf('%d', ...
                    round(firstProtocol.matrix(3) * firstProtocol.pf_slice))
                sprintf('prot/%s/beforeCentre', session{1}), sprintf('%d', round(firstProtocol.nPart(1)))}]; %#ok<AGROW>
        end

        % --- outputs: Table 1, the keys and the JSON read by boundary_voxels ---
        summary = struct('protocols', result, 'positionsInFoldRange', positions', 'counts', counts, ...
            'tissueRanges', ranges, 'b1SensitivityOthersMax', othersMax);
        note.tex.write_table(fullfile(config.work, 'tables', 'tab_protocols.tex'), rows, 'protocol_table');
        note.tex.write_keys(fullfile(config.work, 'tex', 'keys_protocol_table.tex'), keys, 'protocol_table');
        writelines(jsonencode(summary, 'PrettyPrint', true), fullfile(config.work, 'results', 'protocol_table.json'));
        end

        function result = boundary_voxels(config)
        %BOUNDARY_VOXELS Tissue composition of the voxels near the folds and kinks between the CSF and GM ranges.
        %   result = note.numbers.boundary_voxels(config)
        %
        %   For each UNI fold and DSR kink between the CSF and the GM range (note.numbers.protocol_table), and each
        %   subject, takes the brain voxels (c1 + c2 + c3 > brainThreshold) whose ATR1D R1 (B1+ = 1, eta 0.96) lies
        %   within +-boundary.halfWidth of the position, and gives the per cent of them that mix GM and CSF (c1 and
        %   c3 > boundary.mixThreshold), are mainly GM (c1 > tissueThreshold), mainly CSF (c3 > tissueThreshold) or
        %   WM (c2 > boundary.wmThreshold).
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     result   struct array, one per position and subject: protocol, subject, position [s^-1], n (voxels),
        %              mixed, GM, CSF, WM [%]; written to results/boundary_voxels.json, with the range of the mixed
        %              share in tex/keys_boundary_voxels.tex

        arguments
            config (1, 1) struct = note.config.setup()
        end
        parameters    = note.config.analysis(config);
        boundary      = parameters.boundary;
        ranges        = note.data.tissue_ranges(config);
        study         = note.config.study(config);
        protocolTable = jsondecode(fileread(fullfile(config.work, 'results', 'protocol_table.json')));
        result        = struct('protocol', {}, 'subject', {}, 'position', {}, 'n', {}, 'mixed', {}, 'GM', {}, ...
            'CSF', {}, 'WM', {});

        % --- per protocol: the positions between the CSF and the GM range ---
        for iProtocol = 1:numel(protocolTable.protocols)
            entry     = protocolTable.protocols(iProtocol);
            positions = [entry.uniFolds(:); entry.dsrKinks(:)];
            positions = positions(positions > ranges.CSF(2) & positions < ranges.GM(1));
            if isempty(positions)
                continue
            end
            protocol = note.config.protocol(config, entry.name, session_of(study, entry.name));
            for subject = study.subjects
                % ATR R1 map and tissue probabilities of the series; brain mask from their sum
                R1                = note.data.read(note.data.derivative(config, subject{1}, protocol, 'ATR1D'));
                tissueProbability = note.data.tissue_maps(config, subject{1}, protocol);
                brain             = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) ...
                    > parameters.brainThreshold;
                for position = positions'
                    % brain voxels with R1 within +-halfWidth of the position, and their composition
                    near  = brain & abs(R1 - position) <= boundary.halfWidth;
                    nNear = nnz(near);
                    % shares [%]: mixed GM-CSF, mainly GM, mainly CSF, WM
                    result(end + 1) = struct('protocol', entry.name, 'subject', subject{1}, ...
                        'position', position, 'n', nNear, ...
                        'mixed', 100 * nnz(near & tissueProbability{1} > boundary.mixThreshold ...
                        & tissueProbability{3} > boundary.mixThreshold) / nNear, ...
                        'GM', 100 * nnz(near & tissueProbability{1} > parameters.tissueThreshold) / nNear, ...
                        'CSF', 100 * nnz(near & tissueProbability{3} > parameters.tissueThreshold) / nNear, ...
                        'WM', 100 * nnz(near & tissueProbability{2} > boundary.wmThreshold) / nNear); %#ok<AGROW>
                end
            end
        end

        % --- keys: the number of positions and the range of the mixed share; JSON with all numbers ---
        mixed = [result.mixed];
        keys  = {
            'boundary/countword', note.tex.word(numel(unique([result.position])))
            'boundary/mixed/min', sprintf('%.0f', min(mixed))
            'boundary/mixed/max', sprintf('%.0f', max(mixed))};
        note.tex.write_keys(fullfile(config.work, 'tex', 'keys_boundary_voxels.tex'), keys, 'boundary_voxels');
        writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'boundary_voxels.json'));
        end

        function result = paper_numbers(config)
        %PAPER_NUMBERS Tables S1 and S2 and the result numbers of the Results and Discussion.
        %   result = note.numbers.paper_numbers(config)
        %
        %   Over the six series of the paper in all subjects (B1+ = 1, eta 0.96 unless stated) computes
        %   (1) the nulling ratio of each look-up at every UNI fold and DSR kink in the fold range (positions from
        %       the model look-up table of the series): R1 histograms of the brain (c1 + c2 + c3 > brainThreshold)
        %       pooled over subjects, density within +-window of the position over the mean density in the
        %       neighbourhood on both sides (1 = no gap);
        %   (2) the GM (c1 > 0.9) and WM (c2 > 0.9) medians per subject and series of UNI1D, ATR1D and ATR1D with
        %       Sa2RAGE B1+ and eta(R1) (ATRcorr), and their SD over the series of a session.
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     result   struct with .nulling (one row per position: protocol, type, R1, ratio of each look-up),
        %              .medians and .sd; written to results/paper_numbers.json. Also writes tables/tab_nulling.tex
        %              (Table S1), tables/tab_medians.tex (Table S2) and tex/keys_paper_numbers.tex

        arguments
            config (1, 1) struct = note.config.setup()
        end
        parameters        = note.config.analysis(config);
        study             = note.config.study(config);
        nullingParameters = parameters.nulling;
        % the four look-ups compared (desc of the atr-toolbox derivatives): UNI 1D, UNI and DSR weighted 2D, ATR 1D
        lookups           = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'};
        % the maps whose tissue medians go into Table S2: UNI1D, ATR1D (ATR), ATR1DEtaR1 (ATRcorr)
        medianKinds       = {'UNI1D', 'ATR', 'ATRcorr'};
        edges             = nullingParameters.histRange(1):nullingParameters.binWidth:nullingParameters.histRange(2);
        centres           = 0.5 * (edges(1:end - 1) + edges(2:end));
        typeNames         = {'UNI fold', 'DSR kink'};

        % --- per series: pooled brain histograms, tissue medians, fold and kink positions ---
        nulling = struct('protocol', {}, 'type', {}, 'R1', {}, 'UNI1D', {}, 'UNIw2D', {}, 'DSRw2D', {}, 'ATR1D', {});
        medians = struct();
        for iSession = 1:size(study.sessions, 1)
            for name = study.sessions{iSession, 2}
                protocol  = note.config.protocol(config, name{1}, study.sessions{iSession, 1});
                counts    = zeros(numel(lookups), numel(centres));
                positions = [];
                for subject = study.subjects
                    % brain mask: the tissue probabilities sum to more than brainThreshold
                    tissue = note.data.tissue_maps(config, subject{1}, protocol);
                    brain  = (tissue{1} + tissue{2} + tissue{3}) > parameters.brainThreshold;

                    % R1 map of every look-up; its brain histogram is added to the pooled counts
                    maps = struct();
                    for iLookup = 1:numel(lookups)
                        R1Map                   = note.data.read(note.data.derivative(config, subject{1}, protocol, ...
                            lookups{iLookup}));
                        counts(iLookup, :)      = counts(iLookup, :) + histcounts(R1Map(brain), edges);
                        maps.(lookups{iLookup}) = R1Map;
                    end

                    % GM and WM medians of UNI1D, ATR1D (ATR) and ATR1D with B1+ and eta(R1) (ATRcorr)
                    maps.ATR     = maps.ATR1D;
                    maps.ATRcorr = note.data.read(note.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1'));
                    field        = matlab.lang.makeValidName(subject{1});
                    for kind = medianKinds
                        medians.(field).(name{1}).(kind{1}) = struct( ...
                            'GM', double(median(maps.(kind{1})(tissue{1} > parameters.tissueThreshold))), ...
                            'WM', double(median(maps.(kind{1})(tissue{2} > parameters.tissueThreshold))));
                    end

                    % UNI folds (type 1) and DSR kinks (type 2) of the series' look-up table (the same in every
                    % subject, so taken from the first); positions = [R1 type]
                    if isempty(positions)
                        lookupTable = note.data.lookup_table(config, subject{1}, protocol);
                        folds       = note.util.turning_points(lookupTable.UNI(:));
                        kinks       = note.util.turning_points(lookupTable.DSR(:));
                        positions   = [lookupTable.R1(folds), ones(numel(folds), 1); ...
                            lookupTable.R1(kinks), 2 * ones(numel(kinks), 1)];
                    end
                end

                % nulling ratio at each position in the fold range: density near it / density around it
                for iPosition = 1:size(positions, 1)
                    position = positions(iPosition, 1);
                    if ~(position > parameters.foldRange(1) && position < parameters.foldRange(2))
                        continue
                    end
                    % ratio of the mean counts within window of the position and in the neighbourhood around it
                    distance = abs(centres - position);
                    row      = struct('protocol', name{1}, 'type', typeNames{positions(iPosition, 2)}, 'R1', position);
                    for iLookup = 1:numel(lookups)
                        inner = mean(counts(iLookup, distance <= nullingParameters.window));
                        outer = mean(counts(iLookup, distance >= nullingParameters.neighbourhood(1) ...
                            & distance <= nullingParameters.neighbourhood(2)));
                        row.(lookups{iLookup}) = inner / outer;
                    end
                    nulling(end + 1) = row; %#ok<AGROW>
                end
            end
        end

        % --- Table S1: one row per position, a rule between the sessions; columns: protocol, position, the ratio of
        %     each look-up ---
        rowsS1 = {};
        for iRow = 1:numel(nulling)
            row = nulling(iRow);
            if iRow > 1 && ~strcmp(session_of(study, row.protocol), session_of(study, nulling(iRow - 1).protocol))
                rowsS1{end + 1} = '\midrule'; %#ok<AGROW>
            end
            rowsS1{end + 1} = sprintf('\\prot{%s}{%s} & %s %.3f & %.2f & %.2f & %.2f & %.2f', row.protocol(1), ...
                row.protocol(2:end), row.type, row.R1, row.UNI1D, row.UNIw2D, row.DSRw2D, row.ATR1D); %#ok<AGROW>
        end

        % --- Table S2 and the SD of the medians over the series of a session ---
        rowsS2 = {};
        sd     = struct();
        for iSubject = 1:numel(study.subjects)
            field    = matlab.lang.makeValidName(study.subjects{iSubject});
            firstRow = true;
            for iSession = 1:size(study.sessions, 1)
                for name = study.sessions{iSession, 2}
                    % the subject number on its first row only
                    seriesMedians = medians.(field).(name{1});
                    subjectLabel  = '';
                    if firstRow
                        subjectLabel = sprintf('%d', iSubject);
                        firstRow     = false;
                    end
                    rowsS2{end + 1} = sprintf('%s & \\prot{%s}{%s} & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f', ...
                        subjectLabel, name{1}(1), name{1}(2:end), seriesMedians.UNI1D.GM, seriesMedians.ATR.GM, ...
                        seriesMedians.ATRcorr.GM, seriesMedians.UNI1D.WM, seriesMedians.ATR.WM, ...
                        seriesMedians.ATRcorr.WM); %#ok<AGROW>
                end
                sessionField = matlab.lang.makeValidName(study.sessions{iSession, 1});
                for kind = medianKinds
                    for tissueName = {'GM', 'WM'}
                        values = cellfun(@(protocolName) medians.(field).(protocolName).(kind{1}).(tissueName{1}), ...
                            study.sessions{iSession, 2});
                        sd.(field).(sessionField).(kind{1}).(tissueName{1}) = std(values);
                    end
                end
            end
        end

        % --- keys: nulling ratios of folds in the UNI look-ups, of kinks in the DSR look-up, of ATR everywhere ---
        isFold   = strcmp({nulling.type}, 'UNI fold');
        foldKink = [[nulling(isFold).UNI1D], [nulling(isFold).UNIw2D], [nulling(~isFold).DSRw2D]];
        dsrKink  = [nulling(~isFold).DSRw2D];
        atrAll   = [nulling.ATR1D];
        percent  = @(values) sprintf('%.0f', 100 * values);
        keys     = {
            'nulling/countword',    note.tex.word(numel(nulling))
            'nulling/foldkink/min', percent(min(round(foldKink, 2)))
            'nulling/foldkink/max', percent(max(round(foldKink, 2)))
            'nulling/dsrkink/min',  percent(min(round(dsrKink, 2)))
            'nulling/dsrkink/max',  percent(max(round(dsrKink, 2)))
            'nulling/atr/min',      percent(min(round(atrAll, 2)))
            'nulling/atr/max',      percent(max(round(atrAll, 2)))};

        % --- keys: WM medians of A900 and A600 (the protocols with a fold in WM), UNI1D and ATR1D ---
        subjectFields = cellfun(@matlab.lang.makeValidName, study.subjects, 'UniformOutput', false);
        medianOf      = @(protocolName, kind, tissueName) cellfun(@(subjectField) ...
            medians.(subjectField).(protocolName).(kind).(tissueName), subjectFields);
        for protocolName = {'A900', 'A600'}
            for kind = {'UNI1D', 'ATR'}
                wmMedians = round(medianOf(protocolName{1}, kind{1}, 'WM'), 2);
                keyStem   = sprintf('med/%s/WM/%s', protocolName{1}, kind{1});
                keys      = [keys; {
                    [keyStem '/min'], note.tex.num(min(wmMedians), 2)
                    [keyStem '/max'], note.tex.num(max(wmMedians), 2)}]; %#ok<AGROW>
            end
        end

        % --- key: largest |UNI1D - ATR1D| of the medians, without the WM of A900 and A600 ---
        differences = [];
        for subjectField = subjectFields
            for iSession = 1:size(study.sessions, 1)
                for protocolName = study.sessions{iSession, 2}
                    seriesMedians        = medians.(subjectField{1}).(protocolName{1});
                    differences(end + 1) = abs(seriesMedians.UNI1D.GM - seriesMedians.ATR.GM); %#ok<AGROW>
                    if ~ismember(protocolName{1}, {'A900', 'A600'})
                        differences(end + 1) = abs(seriesMedians.UNI1D.WM - seriesMedians.ATR.WM); %#ok<AGROW>
                    end
                end
            end
        end
        keys = [keys; {'med/uni_vs_atr/maxdiff', note.tex.num(max(round(differences, 2)), 2)}];

        % --- keys: the range over subjects of the SD over the series (ATR1D in WM; ATRcorr in GM and WM) ---
        sessionFields = {'ses_1', 'ses_2'};
        for tissueName = {'GM', 'WM'}
            if strcmp(tissueName{1}, 'WM')
                atrSd = cellfun(@(subjectField) [sd.(subjectField).ses_1.ATR.WM, sd.(subjectField).ses_2.ATR.WM], ...
                    subjectFields, 'UniformOutput', false);
                atrSd = [atrSd{:}];
                keys  = [keys; {
                    'sd/WM/ATR/min', note.tex.num(min(atrSd), 3)
                    'sd/WM/ATR/max', note.tex.num(max(atrSd), 3)}]; %#ok<AGROW>
            end
            for iSession = 1:2
                subjectSds = cellfun(@(subjectField) ...
                    sd.(subjectField).(sessionFields{iSession}).ATRcorr.(tissueName{1}), subjectFields);
                prefix     = sprintf('sd/%s/ATRcorr/%s', tissueName{1}, study.sessions{iSession, 1});
                keys       = [keys; {
                    [prefix '/min'], note.tex.num(min(subjectSds), 3)
                    [prefix '/max'], note.tex.num(max(subjectSds), 3)}]; %#ok<AGROW>
            end
        end

        % --- outputs: Tables S1 and S2, the keys and a JSON file with all numbers ---
        result = struct('nulling', nulling, 'medians', medians, 'sd', sd);
        note.tex.write_table(fullfile(config.work, 'tables', 'tab_nulling.tex'), rowsS1, 'paper_numbers');
        note.tex.write_table(fullfile(config.work, 'tables', 'tab_medians.tex'), rowsS2, 'paper_numbers');
        note.tex.write_keys(fullfile(config.work, 'tex', 'keys_paper_numbers.tex'), keys, 'paper_numbers');
        writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', 'paper_numbers.json'));
        end

        function keys = acquisition(config)
        %ACQUISITION Acquisition facts per session, from the BIDS sidecars of the data set.
        %   keys = note.numbers.acquisition(config)
        %
        %   Reads the field of view, GRAPPA factor, partial Fourier, FatNav resolution, receive channels and scan time
        %   of every series of the paper in every subject, checks that the series of a session agree, and writes
        %   one key per fact.
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     keys     n x 2 cell {key, value} written to tex/keys_acquisition.tex

        arguments
            config (1, 1) struct = note.config.setup()
        end
        study = note.config.study(config);
        keys  = cell(0, 2);
        for iSession = 1:size(study.sessions, 1)
            % --- the facts of every series of the session ---
            session = study.sessions{iSession, 1};
            facts   = {};
            for name = study.sessions{iSession, 2}
                protocol = note.config.protocol(config, name{1}, session);
                for subject = study.subjects
                    [~, sidecar]   = note.data.recon_files(config, subject{1}, protocol);
                    facts{end + 1} = struct('fov', sidecar.FOV_mm(:)', 'grappa', sidecar.GRAPPA(1), ...
                        'pf', sidecar.PartialFourier.slice, 'fatnav', sidecar.FatNavRes_mm, ...
                        'channels', sidecar.ReceiveCoilChannels, 'scanTime', sidecar.TotalScanTime_s); %#ok<AGROW>
                end
            end

            % --- they must agree, as the text quotes them once per session ---
            fact = facts{1};
            if ~all(cellfun(@(other) isequal(other, fact), facts))
                error('note:acquisition', 'The acquisition facts differ between the series of %s.', session);
            end

            % --- keys: field of view and scan time per session; the rest once (the same in both sessions) ---
            keys = [keys; {
                sprintf('acq/%s/fov', session),      sprintf('%g\\times%g\\times%g', round(fact.fov, 1))
                sprintf('acq/%s/scantime', session), ...
                    sprintf('%d\\,min %d\\,s', floor(fact.scanTime / 60), mod(fact.scanTime, 60))}]; %#ok<AGROW>
            if iSession == 1
                keys = [keys; {
                    'acq/ses-1/grappa', sprintf('%d', fact.grappa)
                    'acq/ses-1/pf',     sprintf('%d/8', round(8 * fact.pf))
                    'acq/fatnav',       sprintf('%g', fact.fatnav)
                    'acq/channels',     sprintf('%d', fact.channels)}]; %#ok<AGROW>
            end
        end
        note.tex.write_keys(fullfile(config.work, 'tex', 'keys_acquisition.tex'), keys, 'acquisition_keys');
        end

        function summary = fatnav_motion(config)
        %FATNAV_MOTION Head motion per subject from the FatNav transforms of the reconstruction.
        %   summary = note.numbers.fatnav_motion(config)
        %
        %   For every series of the paper, the RMS displacement of each fat navigator (one per inversion) relative to
        %   the first one, over a sphere of radius motion.sphereRadius (config/analysis.json) centred on the origin
        %   of the world coordinates (Jenkinson et al. 2002, NeuroImage 17:825): sqrt(r^2/5 trace(A'A) + |t|^2) with
        %   A and t the linear part and translation of the relative transform minus the identity. The motion of a
        %   series is the mean over its navigators, that of a subject the mean over its series. The text calls the
        %   subject of Figure 4 the one with the least motion; a warning is given if it is not.
        %
        %   Inputs
        %     config    struct of paths (note.config.setup)
        %
        %   Outputs
        %     summary   struct: .series (subject, protocol, meanRMS, maxRMS [mm] per series), .subjects,
        %               .meanRMSPerSubject [mm] and .leastSubject; written to results/fatnav_motion.json
        %
        %   See also fig4_lookup_failures.

        arguments
            config (1, 1) struct = note.config.setup()
        end
        parameters = note.config.analysis(config);
        study      = note.config.study(config);
        radius     = parameters.motion.sphereRadius;
        series     = struct('subject', {}, 'protocol', {}, 'meanRMS', {}, 'maxRMS', {});

        % --- RMS displacement of every navigator of every series ---
        for subject = study.subjects
            for iSession = 1:size(study.sessions, 1)
                for name = study.sessions{iSession, 2}
                    protocol        = note.config.protocol(config, name{1}, study.sessions{iSession, 1});
                    transforms      = motion_transforms(config, subject{1}, protocol);
                    rmsDisplacement = zeros(1, size(transforms, 3));
                    % displacement of the sphere relative to the first navigator
                    for iNavigator = 1:size(transforms, 3)
                        relativeTransform           = transforms(:, :, iNavigator) / transforms(:, :, 1) - eye(4);
                        linearPart                  = relativeTransform(1:3, 1:3);
                        translation                 = relativeTransform(1:3, 4);
                        rmsDisplacement(iNavigator) = sqrt(radius ^ 2 / 5 * trace(linearPart' * linearPart) ...
                            + translation' * translation);
                    end
                    series(end + 1) = struct('subject', subject{1}, 'protocol', name{1}, ...
                        'meanRMS', mean(rmsDisplacement), 'maxRMS', max(rmsDisplacement)); %#ok<AGROW>
                end
            end
        end

        % --- the subject with the least motion must be the one of Figure 4 ---
        perSubject = cellfun(@(subjectName) mean([series(strcmp({series.subject}, subjectName)).meanRMS]), ...
            study.subjects);
        [~, least] = min(perSubject);
        fig4       = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'fig4_params.json')));
        if ~strcmp(study.subjects{least}, fig4.subject)
            warning('note:motion', 'The subject with the least motion is %s, but Figure 4 shows %s.', ...
                study.subjects{least}, fig4.subject);
        end
        summary = struct('series', series, 'subjects', {study.subjects}, 'meanRMSPerSubject', perSubject, ...
            'leastSubject', study.subjects{least});
        writelines(jsonencode(summary, 'PrettyPrint', true), fullfile(config.work, 'results', 'fatnav_motion.json'));
        end

        function result = pd_fit(config, options)
        %PD_FIT Tissue proton density (GM = 1) from the radius of the signal pair, per series (model ME).
        %   result = note.numbers.pd_fit(config)
        %   result = note.numbers.pd_fit(config, 'Session', session)
        %
        %   For every subject and series of the session, fits the PD of GM, WM and CSF with the corrected signal
        %   model (Sa2RAGE B1+ and eta(R1); model ME of the companion paper). Per voxel |s| = A PD |S(R1; eta, B1+)|,
        %   with |s| the radius of the signal pair after the maximum-likelihood common phase (square root of the
        %   largest eigenvalue of the 2 x 2 scatter matrix of (I2, I1)) and A a smooth receive field. With
        %   q = |s| / |S_model(R1)| the fit iterates A = smooth(q / PD_v) (normalised Gaussian in the mask,
        %   pdFit.sigmaMm, at half resolution), PD_t = median(q / A) in tissue t (c_t > tissueThreshold) and
        %   PD_v = sum_t c_t PD_t / sum_t c_t, with PD_GM = 1. Figure 4 divides each voxel by the PD fitted on the
        %   other series of the session.
        %
        %   Inputs
        %     config    struct of paths (note.config.setup)
        %
        %   Options
        %     'Session'  session label (default 'ses-1')
        %
        %   Outputs
        %     result    struct with one field per series (<subject>_<protocol>): subject, protocol, PD [GM WM CSF],
        %               n (pure voxels per tissue) and spread (10-90 % range of the residual ratio per tissue);
        %               written to results/pd_fit_<session>.json
        %
        %   See also note.util.fit_receive, fig4_lookup_failures.

        arguments
            config (1, 1) struct        = note.config.setup()
            options.Session (1, :) char = 'ses-1'
        end
        session = options.Session;

        parameters    = note.config.analysis(config);
        fitParameters = parameters.pdFit;
        study         = note.config.study(config);
        names         = study.sessions{strcmp(study.sessions(:, 1), session), 2};
        read          = @(file) double(note.data.read(file));
        result        = struct();
        for subject = study.subjects
            for name = names
                protocol = note.config.protocol(config, name{1}, session);

                % --- radius of the INV1/INV2 pair after removing their common phase (the largest singular value of
                %     the real 2 x 2 matrix [Re I1 Im I1; Re I2 Im I2]) ---
                recon             = note.data.recon_files(config, subject{1}, protocol);
                I1                = complex(read(recon.inv1Real), read(recon.inv1Imag));
                I2                = complex(read(recon.inv2Real), read(recon.inv2Imag));
                magnitude1Squared = abs(I1) .^ 2;
                magnitude2Squared = abs(I2) .^ 2;
                magnitude         = sqrt(0.5 * (magnitude1Squared + magnitude2Squared) ...
                    + 0.5 * sqrt((magnitude2Squared - magnitude1Squared) .^ 2 + 4 * real(conj(I1) .* I2) .^ 2));
                clear I1 I2 magnitude1Squared magnitude2Squared

                % --- tissue maps, R1 and eta of model ME, Sa2RAGE B1+ in the MP2RAGE grid; R1 of M0 (ATR1D) and
                %     MB (ATR1DB1c) only for the mask ---
                tissueProbability = cellfun(@double, note.data.tissue_maps(config, subject{1}, protocol), ...
                    'UniformOutput', false);
                R1      = read(note.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1'));
                eta     = read(note.data.derivative(config, subject{1}, protocol, 'ATR1DEtaR1', 'Suffix', 'eta'));
                R1M0    = read(note.data.derivative(config, subject{1}, protocol, 'ATR1D'));
                R1MB    = read(note.data.derivative(config, subject{1}, protocol, 'ATR1DB1c'));
                B1      = read(note.data.derivative(config, subject{1}, protocol, 'B1inMP2RAGE', 'Suffix', 'TB1map'));
                B1Valid = read(note.data.derivative(config, subject{1}, protocol, 'B1valid', 'Suffix', 'mask')) > 0.5;

                % --- voxels used: brain, valid B1+ above minB1, a signal, R1 above minR1 in all three models ---
                mask = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) ...
                    > parameters.brainThreshold & B1Valid & B1 > fitParameters.minB1 & magnitude > 0 ...
                    & R1 > fitParameters.minR1 & R1M0 > fitParameters.minR1 & R1MB > fitParameters.minR1;
                clear R1M0 R1MB
                index       = find(mask);
                info        = niftiinfo(recon.inv1Real);
                sigmaVoxels = fitParameters.sigmaMm ./ info.PixelDimensions(1:3);

                % --- tissue fractions (rows sum to 1) and the pure-tissue voxels ---
                fractions = [tissueProbability{1}(index), tissueProbability{2}(index), tissueProbability{3}(index)];
                weights   = fractions ./ max(sum(fractions, 2), 1e-6);
                pure      = fractions > parameters.tissueThreshold;

                % --- model signal for the voxel's R1, B1+ and eta (unit PD and receive field) ---
                sequence = protocol_sequence(config, subject{1}, protocol);
                signals  = atr.model.signal(sequence, R1(index), 'B1', B1(index), 'Eta', eta(index));

                % --- q = measured / model = PD x receive field; fit_receive separates the two ---
                signalRatio              = magnitude(index) ./ vecnorm(signals, 2, 2);
                [pdTissue, receiveField] = note.util.fit_receive(signalRatio, mask, weights, pure, ...
                    'SigmaVoxels', sigmaVoxels, 'Iterations', fitParameters.iterations);

                % --- residual ratio and its 10-90 % spread in pure tissue (quality of the fit) ---
                ratio        = signalRatio ./ (receiveField .* (weights * pdTissue'));
                spread       = arrayfun(@(iTissue) diff(note.util.percentile(ratio(pure(:, iTissue)), [10 90])), 1:3);
                key          = matlab.lang.makeValidName(sprintf('%s_%s', subject{1}, name{1}));
                result.(key) = struct('subject', subject{1}, 'protocol', name{1}, 'PD', pdTissue, ...
                    'n', sum(pure, 1), 'spread', spread);
                fprintf('%s %s: WM/GM %.3f CSF/GM %.3f\n', subject{1}, name{1}, pdTissue(2), pdTissue(3));
            end
        end
        writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', ...
            sprintf('pd_fit_%s.json', session)));
        end

    end
end

% --- local functions ---

function keys = flatten(value, prefix)
% Keys of a struct: nested fields joined with '/', vector entries numbered /1, /2, ...; text values are skipped.
keys = cell(0, 2);
if isstruct(value) && numel(value) > 1
    for iElement = 1:numel(value)
        keys = [keys; flatten(value(iElement), sprintf('%s/%d', prefix, iElement))]; %#ok<AGROW>
    end
elseif isstruct(value)
    for field = fieldnames(value)'
        if startsWith(field{1}, 'x_')                       % _comment
            continue
        end
        keys = [keys; flatten(value.(field{1}), [prefix '/' field{1}])]; %#ok<AGROW>
    end
elseif isnumeric(value) && isscalar(value)
    keys = {prefix, sprintf('%g', value)};
elseif isnumeric(value)
    for iEntry = 1:numel(value)
        keys = [keys; {sprintf('%s/%d', prefix, iEntry), sprintf('%g', value(iEntry))}]; %#ok<AGROW>
    end
end
end

function session = session_of(study, protocolName)
% Session of a protocol of the paper (the six series have distinct names).
for iSession = 1:size(study.sessions, 1)
    if ismember(protocolName, study.sessions{iSession, 2})
        session = study.sessions{iSession, 1};
        return
    end
end
error('note:study', 'Protocol %s is not one of the series of the paper.', protocolName);
end

function sequence = protocol_sequence(config, subject, protocol)
% Sequence parameters of a series for atr.model.signal, from its inv-1 sidecar (as the look-up table uses them).
sequenceParameters = note.data.lookup_table(config, subject, protocol).MP2RAGE;
sequence           = struct('TR', sequenceParameters.TR, 'TI', sequenceParameters.TIs, ...
    'FA', sequenceParameters.FlipDegrees, 'ES', sequenceParameters.TRFLASH, 'nPart', sequenceParameters.NZslices);
end

function signals = model_signals(protocol, R1, B1, eta)
% Model INV1 and INV2 signals of a protocol of config/protocols.json for the R1 values, at one B1+ and eta.
sequence = struct('TR', protocol.TR_s, 'TI', protocol.TI_ms(:)' / 1e3, 'FA', protocol.FA_deg(:)', ...
    'ES', protocol.ES_ms / 1e3, 'nPart', protocol.nPart);
signals  = atr.model.signal(sequence, R1, 'B1', B1, 'Eta', eta);
end

function sensitivity = b1_sensitivity(protocol, parameters, R1)
% Per cent error of the R1 that the B1+ = 1 ATR look-up assigns to GM and WM when the true B1+ deviates.
modelSignals           = model_signals(protocol, R1, 1, parameters.eta);
[~, ~, atrLookupTable] = atr.model.contrasts(modelSignals(:, 1), modelSignals(:, 2));
truth                  = [parameters.b1Sensitivity.R1GM, parameters.b1Sensitivity.R1WM];
sensitivity            = struct('B1', parameters.B1Variation(:)', 'GM', zeros(1, numel(parameters.B1Variation)), ...
    'WM', zeros(1, numel(parameters.B1Variation)));
tissues                = {'GM', 'WM'};
for iB1 = 1:numel(parameters.B1Variation)
    % signal of GM and WM at the deviating B1+, looked up in the B1+ = 1 table (nearest ATR, circular period 1)
    signals          = model_signals(protocol, truth(:), parameters.B1Variation(iB1), parameters.eta);
    [~, ~, atrValue] = atr.model.contrasts(signals(:, 1), signals(:, 2));
    for iTissue = 1:2
        distance                             = abs(mod(atrLookupTable - atrValue(iTissue) + 0.5, 1) - 0.5);
        [~, iNearest]                        = min(distance);
        sensitivity.(tissues{iTissue})(iB1) = 100 * (R1(iNearest) / truth(iTissue) - 1);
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
[numerator, denominator] = rat(partialFourier);
fractionText             = sprintf('%d/%d', numerator * 8 / denominator, 8);
end

function transforms = motion_transforms(config, subject, protocol)
% FatNav transforms (4 x 4 x navigators) of a series, from the derivatives of the data set.
file       = fullfile(config.derivatives, subject, protocol.ses, 'anat', ...
    sprintf('%s_%s_acq-%s_desc-FatNav_motion.json', subject, protocol.ses, protocol.name));
motion     = jsondecode(fileread(file));
transforms = permute(motion.mats, [2 3 1]);
end
