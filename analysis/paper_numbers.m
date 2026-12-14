function result = paper_numbers(config)
%PAPER_NUMBERS ATR paper, Tables S1 and S2 and the result numbers of the Results and Discussion.
%   result = paper_numbers(config) uses the six protocols of the ATR paper in all subjects (B1+ = 1, eta 0.96 unless
%   stated) and computes
%   (1) the nulling ratio of each look-up at every predicted UNI fold and DSR kink within the fold range (positions
%       from each protocol's LUT JSON): R1 histograms pooled over subjects in the brain (c1 + c2 + c3 > 0.5),
%       density within +-window of the position divided by the mean density in the neighbourhood on both sides
%       (1 = no gap);
%   (2) the GM (c1 > 0.9) and WM (c2 > 0.9) medians per subject and protocol of the UNI 1D-LUT, the ATR 1D-LUT and
%       the ATR with Sa2RAGE B1+ and linear eta(R1) (ATR*), with the cross-protocol SD per subject and session.
%   It writes the bodies of Tables S1 and S2, the keys of the numbers quoted in the text and a JSON file.
%
%   Reads:  config/protocols.json; config/analysis.json; sidecars of the data set; toolbox derivatives
%           (R1 maps of the look-ups, ATR1DEtaR1, GM/WM/CSF probseg)
%   Writes: tables/tab_nulling.tex; tables/tab_medians.tex; tex/keys_paper_numbers.tex; results/paper_numbers.json
%
%   See also protocol_table.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
end
% --- settings: subjects, protocols per session, look-ups and the histogram grid of the nulling test ---
parameters  = note.io.analysis_config(config);
nul         = parameters.nulling;  % window and neighbourhood of the nulling ratio
subjects    = {'sub-01', 'sub-02', 'sub-03'};
sessions    = {'ses-1', {'A900', 'B900', 'C900'}; 'ses-2', {'A600', 'B600', 'C600'}};
lookups     = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'};
medianKinds = {'UNI1D', 'ATR', 'ATRcorr'};
edges       = nul.histRange(1):nul.binWidth:nul.histRange(2);
centres     = 0.5 * (edges(1:end - 1) + edges(2:end));
typeNames   = {'UNI fold', 'DSR kink'};

% one row per fold or kink position (nulling ratio of every look-up); medians per subject, protocol, look-up
nulling = struct('protocol', {}, 'type', {}, 'R1', {}, 'UNI1D', {}, 'UNIw2D', {}, 'DSRw2D', {}, 'ATR1D', {});
medians = struct();
for iSession = 1:size(sessions, 1)
    % protocols of this session (TR, TI, flip angles ...) from the sidecars
    protocols = note.io.protocols(config, sessions{iSession, 1});
    for name = sessions{iSession, 2}
        % one protocol: its R1 histograms are pooled over the three subjects
        protocol  = protocols(strcmp({protocols.name}, name{1}));
        counts    = zeros(numel(lookups), numel(centres));
        positions = [];
        for subject = subjects
            % tissue probabilities c1-c3 of this series (R1 segmentation of the toolbox)
            tissue = cell(1, 3);
            for iTissue = 1:3
                tissue{iTissue} = note.io.read_nifti(note.io.tissue_file(config, subject{1}, protocol, iTissue));
            end
            % brain mask: the tissue probabilities sum to more than brainThreshold
            brain = (tissue{1} + tissue{2} + tissue{3}) > parameters.brainThreshold;
            maps  = struct();
            for iLookup = 1:numel(lookups)
                % R1 map of every look-up; its brain histogram is added to the pooled counts
                R1Map             = note.io.read_nifti(note.io.find_derivative(config, subject{1}, protocol, ...
                    lookups{iLookup}));
                counts(iLookup, :)      = counts(iLookup, :) + histcounts(R1Map(brain), edges);
                maps.(lookups{iLookup}) = R1Map;
            end
            % ATR = the 1D ATR look-up (B1+ = 1, eta 0.96); ATRcorr = ATR with Sa2RAGE B1+ and eta(R1)
            maps.ATR     = maps.ATR1D;
            maps.ATRcorr = note.io.read_nifti(note.io.find_derivative(config, subject{1}, protocol, 'ATR1DEtaR1'));
            field        = matlab.lang.makeValidName(subject{1});
            % GM and WM medians of each look-up (pure tissue: probability > tissueThreshold)
            for kind = medianKinds
                medians.(field).(name{1}).(kind{1}) = struct( ...
                    'GM', double(median(maps.(kind{1})(tissue{1} > parameters.tissueThreshold))), ...
                    'WM', double(median(maps.(kind{1})(tissue{2} > parameters.tissueThreshold))));
            end
            % fold (UNI) and kink (DSR) positions of the protocol's look-up table; type 1 = fold, 2 = kink
            if isempty(positions)
                lookupTable = note.io.lookup_table(config, subject{1}, protocol);
                positions   = [lookupTable.R1(note.util.turning_points(lookupTable.UNI(:))), ...
                    ones(numel(note.util.turning_points(lookupTable.UNI(:))), 1); ...
                    lookupTable.R1(note.util.turning_points(lookupTable.DSR(:))), ...
                    2 * ones(numel(note.util.turning_points(lookupTable.DSR(:))), 1)];
            end
        end
        % nulling ratio at each position: density near the position / density around it
        for k = 1:size(positions, 1)
            x = positions(k, 1);
            if ~(x > parameters.foldRange(1) && x < parameters.foldRange(2))  % only positions in the R1 range of tissue
                continue
            end
            distance = abs(centres - x);
            row      = struct('protocol', name{1}, 'type', typeNames{positions(k, 2)}, 'R1', x);
            for iLookup = 1:numel(lookups)
                % mean count within +-window of the position, and in the neighbourhood on both sides (1 = no gap)
                inner = mean(counts(iLookup, distance <= nul.window));
                outer = mean(counts(iLookup, distance >= nul.neighbourhood(1) & distance <= nul.neighbourhood(2)));
                row.(lookups{iLookup}) = inner / outer;
            end
            nulling(end + 1) = row; %#ok<AGROW>
        end
    end
end

% ---- Table S1 ---------------------------------------------------------------------------------------------------
rowsS1 = {};
for k = 1:numel(nulling)
    nullingR1 = nulling(k);
    if k > 1 && nullingR1.protocol(end - 2) ~= nulling(k - 1).protocol(end - 2)
        rowsS1{end + 1} = '\midrule'; %#ok<AGROW>
    end
    rowsS1{end + 1} = sprintf('\\prot{%s}{%s} & %s %.3f & %.2f & %.2f & %.2f & %.2f', nullingR1.protocol(1), ...
        nullingR1.protocol(2:end), nullingR1.type, nullingR1.R1, nullingR1.UNI1D, nullingR1.UNIw2D, ...
        nullingR1.DSRw2D, nullingR1.ATR1D); %#ok<AGROW>
end

% ---- Table S2 and SDs ------------------------------------------------------------------------------------------
rowsS2 = {};
% cross-protocol SD of the medians per subject, session, look-up and tissue
sd     = struct();
for iSubject = 1:numel(subjects)
    field = matlab.lang.makeValidName(subjects{iSubject});
    first = true;
    for iSession = 1:size(sessions, 1)
        for name = sessions{iSession, 2}
            protocolMedians = medians.(field).(name{1});
            subjectLabel    = '';
            % subject number on its first row only
            if first
                subjectLabel = sprintf('%d', iSubject);
                first        = false;
            end
            rowsS2{end + 1} = sprintf('%s & \\prot{%s}{%s} & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f', subjectLabel, ...
                name{1}(1), name{1}(2:end), protocolMedians.UNI1D.GM, protocolMedians.ATR.GM, ...
                protocolMedians.ATRcorr.GM, protocolMedians.UNI1D.WM, protocolMedians.ATR.WM, ...
                protocolMedians.ATRcorr.WM); %#ok<AGROW>
        end
        for kind = medianKinds
            for tissueName = {'GM', 'WM'}
                % SD over the three protocols of the session
                values = cellfun(@(protocolName) medians.(field).(protocolName).(kind{1}).(tissueName{1}), ...
                    sessions{iSession, 2});
                sd.(field).(matlab.lang.makeValidName(sessions{iSession, 1})).(kind{1}).(tissueName{1}) = std(values);
            end
        end
    end
end

% ---- keys -----------------------------------------------------------------------------------------------------
% nulling ratios: folds in the UNI look-ups, kinks in the DSR look-up, and the ATR at all positions
isFold   = strcmp({nulling.type}, 'UNI fold');
foldKink = [[nulling(isFold).UNI1D], [nulling(isFold).UNIw2D], [nulling(~isFold).DSRw2D]];
dsrKink  = [nulling(~isFold).DSRw2D];
atrAll   = [nulling.ATR1D];
% ratio as a percentage
percent = @(v) sprintf('%.0f', 100 * v);
keys    = {'nulling/countword', note.tex.word(numel(nulling)); ...
    'nulling/foldkink/min', percent(min(round(foldKink, 2))); 'nulling/foldkink/max', percent(max(round(foldKink, ...
    2))); ...
    'nulling/dsrkink/min', percent(min(round(dsrKink, 2))); 'nulling/dsrkink/max', percent(max(round(dsrKink, 2))); ...
    'nulling/atr/min', percent(min(round(atrAll, 2))); 'nulling/atr/max', percent(max(round(atrAll, 2)))};
% WM medians of A900 and A600 (the protocols with a fold in WM) for the UNI and the ATR look-up
subjectFields = cellfun(@matlab.lang.makeValidName, subjects, 'UniformOutput', false);
get           = @(protocolName, kind, ...
    tissueName) cellfun(@(subjectField) medians.(subjectField).(protocolName).(kind).(tissueName), ...
    subjectFields);
for protocolName = {'A900', 'A600'}
    for kind = {'UNI1D', 'ATR'}
        wmMedians = round(get(protocolName{1}, kind{1}, 'WM'), 2);
        keys      = [keys; {sprintf('med/%s/WM/%s/min', protocolName{1}, kind{1}), note.tex.num(min(wmMedians), 2); ...
            sprintf('med/%s/WM/%s/max', protocolName{1}, kind{1}), note.tex.num(max(wmMedians), 2)}]; %#ok<AGROW>
    end
end
% largest |UNI 1D - ATR| of the medians outside the WM of A900 and A600 (no fold in GM or WM)
differences = [];
for subjectField = subjectFields
    for iSession = 1:size(sessions, 1)
        for protocolName = sessions{iSession, 2}
            protocolMedians = medians.(subjectField{1}).(protocolName{1});
            differences(end + 1) = abs(protocolMedians.UNI1D.GM - protocolMedians.ATR.GM); %#ok<AGROW>
            if ~ismember(protocolName{1}, {'A900', 'A600'})
                differences(end + 1) = abs(protocolMedians.UNI1D.WM - protocolMedians.ATR.WM); %#ok<AGROW>
            end
        end
    end
end
keys = [keys; {'med/uni_vs_atr/maxdiff', note.tex.num(max(round(differences, 2)), 2)}];
% cross-protocol SD ranges over subjects
sessionFields = {'ses_1', 'ses_2'};
for tissueName = {'GM', 'WM'}
    if strcmp(tissueName{1}, 'WM')                       % the text quotes the uncorrected ATR SD in WM only
        atrSd = cellfun(@(subjectField) [sd.(subjectField).ses_1.ATR.WM, sd.(subjectField).ses_2.ATR.WM], ...
            subjectFields, 'UniformOutput', false);
        atrSd = [atrSd{:}];
        keys  = [keys; {'sd/WM/ATR/min', note.tex.num(min(atrSd), 3); 'sd/WM/ATR/max', ...
            note.tex.num(max(atrSd), 3)}]; %#ok<AGROW>
    end
    for iSession = 1:2
        subjectSds    = cellfun(@(subjectField) sd.(subjectField).(sessionFields{iSession}).ATRcorr.(tissueName{1}), ...
            subjectFields);
        prefix = sprintf('sd/%s/ATRcorr/%s', tissueName{1}, sessions{iSession, 1});
        keys   = [keys; {[prefix '/min'], note.tex.num(min(subjectSds), 3); ...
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
