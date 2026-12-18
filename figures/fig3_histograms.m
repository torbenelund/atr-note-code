function fig3_histograms(config, options)
%FIG3_HISTOGRAMS ATR paper, Figure 3 and its supplementary versions S1 and S2: R1 histograms in the brain.
%   fig3_histograms(config)
%   fig3_histograms(config, 'Role', role)
%
%   One column per resolution: 0.9 mm (ses-1: A900, B900, C900), 0.6 mm (ses-2: A600, B600, C600) and the same
%   0.6 mm maps after non-local-means filtering matched to the noise of the 0.9 mm maps. Rows 1-4 are the look-ups
%   without correction (UNI 1D, UNI-weighted 2D, DSR-weighted 2D, ATR 1D; B1+ = 1, eta of config/analysis.json);
%   open circles mark each protocol's predicted UNI folds (blue) and DSR kinks (green) on its own histogram. Row 5 is
%   ATR with the Sa2RAGE B1+ and the linear eta(R1) of the companion paper, with the cross-protocol SD of the GM and
%   WM medians (probability > tissueThreshold). Brain: c1 + c2 + c3 > brainThreshold of each protocol's R1
%   segmentation. Densities in s (bin width 0.005 s^-1).
%
%   Inputs
%     config    struct from note.config.setup (default: note.config.setup())
%
%   Options
%     'Role'    'main', 'si1' or 'si2': one figure of config/fig3_params.json (each one subject); 'all' (default)
%               draws all three
%
%   Outputs (files in config.work)
%     figures/fig3_r1_histograms_<role>.{pdf,png}   the figure
%     results/fig3_medians_<role>.json              GM and WM medians of every map and their cross-protocol SD
%     tex/keys_fig3_<role>.tex                      the keys of the text and caption, incl. fig3/<role>/subject
%
%   Example
%     fig3_histograms(note.config.setup(), 'Role', 'main')
%
%   See also note.fig.manual_legend, note.data.tissue_ranges.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct     = note.config.setup()
    options.Role (1, :) char = 'all'
end
role = options.Role;
% subjects of the three versions (main figure, SI 1, SI 2) from config/fig3_params.json; 'all' draws all
figureParameters = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'fig3_params.json'))).figures;
if strcmp(role, 'all')
    for iFigure = 1:numel(figureParameters)
        fig3_histograms(config, 'Role', figureParameters(iFigure).role);
    end
    return
end
% --- settings: columns (sessions, NLM), rows (look-ups), histogram bins, tissue ranges ---
subject = figureParameters(strcmp({figureParameters.role}, role)).subject;
style   = note.fig.style();
% columns: title, session, protocols, and whether the NLM-filtered maps are shown
columns = struct( ...
    'title', {'0.9 mm', '0.6 mm', '0.6 mm, NLM matched to 0.9 mm'}, ...
    'ses',   {'ses-1', 'ses-2', 'ses-2'}, ...
    'names', {{'A900', 'B900', 'C900'}, {'A600', 'B600', 'C600'}, {'A600', 'B600', 'C600'}}, ...
    'nlm',   {false, false, true});
% rows: the look-up (desc of the R1 map), its label, and which predicted turning points are ringed (the UNI look-ups
% fail at UNI folds, the DSR look-up at DSR kinks; ATR 1D shows both, the corrected ATR none)
rows = struct( ...
    'desc',  {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D', 'ATR1DEtaR1'}, ...
    'label', {'\textbf{UNI 1D-LUT}', '\textbf{UNI-weighted 2D-LUT}', '\textbf{DSR-weighted 2D-LUT}', ...
        '\textbf{ATR 1D-LUT}', '\textbf{ATR}\ +\ $B_1^+$\ +\ $\eta(R_1)$'}, ...
    'marks', {{'UNI'}, {'UNI'}, {'DSR'}, {'UNI', 'DSR'}, {}});
markColour   = struct('UNI', style.uni, 'DSR', style.dsr);
xLimits      = [0.03 1.6];
binWidth     = 0.005;
edges        = 0:binWidth:2;
centres      = 0.5 * (edges(1:end - 1) + edges(2:end));
tissueRanges = note.data.tissue_ranges(config);
tissueNames  = {'CSF', 'GM', 'WM'};
ink          = style.ink;
nRows        = numel(rows);
nColumns     = numel(columns);

% tissue and brain thresholds
analysisParameters = note.config.analysis(config);

% layout (normalised), as the matplotlib original after tight_layout, on 17.56 x 20.57 cm (8.1 in)
figWidth  = style.width.double;
figHeight = 8.1 * 2.54;
axLeft    = 0.0447 + (0:nColumns - 1) * 0.3270;
axBottom  = 0.0432 + (nRows - 1:-1:0) * 0.18905;
axWidth   = 0.2992;
axHeight  = 0.1770;

% a grid of axes: one row per look-up, one column per session or NLM version
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 figWidth figHeight]);
ax  = gobjects(nRows, nColumns);
for iRow = 1:nRows
    for iColumn = 1:nColumns
        ax(iRow, iColumn) = axes(fig, 'Units', 'normalized', ...
            'Position', [axLeft(iColumn) axBottom(iRow) axWidth axHeight]);
        hold(ax(iRow, iColumn), 'on');
    end
end

% R1 histograms of every protocol, with the predicted folds and kinks; medians of the last row
yMax      = zeros(nRows, 1);
results   = struct('subject', subject, 'columns', []);
sdMedians = zeros(nColumns, 2);
for iColumn = 1:nColumns
    column     = columns(iColumn);
    protocols  = note.config.protocols(config, 'Session', column.ses);
    protocols  = protocols(ismember({protocols.name}, column.names));
    [~, order] = ismember(column.names, {protocols.name});
    protocols  = protocols(order);
    % keep the protocols whose maps exist (the NLM column needs the filtered maps)
    exists    = arrayfun(@(protocol) isfile(map_file(config, subject, protocol, rows(end), column.nlm)), protocols);
    protocols = protocols(exists);
    medians   = zeros(numel(protocols), 2);
    for iProtocol = 1:numel(protocols)
        protocol = protocols(iProtocol);
        colour   = note.fig.hex_to_rgb(protocol.colour);
        % tissue probabilities and the brain mask of this series
        tissue = cell(1, 3);
        for iTissue = 1:3
            tissue{iTissue} = note.data.read(note.data.tissue_file(config, subject, protocol, iTissue));
        end
        brain       = (tissue{1} + tissue{2} + tissue{3}) > analysisParameters.brainThreshold;
        % fold (UNI) and kink (DSR) positions of the protocol's look-up
        lookupTable = note.data.lookup_table(config, subject, protocol);
        turning.UNI = lookupTable.R1(note.util.turning_points(lookupTable.UNI(:)));
        turning.DSR = lookupTable.R1(note.util.turning_points(lookupTable.DSR(:)));
        for iRow = 1:nRows
            % brain histogram as a density (area 1)
            R1Map   = note.data.read(map_file(config, subject, protocol, rows(iRow), column.nlm));
            counts  = histcounts(R1Map(brain), edges);
            density = counts / sum(counts) / binWidth;
            axPanel = ax(iRow, iColumn);
            plot(axPanel, centres, density, '-', 'Color', colour, 'LineWidth', 0.9, 'LineJoin', 'round');
            yMax(iRow) = max(yMax(iRow), max(density));
            smoothed   = conv(density, ones(1, 3) / 3, 'same');      % ring on the lightly smoothed curve
            % rings at the predicted folds/kinks that matter for this look-up
            for mark = rows(iRow).marks
                markR1 = turning.(mark{1});
                markR1 = markR1(markR1 > xLimits(1) & markR1 < xLimits(2));
                for iMark = 1:numel(markR1)
                    plot(axPanel, markR1(iMark), interp1(centres, smoothed, markR1(iMark)), 'o', 'MarkerSize', 3.8, ...
                        'MarkerFaceColor', 'w', 'MarkerEdgeColor', markColour.(mark{1}), 'LineWidth', 1.1);
                end
            end
            % GM and WM medians of the corrected ATR (last row) for the cross-protocol SD
            if iRow == nRows
                medians(iProtocol, :) = [median(R1Map(tissue{1} > analysisParameters.tissueThreshold)), ...
                    median(R1Map(tissue{2} > analysisParameters.tissueThreshold))];
            end
        end
    end
    % cross-protocol SD of the medians, shown in the last row and stored in the JSON
    if numel(protocols) > 1
        sdMedians(iColumn, :) = std(medians, 0, 1);
    else
        sdMedians(iColumn, :) = NaN;
    end
    results.columns(iColumn).title     = column.title;
    results.columns(iColumn).protocols = {protocols.name};
    results.columns(iColumn).medianGM  = medians(:, 1)';
    results.columns(iColumn).medianWM  = medians(:, 2)';
    results.columns(iColumn).sdGM      = sdMedians(iColumn, 1);
    results.columns(iColumn).sdWM      = sdMedians(iColumn, 2);

    % column title, and a protocol legend except in the NLM column
    title(ax(1, iColumn), ['\textbf{' column.title '}'], 'FontSize', style.fontSize.title, ...
        'Interpreter', style.interpreter, 'Color', ink, 'FontWeight', 'normal');
    if ~column.nlm
        % one entry per protocol: a line in its colour, labelled e.g. A$_{900}$
        entries = arrayfun(@(protocol) struct( ...
            'label', sprintf('%s$_{%s}$', protocol.name(1), protocol.name(2:end)), ...
            'lineSpec', '-', ...
            'props', {{'Color', note.fig.hex_to_rgb(protocol.colour), 'LineWidth', 1.4}}), protocols);
        note.fig.manual_legend(ax(1, iColumn), [1.0 0.84], 'northeast', entries, 'HandleLength', 1.4);
    end
end

% axes styling, shared y range per row
for iRow = 1:nRows
    % one y range per row, as matplotlib's autoscale with some headroom
    high    = 1.05 * yMax(iRow) * (1.12 + 0.20 * (iRow == nRows));      % matplotlib autoscale margin, then headroom
    yLimits = [-0.06 * high, high];
    yTicks  = note.fig.nice_ticks(high, 'MaxBins', 4);
    for iColumn = 1:nColumns
        axPanel = ax(iRow, iColumn);
        if iRow == nRows
            axPanel.Color = note.fig.hex_to_rgb('#f5f5f2');      % light background marks the corrected row
        end
        % tissue ranges as shaded bands (names in the top row)
        for iTissue = 1:3
            tissueRange = tissueRanges.(tissueNames{iTissue});
            patch(axPanel, tissueRange([1 2 2 1]), yLimits([1 1 2 2]), style.tissue.(tissueNames{iTissue}), ...
                'FaceAlpha', 0.45, 'EdgeColor', 'none');
            if iRow == 1
                text(axPanel, mean(tissueRange), yLimits(1) + 0.995 * diff(yLimits), tissueNames{iTissue}, ...
                    'FontSize', 5.8, 'Color', [0.35 0.35 0.35], 'HorizontalAlignment', 'center', ...
                    'VerticalAlignment', 'top', 'Interpreter', style.interpreter);
            end
        end
        plot(axPanel, xLimits, [0 0], '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 0.6);
        uistack(findobj(axPanel.Children, 'Type', 'patch'), 'bottom');
        % axes style; y labels only in the first column
        set(axPanel, 'XLim', xLimits, 'YLim', yLimits, 'Box', 'off', 'Layer', 'top', 'TickDir', 'out', ...
            'LineWidth', style.axesLineWidth, 'XColor', ink, 'YColor', ink, 'FontSize', style.fontSize.tick, ...
            'TickLabelInterpreter', style.interpreter, 'TickLength', [2.5 2.5] / 148.9, 'YTick', yTicks, ...
            'XTick', [0.5 1.0 1.5]);
        note.fig.draw_frame(axPanel, 'LineWidth', style.axesLineWidth, 'Colour', ink);
        if iColumn == 1
            axPanel.YTickLabel = arrayfun(@(tick) sprintf('$%g$', tick), yTicks, 'UniformOutput', false);
        else
            axPanel.YTickLabel = {};
        end
        % x tick labels and minor ticks only in the bottom row, with the SD box
        if iRow < nRows
            axPanel.XAxis.TickLength = [0 0];
            axPanel.XTickLabel       = {};
        else
            axPanel.XTickLabel = {'$0.5$', '$1.0$', '$1.5$'};
            minorLength        = 1.4 / (axHeight * figHeight / 2.54 * 72) * diff(yLimits);
            for xTick = setdiff(round(0.1:0.1:1.5, 1), [0.5 1.0 1.5])
                plot(axPanel, [xTick xTick], yLimits(1) - [0 minorLength], '-', 'Color', ink, 'LineWidth', 0.4, ...
                    'Clipping', 'off');
            end
            xlabel(axPanel, '$R_1$ [s$^{-1}$]', 'FontSize', style.fontSize.base, 'Interpreter', style.interpreter, ...
                'Color', ink);
            % box with the SD over the protocols of the GM and WM medians (corrected ATR)
            text(axPanel, 0.98, 0.97, {'SD of medians [s$^{-1}$]', sprintf('GM %.4f \\ \\ WM %.4f', ...
                sdMedians(iColumn, :))}, ...
                'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 6, ...
                'Color', ink, 'Interpreter', style.interpreter, 'BackgroundColor', 'w', ...
                'EdgeColor', [0.8 0.8 0.8], 'LineWidth', 0.5, 'Margin', 2);
        end
    end
    ylabel(ax(iRow, 1), rows(iRow).label, 'FontSize', style.fontSize.base, 'Interpreter', style.interpreter, ...
        'Color', ink);
end

% --- legend of the fold/kink rings in the top middle panel, then the outputs (medians JSON, subject key, figure) ---
entries = struct('label', {'predicted UNI fold', 'predicted DSR kink'}, 'lineSpec', {'o', 'o'}, ...
    'props', {{'MarkerSize', 3.8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', style.uni, 'LineWidth', 1.1}, ...
    {'MarkerSize', 3.8, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', style.dsr, 'LineWidth', 1.1}});
note.fig.manual_legend(ax(1, 2), [0.03 0.86], 'northwest', entries, 'HandleLength', 1.0);

resultsFolder = fullfile(config.work, 'results');
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end
writelines(jsonencode(results, 'PrettyPrint', true), fullfile(resultsFolder, sprintf('fig3_medians_%s.json', role)));
note.tex.write_keys(fullfile(config.work, 'tex', sprintf('keys_fig3_%s.tex', role)), ...
    {sprintf('fig3/%s/subject', role), sprintf('%d', sscanf(subject, 'sub-%d'))}, 'fig3_histograms');
note.fig.save_figure(fig, fullfile(config.work, 'figures', sprintf('fig3_r1_histograms_%s', role)));
close(fig);
end

% --- local functions ---

function file = map_file(config, subject, protocol, row, nlm)
% R1 map of one look-up row; nlm true: the NLM-filtered map of the toolbox.
if nlm
    file = note.data.derivative(config, subject, protocol, [row.desc 'NLM']);
else
    file = note.data.derivative(config, subject, protocol, row.desc);
end
end
