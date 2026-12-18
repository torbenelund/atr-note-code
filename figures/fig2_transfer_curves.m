function fig2_transfer_curves(config, options)
%FIG2_TRANSFER_CURVES ATR paper, Figure 2: transfer curves of UNI, DSR and ATR versus R1.
%   fig2_transfer_curves(config)
%   fig2_transfer_curves(config, Name, Value)
%
%   Draws the curves for the three 0.9 mm (row 1) and the three 0.6 mm (row 2) protocols with the eta of
%   config/analysis.json: solid B1+ = 1, dotted B1+ = 0.9 and 1.1. The x ticks of the UNI and DSR panels mark the
%   UNI folds and DSR kinks of the row's protocols (protocol colour, B1+ = 1). Shaded: typical R1 ranges of CSF, GM
%   and WM in this study (10th to 90th percentile of the ATR R1, results/tissue_r1_ranges.json).
%
%   Inputs
%     config            struct from note.config.setup (default: note.config.setup())
%
%   Options
%     'Protocols900'    protocols of row 1 (default {'A900', 'B900', 'C900'})
%     'Protocols600'    protocols of row 2 (default {'A600', 'B600', 'C600'})
%     'Name'            file name of the figure (default 'fig2_transfer_curves'); the eta paper's Figure S1 uses
%                       all five 0.9 mm protocols and 'eta_si_transfer_curves'
%
%   Outputs (files in config.work)
%     figures/<Name>.{pdf,png}       the figure
%     results/<Name>_folds.txt       R1 of the UNI folds and DSR kinks of each protocol
%                                    (results/transfer_curves_folds.txt for the default name)
%
%   See also atr.model.signal, atr.model.contrasts, note.fig.style, note.data.tissue_ranges.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct      = note.config.setup()
    options.Protocols900 cell = {'A900', 'B900', 'C900'}
    options.Protocols600 cell = {'A600', 'B600', 'C600'}
    options.Name (1, :) char  = 'fig2_transfer_curves'
end
% --- settings: eta (config/analysis.json), R1 axis, the two rows (sessions), tissue ranges behind the curves ---
style         = note.fig.style();
eta           = note.config.analysis(config).eta;
R1            = (0.02:0.0005:2.0)';
xMax          = 2.0;
yLimits       = [-0.55 0.62];
% one row of the figure per session: {protocol names, session, resolution in the titles}
rows          = {
    options.Protocols900, 'ses-1', '0.9 mm'
    options.Protocols600, 'ses-2', '0.6 mm'};
contrastNames = {'UNI', 'DSR', 'ATR'};
titleColours  = {style.uni, style.dsr, style.atrLine};
tissueRanges  = note.data.tissue_ranges(config);
tissueNames   = {'CSF', 'GM', 'WM'};

% layout (normalised figure units), as the matplotlib original: gridspec left 0.065, right 0.99, top 0.955,
% bottom 0.16, wspace 0.22, hspace 0.80 on 17.56 x 12.9 cm
figWidth   = style.width.double;
figHeight  = 12.9;
axWidth    = (0.99 - 0.065) / (3 + 2 * 0.22);
axHeight   = (0.955 - 0.16) / (2 + 0.80);
axLeft     = 0.065 + (0:2) * axWidth * 1.22;
axBottom   = [0.955 - axHeight, 0.16];
ptPerUnitY = axHeight * figHeight / 2.54 * 72 / diff(yLimits);   % points per y data unit
ptPerUnitX = axWidth * figWidth / 2.54 * 72 / xMax;            % points per x data unit
simplify   = @(curve) simplified(R1, curve, ptPerUnitX, ptPerUnitY);   % 0.05 pt tolerance, keeps the PDF small

% one row per session: UNI, DSR and ATR against R1 for its three protocols
fig      = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 figWidth figHeight]);
logLines = {};
for iRow = 1:2
    % protocols of the row in the order given
    protocolNames = rows{iRow, 1};
    protocols     = note.config.protocols(config, 'Session', rows{iRow, 2});
    protocols     = protocols(ismember({protocols.name}, protocolNames));
    [~, order]    = ismember(protocolNames, {protocols.name});
    protocols     = protocols(order);
    ax            = gobjects(1, 3);
    for iColumn = 1:3
        ax(iColumn) = axes(fig, 'Units', 'normalized', 'Position', [axLeft(iColumn) axBottom(iRow) axWidth axHeight]);
        hold(ax(iColumn), 'on');
        % tissue ranges (10th-90th percentile) as shaded bands with their names
        for iTissue = 1:3
            tissueRange = tissueRanges.(tissueNames{iTissue});
            patch(ax(iColumn), tissueRange([1 2 2 1]), yLimits([1 1 2 2]), style.tissue.(tissueNames{iTissue}), ...
                'FaceAlpha', 0.45, 'EdgeColor', 'none');
            text(ax(iColumn), mean(tissueRange), 0.585, tissueNames{iTissue}, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'top', 'FontSize', style.fontSize.small, 'Color', [0.35 0.35 0.35], ...
                'Interpreter', style.interpreter);
        end
        % light grid and the zero line
        for yGrid = [-0.5 -0.25 0.25 0.5]
            plot(ax(iColumn), [0 xMax], [yGrid yGrid], '-', 'Color', [0.9 0.9 0.9], 'LineWidth', 0.4);
        end
        plot(ax(iColumn), [0 xMax], [0 0], '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5);
    end

    % model curves at B1+ = 0.9 and 1.1 (dotted) and 1.0 (solid), with the folds and kinks marked
    turnPoints = {zeros(0, 2), zeros(0, 2)};                     % [R1, protocol index] for UNI and DSR
    for iProtocol = 1:numel(protocols)
        protocol = protocols(iProtocol);
        colour   = note.fig.hex_to_rgb(protocol.colour);
        sequence = struct('TR', protocol.TR_s, 'TI', protocol.TI_ms(:)' / 1e3, 'FA', protocol.FA_deg(:)', ...
            'ES', protocol.ES_ms / 1e3, 'nPart', protocol.nPart);
        for B1 = [0.9 1.1 1.0]
            signals = atr.model.signal(sequence, R1, 'B1', B1, 'Eta', eta);
            % the three contrasts of the curve
            [uni, dsr, atrValue] = atr.model.contrasts(signals(:, 1), signals(:, 2));
            curves               = {uni, dsr, atrValue};
            for iColumn = 1:3
                contrastCurve = curves{iColumn};
                if iColumn == 3
                    % break the line at the ATR wrap (jump of 1 between neighbours)
                    contrastCurve([false; abs(diff(contrastCurve)) > 0.5]) = NaN;
                end
                if B1 == 1.0
                    % B1+ = 1: solid line with the folds (UNI) or kinks (DSR) as open circles
                    [xSimplified, ySimplified] = simplify(contrastCurve);
                    plot(ax(iColumn), xSimplified, ySimplified, '-', 'Color', colour, 'LineWidth', 1.1);
                    if iColumn < 3
                        iTurning = note.util.turning_points(curves{iColumn});
                        plot(ax(iColumn), R1(iTurning), curves{iColumn}(iTurning), 'o', 'MarkerSize', 3.6, ...
                            'MarkerFaceColor', 'w', ...
                            'MarkerEdgeColor', colour, ...
                            'LineWidth', 1.0);
                        turnPoints{iColumn} = [turnPoints{iColumn}; R1(iTurning), ...
                            repmat(iProtocol, numel(iTurning), 1)];
                    end
                else
                    [xSimplified, ySimplified] = simplify(contrastCurve);
                    plot(ax(iColumn), xSimplified, ySimplified, ':', 'Color', colour, 'LineWidth', 0.6);
                end
            end
        end
        % log of the fold and kink positions at B1+ = 1 (results/transfer_curves_folds.txt)
        signals    = atr.model.signal(sequence, R1, 'Eta', eta);
        [uni, dsr] = atr.model.contrasts(signals(:, 1), signals(:, 2));
        logLines{end + 1} = sprintf('%s: UNI folds %s, DSR kinks %s', protocol.name, ...
            mat2str(round(R1(note.util.turning_points(uni))', 3)), ...
            mat2str(round(R1(note.util.turning_points(dsr))', 3))); %#ok<AGROW>
    end

    for iColumn = 1:3
        axPanel = ax(iColumn);
        % axes style; in the UNI and DSR panels the x ticks mark the folds and kinks
        set(axPanel, 'XLim', [0 xMax], 'YLim', yLimits, 'YTick', -0.5:0.25:0.5, 'Box', 'off', 'Layer', 'top', ...
            'LineWidth', style.axesLineWidth, 'TickDir', 'out', 'TickLength', [0.012 0.012], ...
            'FontSize', style.fontSize.tick, 'TickLabelInterpreter', style.interpreter, 'XColor', 'k', 'YColor', 'k');
        axPanel.YTickLabel = arrayfun(@(tick) sprintf('$%.2f$', tick), -0.5:0.25:0.5, 'UniformOutput', false);
        % top and right spines without mirrored ticks (as matplotlib)
        note.fig.draw_frame(axPanel, 'LineWidth', style.axesLineWidth);
        title(axPanel, sprintf('%s, %s', contrastNames{iColumn}, rows{iRow, 3}), 'FontSize', 8, ...
            'Color', titleColours{iColumn}, 'Interpreter', style.interpreter, 'FontWeight', 'normal');
        if iColumn < 3
            draw_turning_ticks(axPanel, turnPoints{iColumn}, protocols, yLimits, ptPerUnitY, style);
            suffix = {'\ \ (ticks: UNI folds)', '\ \ (ticks: DSR kinks)'};
            xlabel(axPanel, ['$R_1$ [s$^{-1}$]' suffix{iColumn}], 'FontSize', style.fontSize.base, ...
                'Interpreter', style.interpreter, 'Units', 'normalized', 'Position', [0.5 -0.235 0], ...
                'VerticalAlignment', 'top');
        else
            axPanel.XTick      = 0:0.5:xMax;
            axPanel.XTickLabel = arrayfun(@(tick) sprintf('$%.1f$', tick), 0:0.5:xMax, 'UniformOutput', false);
            xlabel(axPanel, '$R_1$ [s$^{-1}$]', 'FontSize', style.fontSize.base, 'Interpreter', style.interpreter);
        end
    end
    ylabel(ax(1), 'contrast value', 'FontSize', style.fontSize.base, 'Interpreter', style.interpreter);

    % legend below the row (under the x labels); the entries are invisible NaN lines in ax(3): one line per
    % protocol, the dotted B1+ curves and the fold/kink marker
    nProtocols  = numel(protocols);
    lineHandles = gobjects(1, nProtocols + 2);
    for iProtocol = 1:nProtocols
        lineHandles(iProtocol) = plot(ax(3), NaN, NaN, '-', ...
            'Color', note.fig.hex_to_rgb(protocols(iProtocol).colour), 'LineWidth', 1.1);
    end
    lineHandles(nProtocols + 1) = plot(ax(3), NaN, NaN, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.7);
    lineHandles(nProtocols + 2) = plot(ax(3), NaN, NaN, 'o', 'MarkerSize', 3.6, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', [0.3 0.3 0.3], 'LineWidth', 1.0);
    % protocol names with a subscript resolution, e.g. A$_{900}$
    labels = [cellfun(@(protocolName) sprintf('%s$_{%s}$', protocolName(1), protocolName(2:end)), protocolNames, ...
        'UniformOutput', false), {'$B_1^+$ = 0.9, 1.1', 'UNI fold / DSR kink'}];
    legendHandle = legend(ax(3), lineHandles, labels, 'Orientation', 'horizontal', 'Box', 'off', ...
        'Interpreter', style.interpreter, 'FontSize', style.fontSize.base, 'AutoUpdate', 'off');
    legendHandle.ItemTokenSize = [18 10];
    legendHandle.Units         = 'normalized';
    % centred, its top 0.104 below the axes
    legendTop                  = axBottom(iRow) - 0.104;
    legendHandle.Position(1:2) = [0.5 - legendHandle.Position(3) / 2, legendTop - legendHandle.Position(4)];
end

% --- outputs: the fold/kink log and the figure ---
outputFolder = fullfile(config.work, 'results');
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
foldFile = 'transfer_curves_folds.txt';
if ~strcmp(options.Name, 'fig2_transfer_curves')
    foldFile = [options.Name '_folds.txt'];
end
writelines(string(logLines(:)), fullfile(outputFolder, foldFile));
note.fig.save_figure(fig, fullfile(config.work, 'figures', options.Name));
close(fig);
end

% --- local functions ---

function draw_turning_ticks(ax, turnPoints, protocols, yLimits, ptPerUnitY, style)
% Ticks at the folds/kinks in the protocol colour, with rotated value labels pushed apart.
% no regular ticks; ticks in the protocol colour at the sorted positions
ax.XTick   = [];
[~, order] = sort(turnPoints(:, 1));
turnPoints = turnPoints(order, :);
tickLength = 3.5 / ptPerUnitY;                                 % 3.5 pt in y data units
for iPoint = 1:size(turnPoints, 1)
    colour = note.fig.hex_to_rgb(protocols(turnPoints(iPoint, 2)).colour);
    plot(ax, turnPoints(iPoint, 1) * [1 1], yLimits(1) - [0 tickLength], '-', 'Color', colour, 'LineWidth', 0.8, ...
        'Clipping', 'off');
end
% value labels below the ticks, pushed apart where they would overlap
labelX = spread_labels(turnPoints(:, 1), 0.085);
labelY = yLimits(1) - 0.04 * diff(yLimits) * 1.0 - tickLength * 0.2;
for iPoint = 1:size(turnPoints, 1)
    colour = note.fig.hex_to_rgb(protocols(turnPoints(iPoint, 2)).colour);
    text(ax, labelX(iPoint), labelY, sprintf('$%.2f$', turnPoints(iPoint, 1)), 'Rotation', 90, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'FontSize', 6.2, 'Color', colour, ...
        'Interpreter', style.interpreter, 'Clipping', 'off');
end
end

function position = spread_labels(x, minSeparation)
% Label positions: pushed apart to at least minSeparation, centred on the originals (x sorted ascending).
position = x(:);
% push neighbouring labels apart until none is closer than minSeparation
for iteration = 1:50
    moved = false;
    for iLabel = 1:numel(position) - 1
        if position(iLabel + 1) - position(iLabel) < minSeparation
            % too close: move both symmetrically about their centre
            centre               = 0.5 * (position(iLabel) + position(iLabel + 1));
            position(iLabel)     = centre - minSeparation / 2;
            position(iLabel + 1) = centre + minSeparation / 2;
            moved                = true;
        end
    end
    if ~moved
        break
    end
end
end

function [x, y] = simplified(R1, y, ptPerUnitX, ptPerUnitY)
% Curve with the points needed for a deviation below 0.05 pt on the page (note.fig.simplify_line).
% simplify in points on the page, then convert back to data units
[x, y] = note.fig.simplify_line(R1 * ptPerUnitX, y * ptPerUnitY, 0.05);
x      = x / ptPerUnitX;
y      = y / ptPerUnitY;
end
