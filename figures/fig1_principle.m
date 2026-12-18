function fig1_principle(config)
%FIG1_PRINCIPLE ATR paper, Figure 1: principle of the arctan-ratio contrast.
%   fig1_principle(config)
%
%   Draws, for protocol B900 (B1+ = 1, eta of config/analysis.json):
%     (a) the signal pair (S2, S1) x 100 as R1 runs from 0.02 to 5 s^-1 (banded batlow, as Figure 4), with the
%         UNI fold rays (S1 = +-S2), the DSR kink lines (S1 = 0, S2 = 0), the antipodal path and typical CSF, GM
%         and WM (T1 2.8, 1.35 and 0.85 s at 3 T);
%     (b) UNI, DSR and ATR as functions of theta = arg(S2 + i S1);
%     (c) the curve in the (UNI, DSR) plane and the weighted nearest-neighbour search of the 2D-LUTs: a pair moved
%         0.08 inside the UNI fold (DSR kink) is assigned the nearest point of each branch with the UNI-weighted
%         (DSR-weighted) metric, weights 100:1 (1:100) on (UNI, DSR) as in the look-ups.
%   All positions and R1 values come from the model.
%
%   Inputs
%     config    struct from note.config.setup (default: note.config.setup())
%
%   Outputs (files in config.work)
%     figures/fig1_principle.{pdf,png}   the figure
%     results/fig1_numbers.json          the R1 values of panel (c), for the caption
%     tex/keys_fig1.tex                  the caption keys
%
%   See also atr.model.signal, atr.model.contrasts, note.fig.banded_batlow.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note.config.setup()
end
% --- settings: protocol B900 at the eta of config/analysis.json, the metric weights of panel (c), fonts ---
style    = note.fig.style();
eta      = note.config.analysis(config).eta;
offset   = 0.08;                                          % distance of the noisy pair from the corner (exaggerated)
weights  = {[100 1], [1 100]};                           % UNI-weighted and DSR-weighted metrics
tissueR1 = 1 ./ [2.8 1.35 0.85];                        % CSF, GM, WM (T1 at 3 T, MP2RAGE simulator)
vMax     = 1.8;
fontSize = struct('title', 9, 'label', 8, 'tick', 7, 'note', 7);
dsrDark  = 0.7 * style.dsr;                                 % text in the DSR colour (cDSR!70!black)

% ---- model ---------------------------------------------------------------------------------------------------
% model curve of B900: INV1/INV2 signal, UNI and DSR contrasts over a fine R1 grid
protocols      = note.config.protocols(config, 'Session', 'ses-1');
protocols      = protocols(strcmp({protocols.name}, 'B900'));
protocolColour = note.fig.hex_to_rgb(protocols.colour);
R1             = (0.02:0.0001:5)';
sequence       = struct('TR', protocols.TR_s, 'TI', protocols.TI_ms(:)' / 1e3, 'FA', protocols.FA_deg(:)', ...
    'ES', protocols.ES_ms / 1e3, 'nPart', protocols.nPart);
signal         = @(R1Value) atr.model.signal(sequence, R1Value, 'Eta', eta);   % columns S1 (INV1), S2 (INV2)
signals        = signal(R1);
[uni, dsr]     = atr.model.contrasts(signals(:, 1), signals(:, 2));
% plot coordinates of panel (a): S2 x 100 to the right, S1 x 100 upwards
x              = 100 * signals(:, 2);
y              = 100 * signals(:, 1);
% UNI fold, the DSR kink at S1 = 0 and the ATR wrap at S2 = 0
fold     = note.util.turning_points(uni);
kinks    = note.util.turning_points(dsr);
kinkZero = kinks(abs(signals(kinks, 1)) < abs(signals(kinks, 2)));   % kink at S1 = 0
wrap     = find(diff(sign(signals(:, 2))) ~= 0, 1);               % S2 = 0 (DSR kink and ATR wrap)
% signal of typical CSF, GM and WM
tissue = 100 * signal(tissueR1(:));                         % [S1 S2] x 100, one row per tissue

% panel (c): weighted nearest neighbour on each branch of the corner; the corners are the UNI fold (for the
% UNI-weighted metric) and the DSR kink (DSR-weighted), each in (UNI, DSR), and the noisy pair is moved off the
% corner by offset along the weighted axis
corners  = {[uni(fold(1)), dsr(fold(1))], [uni(kinkZero), dsr(kinkZero)]};
splitR1  = [R1(fold(1)), R1(kinkZero)];
pairs    = {corners{1} + [offset 0], corners{2} + [0 offset]};
assigned = cell(1, 2);
% for each metric: the nearest model point on either branch of the corner to the moved pair
for iMetric = 1:2
    scale = weights{iMetric} / norm(weights{iMetric});
    for iBranch = 1:2
        % scaled squared distance in (UNI, DSR), minimised on one branch (below or above the corner's R1)
        onBranch      = find((iBranch == 1 & R1 < splitR1(iMetric)) | (iBranch == 2 & R1 > splitR1(iMetric)));
        [~, iNearest] = min(sum(([uni(onBranch), dsr(onBranch)] - pairs{iMetric}) .^ 2 .* scale .^ 2, 2));
        assigned{iMetric}(iBranch) = onBranch(iNearest);
    end
end
% numbers quoted in the text and caption (fig1/... keys)
numbers = struct('protocol', 'B900', 'eta', eta, 'foldR1', R1(fold(1)), 'kinkR1', R1(kinkZero), ...
    'wrapR1', R1(wrap), 'offset', offset, 'uniWeightedR1', R1(assigned{1})', 'dsrWeightedR1', R1(assigned{2})');

% ---- layout (cm), as the TikZ original: (a) over (b), both 6.6 x 2.66 cm; (c) 6.871 cm square ---------------
figWidth     = style.width.double;
figHeight    = 8.59;
left         = 1.30;
top          = 0.74;
panelAWidth  = 6.6;
panelAHeight = panelAWidth * 5.2406 / 13;
gapPanelAB   = 1.55;
panelCWidth  = 2 * panelAHeight + gapPanelAB;
leftC        = left + panelAWidth + 2.68;
% panel positions: cm from the lower left corner -> normalised figure units
normalisedPosition = @(x0, y0, width, height) [x0 / figWidth, y0 / figHeight, width / figWidth, height / figHeight];
positionA          = normalisedPosition(left, figHeight - top - panelAHeight, panelAWidth, panelAHeight);
positionB          = normalisedPosition(left, figHeight - top - 2 * panelAHeight - gapPanelAB, panelAWidth, ...
    panelAHeight);
positionC          = normalisedPosition(leftC, figHeight - top - panelCWidth, panelCWidth, panelCWidth);
positionBar        = normalisedPosition(left + panelAWidth + 0.30, figHeight - top - panelAHeight, 0.25, ...
    panelAHeight);

fig              = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 figWidth figHeight]);
[colours, edges] = note.fig.banded_batlow(vMax);
ptPerUnitA       = panelAWidth / 2.54 * 72 / 13;                              % points per data unit in (a)
ptPerUnitC       = panelCWidth / 2.54 * 72 / 1.12;                            % points per data unit in (c)

% ---- (a) signal pair -----------------------------------------------------------------------------------------
axPanelA = axes(fig, 'Units', 'normalized', 'Position', positionA);
hold(axPanelA, 'on');
xLimits = [-3.5 9.5];
yLimits = [-2.5 2.7406];
% dotted axes (S1 = 0, S2 = 0: DSR kinks) and dashed diagonals (|S1| = |S2|: UNI folds)
plot(axPanelA, xLimits, [0 0], ':', 'Color', style.dsr, 'LineWidth', 0.8);
plot(axPanelA, [0 0], [-3.5 5], ':', 'Color', style.dsr, 'LineWidth', 0.8);
plot(axPanelA, [-3.5 5], [-3.5 5], '--', 'Color', style.uni, 'LineWidth', 0.4);
plot(axPanelA, [-3.5 3.5], [3.5 -3.5], '--', 'Color', style.uni, 'LineWidth', 0.4);
% labels of the lines
noteText = {'FontSize', fontSize.note, 'Interpreter', 'latex'};
text(axPanelA, 1.75, 1.75, 'UNI fold', 'Color', style.uni, 'Rotation', 45, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', noteText{:});
text(axPanelA, -1.65, 1.65, 'UNI fold', 'Color', style.uni, 'Rotation', -45, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', noteText{:});
text(axPanelA, -3.45, 0.05, 'DSR kink', 'Color', dsrDark, 'VerticalAlignment', 'bottom', noteText{:});
text(axPanelA, -0.13, -2.45, {'DSR kink,', 'ATR wrap'}, 'Color', dsrDark, 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom', noteText{:});
plot(axPanelA, -x, -y, '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);                    % antipodal path
% signal curve coloured by R1, the GM angle theta and the tissue points
draw_curve(axPanelA, x, y, R1, colours, edges, 2);
plot(axPanelA, [0 tissue(2, 2)], [0 tissue(2, 1)], 'k-', 'LineWidth', 0.4);
thetaGM = atan2(tissue(2, 1), tissue(2, 2));
arc     = linspace(0, thetaGM, 60);
plot(axPanelA, 2.2 * cos(arc), 2.2 * sin(arc), 'k-', 'LineWidth', 0.4);
arrow_head(axPanelA, 2.2 * [cos(thetaGM) sin(thetaGM)], [sin(thetaGM) -cos(thetaGM)], 3 / ptPerUnitA, ...
    2.2 / ptPerUnitA, [0 0 0]);
text(axPanelA, 2.75, -0.42, '$\theta$', 'FontSize', fontSize.title, 'Interpreter', 'latex', ...
    'HorizontalAlignment', 'center');
plot(axPanelA, tissue(:, 2), tissue(:, 1), 'o', 'MarkerSize', 3.2, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
% open rings: fold, kink and wrap; then the tissue labels
ring = {'o', 'MarkerSize', 4.2, 'MarkerFaceColor', 'w', 'LineWidth', 1.1};
plot(axPanelA, x(fold(1)), y(fold(1)), ring{:}, 'MarkerEdgeColor', style.uni);
plot(axPanelA, x(kinkZero), y(kinkZero), ring{:}, 'MarkerEdgeColor', style.dsr);
plot(axPanelA, x(wrap), y(wrap), ring{:}, 'MarkerEdgeColor', 'k');
text(axPanelA, tissue(1, 2) - 0.11, tissue(1, 1) - 0.07, 'CSF', 'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'top', noteText{:});
text(axPanelA, tissue(2, 2), tissue(2, 1) - 0.06, 'GM', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'top', noteText{:});
text(axPanelA, tissue(3, 2), tissue(3, 1) - 0.005, 'WM', 'VerticalAlignment', 'top', noteText{:});
text(axPanelA, x(wrap) - 0.12, y(wrap), 'wrap', 'HorizontalAlignment', 'right', noteText{:});
style_axes(axPanelA, xLimits, yLimits, -2:2:8, -2:2:2, fontSize, style);
% axes, labels and the R1 colour bar
xlabel(axPanelA, '$S_2 \times 100$ [a.u.]', 'FontSize', fontSize.label, 'Interpreter', 'latex');
ylabel(axPanelA, '$S_1 \times 100$ [a.u.]', 'FontSize', fontSize.label, 'Interpreter', 'latex');
coloured_title(axPanelA, '\textbf{(a)}\ signal pair, ', sprintf('\\textbf{%s}$_{\\mathbf{%s}}$', protocols.name(1), ...
    protocols.name(2:end)), protocolColour, fontSize.title);
colour_bar(fig, positionBar, colours, vMax, fontSize);

% ---- (b) contrasts versus theta ------------------------------------------------------------------------------
axPanelB = axes(fig, 'Units', 'normalized', 'Position', positionB);
hold(axPanelB, 'on');
atrAxis = linspace(-0.5, 0.5, 601);
grid_lines(axPanelB, [-0.5 0.5], [-0.55 0.55], -0.5:0.25:0.5, -0.5:0.25:0.5);
% the three contrasts as functions of the angle theta (the ATR axis is theta / pi)
plot(axPanelB, atrAxis, 0.5 * sin(2 * pi * atrAxis), '-', 'Color', style.uni, 'LineWidth', 0.8);
plot(axPanelB, atrAxis, 0.5 * tan(pi * abs(atrAxis) - pi / 4), '--', 'Color', style.dsr, 'LineWidth', 0.8);
plot(axPanelB, atrAxis, atrAxis, '-', 'Color', style.atrLine, 'LineWidth', 0.8);
% formulas of the curves
boxed = [{'BackgroundColor', 'w', 'Margin', 1}, noteText];
text(axPanelB, 0.12, -0.29, 'UNI $= {\scriptstyle\frac{1}{2}}\sin 2\theta$', 'Color', style.uni, boxed{:});
text(axPanelB, -0.43, 0.455, 'DSR $= {\scriptstyle\frac{1}{2}}\tan(|\theta| - \pi/4)$', 'Color', dsrDark, boxed{:});
text(axPanelB, 0.12, -0.44, 'ATR $= \theta/\pi$', 'Color', style.atrLine, boxed{:});
style_axes(axPanelB, [-0.5 0.5], [-0.55 0.55], -0.5:0.25:0.5, -0.5:0.25:0.5, fontSize, style);
xlabel(axPanelB, '$\theta/\pi = \mathrm{ATR}$', 'FontSize', fontSize.label, 'Interpreter', 'latex');
ylabel(axPanelB, 'contrast value', 'FontSize', fontSize.label, 'Interpreter', 'latex');
title(axPanelB, '\textbf{(b)}\ contrasts versus $\theta$', 'FontSize', fontSize.title, 'Interpreter', 'latex', ...
    'FontWeight', 'normal');

% ---- (c) 2D-LUT on (UNI, DSR) ----------------------------------------------------------------------------------
axPanelC = axes(fig, 'Units', 'normalized', 'Position', positionC);
hold(axPanelC, 'on');
limits = [-0.56 0.56];
grid_lines(axPanelC, limits, limits, -0.5:0.25:0.5, -0.5:0.25:0.5);
% outline of all (UNI, DSR) pairs that real signals can reach, and the model curve
theta = linspace(-pi / 2, pi / 2, 721);                 % all pairs reachable by real signals
plot(axPanelC, 0.5 * sin(2 * theta), 0.5 * tan(abs(theta) - pi / 4), '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);
draw_curve(axPanelC, uni, dsr, R1, colours, edges, 2);
metricColour = {style.uni, style.dsr};
headerColour = {style.uni, 0.8 * style.dsr};
% for each metric: the moved pair, guide line, arrows to the two candidates and their R1 values
for iMetric = 1:2
    colour = metricColour{iMetric};
    pair   = pairs{iMetric};
    ends   = [uni(assigned{iMetric}), dsr(assigned{iMetric})];
    % UNI-weighted: vertical (DSR changes); DSR-weighted: horizontal
    along           = 3 - iMetric;
    guide           = [pair; pair];
    guideHalf       = [0.20 0.15];
    guide(:, along) = pair(along) + [-1; 1] * guideHalf(iMetric);
    plot(axPanelC, guide(:, 1), guide(:, 2), '--', 'Color', colour, 'LineWidth', 0.4);
    % arrow from the pair to the candidate on each branch
    for iBranch = 1:2
        tip       = ends(iBranch, :);
        direction = tip - pair;
        direction = direction / norm(direction);
        tip       = tip - 0.010 * direction;                  % arrow stops just short of the square
        plot(axPanelC, [pair(1) tip(1)], [pair(2) tip(2)], '-', 'Color', colour, 'LineWidth', 1.2);
        arrow_head(axPanelC, tip, direction, 5 / ptPerUnitC, 3.6 / ptPerUnitC, colour);
        plot(axPanelC, ends(iBranch, 1), ends(iBranch, 2), 's', 'MarkerSize', 4.5, ...
            'MarkerFaceColor', 0.2 * colour + 0.8, 'MarkerEdgeColor', colour, 'LineWidth', 0.9);
    end
    plot(axPanelC, pair(1), pair(2), 'o', 'MarkerSize', 4.4, 'MarkerFaceColor', colour, 'MarkerEdgeColor', colour);
    plot(axPanelC, corners{iMetric}(1), corners{iMetric}(2), ring{:}, 'MarkerEdgeColor', colour);
    % R1 labels and the explanatory text block of each metric (branchR1: R1 of the two candidates)
    branchR1 = R1(assigned{iMetric});
    cornerR1 = splitR1(iMetric);
    if iMetric == 1
        text(axPanelC, pair(1) + 0.008, pair(2) - 0.008, sprintf('%.2f', cornerR1), 'VerticalAlignment', 'top', ...
            noteText{:});
        for iBranch = 1:2
            text(axPanelC, ends(iBranch, 1) + 0.015, ends(iBranch, 2), sprintf('%.2f', branchR1(iBranch)), ...
                noteText{:});
        end
        anchor    = [-0.30 0.055];
        alignment = {'HorizontalAlignment', 'left'};
        body      = {'pair ($\bullet$) moved along', sprintf('constant UNI: $R_1$ %.2f', branchR1(1)), ...
            sprintf('or %.2f, never %.2f', branchR1(2), cornerR1)};
        header    = '\textbf{UNI-weighted (100:1)}';
    else
        text(axPanelC, pair(1), pair(2) - 0.012, sprintf('%.2f', cornerR1), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', noteText{:});
        text(axPanelC, ends(1, 1) - 0.009, ends(1, 2) - 0.008, sprintf('%.2f', branchR1(1)), ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', noteText{:});
        text(axPanelC, ends(2, 1) + 0.009, ends(2, 2) - 0.008, sprintf('%.2f', branchR1(2)), ...
            'VerticalAlignment', 'top', noteText{:});
        anchor    = [0.03 -0.335];
        alignment = {'HorizontalAlignment', 'center'};
        body      = {'pair ($\bullet$) moved along', sprintf('constant DSR: $R_1$ %.2f', branchR1(1)), ...
            sprintf('or %.2f, never %.2f', branchR1(2), cornerR1)};
        header    = '\textbf{DSR-weighted (1:100)}';
    end
    % header in the metric colour above a black body (the LaTeX interpreter has no \color)
    lineHeight = 1.25 * fontSize.note / ptPerUnitC;
    if iMetric == 1
        yTop = anchor(2) + 2 * lineHeight;                   % block centred vertically on the anchor (TikZ anchor west)
    else
        yTop = anchor(2) + 4 * lineHeight;                   % block above the anchor (anchor south)
    end
    text(axPanelC, anchor(1), yTop, header, 'Color', headerColour{iMetric}, 'VerticalAlignment', 'top', ...
        alignment{:}, noteText{:});
    text(axPanelC, anchor(1), yTop - lineHeight, body, 'VerticalAlignment', 'top', alignment{:}, noteText{:});
end
% axes of (c) with equal aspect
style_axes(axPanelC, limits, limits, -0.5:0.25:0.5, -0.5:0.25:0.5, fontSize, style);
axPanelC.DataAspectRatio = [1 1 1];
xlabel(axPanelC, 'UNI', 'FontSize', fontSize.label, 'Interpreter', 'latex');
ylabel(axPanelC, 'DSR', 'FontSize', fontSize.label, 'Interpreter', 'latex');
title(axPanelC, '\textbf{(c)}\ 2D-LUT on (UNI, DSR)', 'FontSize', fontSize.title, 'Interpreter', 'latex', ...
    'FontWeight', 'normal');
% legend in the free upper right corner
legendX      = limits(2) - 2.0 / 2.54 * 72 / ptPerUnitC;
legendLabels = {'UNI fold', 'DSR kink'};
for iLegend = 1:2
    yLegend = limits(2) - (0.35 + 0.40 * (iLegend - 1)) / 2.54 * 72 / ptPerUnitC;
    plot(axPanelC, legendX, yLegend, ring{:}, 'MarkerEdgeColor', metricColour{iLegend});
    text(axPanelC, legendX + 6 / ptPerUnitC, yLegend, legendLabels{iLegend}, noteText{:});
end

% --- outputs: the numbers (JSON and keys) and the figure ---
resultsFolder = fullfile(config.work, 'results');
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end
writelines(jsonencode(numbers, 'PrettyPrint', true), fullfile(resultsFolder, 'fig1_numbers.json'));
keys = {
    'fig1/fold',    note.tex.num(numbers.foldR1, 2)
    'fig1/kink',    note.tex.num(numbers.kinkR1, 2)
    'fig1/wrap',    note.tex.num(numbers.wrapR1, 2)
    'fig1/offset',  sprintf('%g', offset)
    'fig1/uniw/lo', note.tex.num(numbers.uniWeightedR1(1), 2)
    'fig1/uniw/hi', note.tex.num(numbers.uniWeightedR1(2), 2)
    'fig1/dsrw/lo', note.tex.num(numbers.dsrWeightedR1(1), 2)
    'fig1/dsrw/hi', note.tex.num(numbers.dsrWeightedR1(2), 2)
    'fig1/R1max',   sprintf('%g', R1(end))
    'fig1/R1min',   sprintf('%g', R1(1))};
note.tex.write_keys(fullfile(config.work, 'tex', 'keys_fig1.tex'), keys, 'fig1_principle');
note.fig.save_figure(fig, fullfile(config.work, 'figures', 'fig1_principle'));
close(fig);
end

% --- local functions ---

function draw_curve(ax, x, y, R1, colours, edges, lineWidth)
% Curve coloured by R1 on the banded batlow scale (one colour per segment, 0.001 s^-1 steps).
% every 10th point; a patch with 'flat' edge colour colours each segment
drawn       = 1:10:numel(x);
rgb         = note.fig.banded_colour(R1(drawn), colours, edges);
colourTable = note.fig.batlow();
% >= vMax: the top colour of batlow, without a stripe
rgb(R1(drawn) >= edges(end), :) = repmat(colourTable(end, :), nnz(R1(drawn) >= edges(end)), 1);
patch(ax, 'XData', [x(drawn); NaN], 'YData', [y(drawn); NaN], 'FaceColor', 'none', 'EdgeColor', 'flat', ...
    'FaceVertexCData', [rgb; 0 0 0], 'LineWidth', lineWidth, 'LineJoin', 'round');
end

function arrow_head(ax, tip, direction, arrowLength, width, colour)
% Filled triangular arrow head at tip, pointing along direction (data units; axes with equal aspect).
% unit direction and its normal; triangle of length arrowLength and width width
unitDirection = direction(:)' / norm(direction);
normal        = [-unitDirection(2) unitDirection(1)];
base          = tip - arrowLength * unitDirection;
corners       = [tip; base + width / 2 * normal; base - width / 2 * normal];
patch(ax, corners(:, 1), corners(:, 2), colour, 'EdgeColor', 'none');
end

function grid_lines(ax, xLimits, yLimits, xTicks, yTicks)
% Light major grid (drawn as lines, so it stays under the data).
for xTick = xTicks
    plot(ax, [xTick xTick], yLimits, '-', 'Color', [0.87 0.87 0.87], 'LineWidth', 0.4);
end
for yTick = yTicks
    plot(ax, xLimits, [yTick yTick], '-', 'Color', [0.87 0.87 0.87], 'LineWidth', 0.4);
end
end

function style_axes(ax, xLimits, yLimits, xTicks, yTicks, fontSize, style)
% Full frame, ticks inside on all four sides (pgfplots default).
set(ax, 'XLim', xLimits, 'YLim', yLimits, 'XTick', xTicks, 'YTick', yTicks, 'Box', 'on', 'Layer', 'top', ...
    'TickDir', 'in', 'TickLength', [0.012 0.012], 'LineWidth', style.axesLineWidth, 'FontSize', fontSize.tick, ...
    'TickLabelInterpreter', 'latex', 'XColor', 'k', 'YColor', 'k');
ax.XTickLabel = arrayfun(@(tick) sprintf('$%g$', tick), xTicks, 'UniformOutput', false);
ax.YTickLabel = arrayfun(@(tick) sprintf('$%g$', tick), yTicks, 'UniformOutput', false);
end

function coloured_title(ax, plainPart, colouredPart, colour, fontSize)
% Centred title of two parts, the second in a colour.
% measure both parts, then place them side by side, centred
plainHandle = text(ax, 0, 0, plainPart, 'Units', 'normalized', 'FontSize', fontSize, 'Interpreter', 'latex', ...
    'VerticalAlignment', 'bottom');
colouredHandle = text(ax, 0, 0, colouredPart, 'Units', 'normalized', 'FontSize', fontSize, 'Interpreter', 'latex', ...
    'VerticalAlignment', 'bottom', 'Color', colour);
plainWidth    = plainHandle.Extent(3);
colouredWidth = colouredHandle.Extent(3);
yTitle        = 1.035;                                        % normalised, just above the axes

plainHandle.Position    = [0.5 - (plainWidth + colouredWidth) / 2, yTitle, 0];
colouredHandle.Position = [0.5 - (plainWidth + colouredWidth) / 2 + plainWidth, yTitle, 0];
end

function colour_bar(fig, position, colours, vMax, fontSize)
% Vertical colour bar of the banded batlow scale, title above, last label >= vMax.
axBar = axes(fig, 'Units', 'normalized', 'Position', position);
hold(axBar, 'on');
% colour scale with ticks every 0.3 s^-1; the last label reads >= vMax
note.fig.colour_strip(axBar, colours, linspace(0, vMax, size(colours, 1) + 1)', 'Orientation', 'vertical');
ticks       = 0:0.3:vMax;
labels      = arrayfun(@(tick) sprintf('$%g$', tick), ticks, 'UniformOutput', false);
labels{end} = sprintf('$\\geq$%.1f', vMax);
set(axBar, 'YDir', 'normal', 'XLim', [0 1], 'YLim', [0 vMax], 'XTick', [], 'YTick', ticks, 'YTickLabel', labels, ...
    'YAxisLocation', 'right', 'TickDir', 'in', 'TickLength', [0.06 0.06], 'LineWidth', 0.5, ...
    'FontSize', fontSize.tick, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top');
text(axBar, 0.5, 1.04, '$R_1$ [s$^{-1}$]', 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', fontSize.tick, 'Interpreter', 'latex');
end
