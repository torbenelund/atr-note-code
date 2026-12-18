function fig4_lookup_failures(config, options)
%FIG4_LOOKUP_FAILURES ATR paper, Figure 4: where and how the look-ups fail.
%   fig4_lookup_failures(config)
%   fig4_lookup_failures(config, 'ParameterFile', parameterFile)
%
%   Draws, for one protocol and subject:
%     top row  the signal pairs (S2, S1) of all brain voxels in the plane of Figure 1a, coloured by the R1 of the
%              UNI 1D-LUT (left) and the ATR 1D-LUT (right), banded batlow, with the model curve (B1+ = 1, eta 0.96);
%     rows 1-4 one per look-up (UNI 1D, UNI-weighted 2D, DSR-weighted 2D, ATR 1D): an R1 map of a CSF/GM region,
%              the CSF-lower GM and the WM zoom of the signal plane, and an R1 map of a WM region.
%
%   From the complex images to (S2, S1): I_j = A exp(i phi) S_j + n_j with real S1, S2 and one common phase phi.
%   The maximum-likelihood phi for white Gaussian noise is arg(I1^2 + I2^2)/2; s_j = Re(exp(-i phi) I_j), with the
%   sign chosen so that s2 >= 0. The angle of (s2, s1) is then pi*ATR. Each voxel is divided by a smooth amplitude
%   field and a tissue proton density (PD): A_v = |s| / (PD |S_model(R1)|), smoothed by a normalised Gaussian
%   convolution (sigmaMm of the parameter file) in the brain mask, so the voxels scatter around the model curve. The
%   model for the normalisation is the corrected one (brain-median B1+, eta(R1) fitted to the eta map, ATR R1 with
%   Sa2RAGE B1+); the tissue PD is the mean of the fits on the other protocols of the session
%   (results/pd_fit_<session>.json).
%
%   Inputs
%     config          struct from note.config.setup (default: note.config.setup())
%
%   Options
%     'ParameterFile'  JSON file with subject, protocol, regions, marks and scale (default config/fig4_params.json)
%
%   Outputs (files in config.work)
%     figures/fig4_lookup_failures.{pdf,png}           the figure
%     results/fig4_numbers_<subject>_<protocol>.json   tissue medians, eta line, PD, key points and zoom windows
%     tex/keys_fig4.tex                                the keys of the text and caption
%
%   See also note.fig.banded_batlow, atr.model.signal, note.data.recon_files.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct              = note.config.setup()
    options.ParameterFile (1, :) char = fullfile(config.repoRoot, 'config', 'fig4_params.json')
end
parameterFile = options.ParameterFile;
% --- settings: subject, protocol, regions and scale from config/fig4_params.json; look-ups and colours ---
parameters         = jsondecode(fileread(parameterFile));
analysisParameters = note.config.analysis(config);
style              = note.fig.style();
% the four look-ups (desc of the derivatives) and their labels; rows of the figure in this order
lookups            = {'UNI1D', 'UNIw2D', 'DSRw2D', 'ATR1D'};
lookupLabels       = {'UNI 1D-LUT', 'UNI-weighted 2D-LUT', 'DSR-weighted 2D-LUT', 'ATR 1D-LUT'};
keyColour          = struct('UNIfold', style.uni, 'DSRkink', style.dsr, 'wrap', [0 0 0]);
zoomColours        = {note.fig.hex_to_rgb('#d62728'), note.fig.hex_to_rgb('#ff7f0e')};
[colours, edges]   = note.fig.banded_batlow(parameters.vMax);

% ---- protocol, model and look-up table -----------------------------------------------------------------------
protocols             = note.config.protocols(config, 'Session', parameters.session);
protocols             = protocols(strcmp({protocols.name}, parameters.protocol));
lookupTable           = note.data.lookup_table(config, parameters.subject, protocols);
lookupTableParameters = lookupTable.MP2RAGE;
R1Grid                = lookupTable.R1(:);
% model signal pair on the R1 grid of the look-up, for a given eta and B1+
sequence = struct('TR', lookupTableParameters.TR, 'TI', lookupTableParameters.TIs, ...
    'FA', lookupTableParameters.FlipDegrees, 'ES', lookupTableParameters.TRFLASH, ...
    'nPart', lookupTableParameters.NZslices);
model    = @(eta, B1) atr.model.signal(sequence, R1Grid, 'B1', B1, 'Eta', eta);
% curve 0: the model of the look-up table (B1+ = 1, eta 0.96)
Smodel   = model(lookupTable.invEff, lookupTable.B1);
% check: the model reproduces the UNI and DSR of the look-up table
uniModel   = atr.model.contrasts(Smodel(:, 1), Smodel(:, 2));
dsrModel   = (abs(Smodel(:, 1)) - abs(Smodel(:, 2))) ./ (2 * (abs(Smodel(:, 1)) + abs(Smodel(:, 2))));
modelError = max([abs(uniModel - lookupTable.UNI(:)); abs(dsrModel - lookupTable.DSR(:))]);
assert(modelError < 1e-6, 'note:fig4', 'The signal model does not reproduce the LUT (%.1e).', modelError);

% ---- data ------------------------------------------------------------------------------------------------------
read  = @(file) double(note.data.read(file));
recon = note.data.recon_files(config, parameters.subject, protocols);
% complex INV1 and INV2 of the series, tissue maps, the four R1 maps and the corrected ATR (B1+, eta(R1))
I1          = complex(read(recon.inv1Real), read(recon.inv1Imag));
I2          = complex(read(recon.inv2Real), read(recon.inv2Imag));
reconHeader = niftiinfo(recon.inv1Real);
voxelSize   = reconHeader.PixelDimensions(1:3);
tissue      = cell(1, 3);
for iTissue = 1:3
    tissue{iTissue} = read(note.data.tissue_file(config, parameters.subject, protocols, iTissue));
end
brain = (tissue{1} + tissue{2} + tissue{3}) > analysisParameters.brainThreshold;
R1    = struct();                                     % R1.<look-up>: the R1 map of each look-up
for iLookup = 1:4
    R1.(lookups{iLookup}) = read(note.data.derivative(config, parameters.subject, protocols, lookups{iLookup}));
end
R1Corrected = read(note.data.derivative(config, parameters.subject, protocols, 'ATR1DEtaR1'));
etaMap      = read(note.data.derivative(config, parameters.subject, protocols, 'ATR1DEtaR1', 'Suffix', 'eta'));
B1Map       = read(note.data.derivative(config, parameters.subject, protocols, 'B1inMP2RAGE', 'Suffix', 'TB1map'));

% curve 1, the corrected model: linear eta(R1) fitted to the eta map of model ME, at the brain-median B1+;
% fit on voxels with R1 and eta inside the fit range (eta not at its clip limits); eta clipped to [0.75, 1]
R1Brain     = R1Corrected(brain);
etaBrain    = etaMap(brain);
fitMask     = R1Brain > 0.2 & R1Brain < 2.0 & etaBrain > 0.751 & etaBrain < 0.999;
etaLine     = polyfit(R1Brain(fitMask), etaBrain(fitMask), 1);                  % [slope intercept]
etaFunction = @(R1Value) min(max(etaLine(2) + etaLine(1) * R1Value, 0.75), 1.00);
% curve of the corrected model at the brain-median B1+
B1Median = median(B1Map(brain & B1Map > 0));
S1Model  = model(etaFunction(R1Grid), B1Median);
clear R1Brain etaBrain etaMap B1Map

% remove the common phase of INV1 and INV2 (maximum likelihood: half the angle of I1^2 + I2^2), so both become
% real signed signals s1, s2
rotation = exp(-0.5i * angle(I1 .^ 2 + I2 .^ 2));
s1       = real(rotation .* I1);
s2       = real(rotation .* I2);
% sign convention: S2 >= 0 (the phase is defined only up to pi)
signFlip = 1 - 2 * (s2 < 0);
s1       = s1 .* signFlip;
s2       = s2 .* signFlip;
clear rotation signFlip I1 I2
magnitude = sqrt(s1 .^ 2 + s2 .^ 2);

% --- amplitude normalisation: measured = receive field x PD x model; the voxel signals are divided by a smooth
%     receive field and the PD, so that they land on the model curves ---
% PD map from the tissue fractions and the tissue PDs of the other protocols
pdTissue     = tissue_pd(config, parameters.subject, protocols);                  % [GM WM CSF]
pdMap        = ones(size(brain));
weightSum    = max(tissue{1} + tissue{2} + tissue{3}, 1e-6);
pdBrain      = (tissue{1} * pdTissue(1) + tissue{2} * pdTissue(2) + tissue{3} * pdTissue(3)) ./ weightSum;
pdMap(brain) = pdBrain(brain);
clear pdBrain weightSum
% model signal magnitude at each voxel's corrected R1 (the next grid point; clamped at both ends of the grid)
index                           = interp1(R1Grid, 1:numel(R1Grid), R1Corrected, 'next');
index(R1Corrected <= R1Grid(1)) = 1;
index(isnan(index))             = numel(R1Grid);
radiusModel           = vecnorm(S1Model, 2, 2);
amplitudeVoxel        = zeros(size(brain));
amplitudeVoxel(brain) = magnitude(brain) ./ (pdMap(brain) .* radiusModel(index(brain)));  % receive field x PD per voxel
sigmaVoxels           = parameters.sigmaMm ./ voxelSize;
% smooth receive field (normalised Gaussian smoothing in the brain), times PD = expected amplitude
amplitudeSmooth = note.util.gauss_smooth(amplitudeVoxel, sigmaVoxels) ...
    ./ max(note.util.gauss_smooth(double(brain), sigmaVoxels), 1e-6);
amplitude       = amplitudeSmooth .* pdMap;
clear amplitudeVoxel amplitudeSmooth index magnitude R1Corrected

% voxel signals scaled to the model units (x scale) and the R1 of each look-up per voxel
S2d     = s2(brain) ./ amplitude(brain) * parameters.scale;
S1d     = s1(brain) ./ amplitude(brain) * parameters.scale;
R1Voxel = struct();
for iLookup = 1:4
    R1Voxel.(lookups{iLookup}) = R1.(lookups{iLookup})(brain);
end
tissueVoxel = cellfun(@(probability) probability(brain) > analysisParameters.tissueThreshold, tissue, ...
    'UniformOutput', false);
clear s1 s2 amplitude

% ---- numbers of the Results ------------------------------------------------------------------------------------
numbers = struct('subject', parameters.subject, 'protocol', parameters.protocol, 'nBrainVoxels', numel(S2d), ...
    'etaIntercept', etaLine(2), 'etaSlope', etaLine(1), 'B1Median', B1Median, ...
    'pdTissue', struct('GM', pdTissue(1), 'WM', pdTissue(2), 'CSF', pdTissue(3)));
tissueNames = {'GM', 'WM', 'CSF'};
% tissue medians of every look-up and the share of voxels that differ from the ATR by more than r1DiffThreshold
for iTissue = 1:3
    inTissue = tissue{iTissue} > analysisParameters.tissueThreshold;
    for iLookup = 1:4
        numbers.median.(tissueNames{iTissue}).(lookups{iLookup}) = median(R1.(lookups{iLookup})(inTissue));
    end
    % the three look-ups other than ATR1D
    for iLookup = 1:3
        differenceR1 = abs(R1.(lookups{iLookup})(inTissue) - R1.ATR1D(inTissue));
        numbers.fracDiffGt005.(tissueNames{iTissue}).(lookups{iLookup}) = 100 ...
            * mean(differenceR1 > analysisParameters.r1DiffThreshold);
    end
end
clear differenceR1 inTissue

% ---- key points (UNI folds, DSR kinks, wraps) of the two model curves, in the scaled S2/S1 plane ------------
curve0            = key_points(Smodel, parameters.scale);
curve1            = key_points(S1Model, parameters.scale);
numbers.keyPoints = struct('type', curve0.type, 'R1', num2cell(R1Grid(curve0.index)));

% ---- zoom windows: core of the tissue plus its key points ----------------------------------------------------
keyCSF = zeros(0, 2);
keyWM  = zeros(0, 2);
% key points that lie in populated parts of the plane widen the zoom windows (CSF: R1 < 0.8; WM)
for curveSet = {curve0, curve1}
    curve = curveSet{1};
    for iPoint = 1:numel(curve.index)
        iGrid = curve.index(iPoint);                      % the point's index on the R1 grid
        point = [curve.x(iGrid), curve.y(iGrid)];
        % share of voxels within keyPointRadius of the point
        populated = mean((S2d - point(1)) .^ 2 + (S1d - point(2)) .^ 2 < parameters.keyPointRadius ^ 2) ...
            >= parameters.keyPointMinFraction;
        if ~populated
            continue
        end
        if R1Grid(iGrid) < 0.8
            keyCSF(end + 1, :) = point; %#ok<AGROW>
        elseif R1Grid(iGrid) <= 2.0
            keyWM(end + 1, :) = point; %#ok<AGROW>
        end
    end
end
% zoom windows around the CSF and WM voxels (percentile range, margin, key points, aspect ratio);
% the whole-plane window includes the origin and the corners of both zooms
zooms   = [data_box(S2d, S1d, tissueVoxel{3}, [10 90], 0.2, keyCSF, 3.9 / 3.7), ...
    data_box(S2d, S1d, tissueVoxel{2}, [5 95], 0.2, keyWM, 2.4 / 1.9)];
corners = [zooms(1).xlim([1 1 2 2])', zooms(1).ylim([1 2 1 2])'
    zooms(2).xlim([1 1 2 2])', zooms(2).ylim([1 2 1 2])'];
whole   = data_box(S2d, S1d, true(size(S2d)), [0.2 99.8], 0.1, [0 0; corners], 13 / 8.5);

whole.xlim(2)       = parameters.topXMax;
numbers.zoomWindows = struct('whole', whole, 'csf', zooms(1), 'wm', zooms(2));

% ---- region slices (canonical orientation) ------------------------------------------------------------------
[~, regions] = region_setup(@(key) note.data.derivative(config, parameters.subject, protocols, key), ...
    @(iTissue) note.data.tissue_file(config, parameters.subject, protocols, iTissue), lookups, parameters.regions);

% ---- layout (inches; as the matplotlib original): a top row of two whole planes, then a 4 x 4 grid ------------
figWidth   = style.width.double / 2.54;
leftMargin = 0.042;
rightEdge  = 0.93;
gapTop     = 0.065;
gapBar     = 0.012;
barWidth   = 0.018;
topIn      = 0.21;
gapIn      = 0.62;
bottomIn   = 0.70;
rowGap     = 0.07;
columnGap  = 0.09;
topWidth   = (rightEdge - leftMargin - gapTop - gapBar - barWidth) / 2 * figWidth;
topHeight  = topWidth * diff(whole.ylim) / diff(whole.xlim);
% width/height of the four grid columns: region 1, CSF zoom, WM zoom, region 2
aspect     = [size(regions(1).crop.ATR1D, 2) / size(regions(1).crop.ATR1D, 1), ...
    diff(zooms(1).xlim) / diff(zooms(1).ylim), diff(zooms(2).xlim) / diff(zooms(2).ylim), ...
    size(regions(2).crop.ATR1D, 2) / size(regions(2).crop.ATR1D, 1)];
% the cell height that fills the width; the figure height follows
cellHeight  = (rightEdge - leftMargin) * figWidth / (sum(aspect) + 3 * columnGap * mean(aspect));
figHeight   = topIn + topHeight + gapIn + cellHeight * (4 + 3 * rowGap) + bottomIn;
topY        = 1 - topIn / figHeight;
topPosition = [leftMargin, topY - topHeight / figHeight, topWidth / figWidth, topHeight / figHeight; ...
    leftMargin + topWidth / figWidth + gapTop, topY ...
    - topHeight / figHeight, topWidth / figWidth, topHeight / figHeight];
gridTop    = topPosition(1, 2) - gapIn / figHeight;
columnLeft = leftMargin + [0, cumsum(aspect(1:3) * cellHeight + columnGap * mean(aspect) * cellHeight)] / figWidth;
rowBottom  = gridTop - ((1:4) * cellHeight + (0:3) * rowGap * cellHeight) / figHeight;

% the signal plane: voxel signals, model curve 0 and the colours shared by all plane panels
fig             = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 figWidth figHeight]);
plane           = struct();
plane.colours   = colours;
plane.edges     = edges;
plane.S2d       = S2d;
plane.S1d       = S1d;
plane.curve     = curve0;
plane.R1Grid    = R1Grid;
plane.keyColour = keyColour;

% top row: whole curve, UNI 1D-LUT and ATR 1D-LUT
% UNI 1D-LUT (left) and ATR 1D-LUT (right): all voxels coloured by the look-up's R1
topLookups = [1 4];
for iPanel = 1:2
    axPanel = axes(fig, 'Units', 'normalized', 'Position', topPosition(iPanel, :));
    rgb     = note.fig.banded_colour(R1Voxel.(lookups{topLookups(iPanel)}), colours, edges);
    sizePt  = [topWidth topHeight] * 72;
    draw_plane(axPanel, plane, rgb, whole, figWidth * 0.45, sizePt);
    % frames of the two zoom windows
    for iZoom = 1:2
        rectangle(axPanel, 'Position', [zooms(iZoom).xlim(1), zooms(iZoom).ylim(1), diff(zooms(iZoom).xlim), ...
            diff(zooms(iZoom).ylim)], ...
            'EdgeColor', zoomColours{iZoom}, 'LineWidth', 0.8);
    end
    if iPanel == 1
        place_labels(axPanel, plane, whole, sizePt, zooms);
        ylabel(axPanel, '$S_1\times100$ [a.u.]', 'FontSize', 7, 'Interpreter', 'latex');
    end
    text(axPanel, 0.03, 0.96, ['\textbf{' lookupLabels{topLookups(iPanel)} '}'], 'Units', 'normalized', ...
        'FontSize', 7, 'Interpreter', 'latex', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 1);
    xlabel(axPanel, '$S_2\times100$ [a.u.]', 'FontSize', 7, 'Interpreter', 'latex');
end

% rows: the four look-ups
% grid: one row per look-up; columns: region 1, CSF zoom, WM zoom, region 2
columnTitles = {regions(1).title, 'CSF--lower GM range', 'WM range', regions(2).title};
imageAxes    = gobjects(4, 2);
for iRow = 1:4
    key = lookups{iRow};
    rgb = note.fig.banded_colour(R1Voxel.(key), colours, edges);
    for iColumn = 1:4
        axPanel = axes(fig, 'Units', 'normalized', ...
            'Position', [columnLeft(iColumn), rowBottom(iRow), aspect(iColumn) * cellHeight / figWidth, ...
            cellHeight / figHeight]);
        % columns 1 and 4: the R1 map of a region slice
        if iColumn == 1 || iColumn == 4
            iRegion = 1 + (iColumn == 4);
            draw_region(axPanel, regions(iRegion), key, iRegion, parameters.marks, style);
            imageAxes(iRow, iRegion) = axPanel;
            if iColumn == 1
                ylabel(axPanel, ['\textbf{' lookupLabels{iRow} '}'], 'FontSize', 7, 'Interpreter', 'latex');
            end
        else
            % columns 2 and 3: zoom of the signal plane (CSF, WM)
            iZoom  = iColumn - 1;
            sizePt = [aspect(iColumn) * cellHeight, cellHeight] * 72;
            draw_plane(axPanel, plane, rgb, zooms(iZoom), figWidth * 0.22, sizePt);
            axPanel.YTickLabel = {};
            % the coloured frame covers the axis lines
            axPanel.Layer      = 'bottom';
            rectangle(axPanel, 'Position', [zooms(iZoom).xlim(1), zooms(iZoom).ylim(1), diff(zooms(iZoom).xlim), ...
                diff(zooms(iZoom).ylim)], ...
                'EdgeColor', zoomColours{iZoom}, 'LineWidth', 0.9, 'Clipping', 'off');
            if iRow < 4
                axPanel.XTickLabel = {};
            else
                xlabel(axPanel, '$S_2\times100$ [a.u.]', 'FontSize', 6.5, 'Interpreter', 'latex');
            end
        end
        if iRow == 1
            title(axPanel, columnTitles{iColumn}, 'FontSize', 7, 'FontWeight', 'normal', 'Interpreter', 'latex');
        end
    end
end

% colour bars: grey scales under the bottom row, signal plane next to the top row
for iRegion = 1:2
    barPosition = imageAxes(4, iRegion).Position;
    grey_bar(fig, [barPosition(1), barPosition(2) - 0.032, barPosition(3), 0.011], ...
        parameters.regions(iRegion).greyRange);
end
banded_bar(fig, [rightEdge - barWidth, topPosition(1, 2), barWidth, topPosition(1, 4)], colours, parameters.vMax);

% title line over the whole figure: protocol, subject, resolution and the two region slices
overlay   = axes(fig, 'Units', 'normalized', 'Position', [0 0 1 1], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
planeName = @(region) sprintf('%s $%s$ = %g mm', region.planeName, region.axisName, region.position);
text(overlay, leftMargin, 0.995, ...
    sprintf('\\textbf{%s}$_{\\mathbf{%s}}$\\textbf{, subject %d, %.1f mm; %s %s, %s %s}', ...
    parameters.protocol(1), parameters.protocol(2:end), sscanf(parameters.subject, ...
    'sub-%d'), voxelSize(1), regions(1).title, ...
    planeName(regions(1)), regions(2).title, planeName(regions(2))), 'FontSize', 7.5, 'Interpreter', 'latex', ...
    'VerticalAlignment', 'top');

% --- outputs: numbers JSON, the keys of the text and caption, and the figure ---
resultsFolder = fullfile(config.work, 'results');
if ~exist(resultsFolder, 'dir')
    mkdir(resultsFolder);
end
writelines(jsonencode(numbers, 'PrettyPrint', true), ...
    fullfile(resultsFolder, sprintf('fig4_numbers_%s_%s.json', parameters.subject, parameters.protocol)));
medians = numbers.median;
keys    = {
    'fig4/subject',              sprintf('%d', sscanf(parameters.subject, 'sub-%d'))
    'fig4/csf/UNI1D',            note.tex.num(medians.CSF.UNI1D, 2)
    'fig4/csf/ATR1D',            note.tex.num(medians.CSF.ATR1D, 2)
    'fig4/wm/UNI1D',             note.tex.num(medians.WM.UNI1D, 2)
    'fig4/wm/ATR1D',             note.tex.num(medians.WM.ATR1D, 2)
    'fig4/uniw2d/wm_frac_gt005', sprintf('%.0f', numbers.fracDiffGt005.WM.UNIw2D)
    'fig4/region1/position',     sprintf('%g', parameters.regions(1).position)
    'fig4/region2/position',     sprintf('%g', parameters.regions(2).position)
    'fig4/region1/grey/lo',      sprintf('%g', parameters.regions(1).greyRange(1))
    'fig4/region1/grey/hi',      note.tex.num(parameters.regions(1).greyRange(2), 1)
    'fig4/region2/grey/lo',      sprintf('%g', parameters.regions(2).greyRange(1))
    'fig4/region2/grey/hi',      note.tex.num(parameters.regions(2).greyRange(2), 1)};
note.tex.write_keys(fullfile(config.work, 'tex', 'keys_fig4.tex'), keys, 'fig4_lookup_failures');
note.fig.save_figure(fig, fullfile(config.work, 'figures', 'fig4_lookup_failures'));
close(fig);
end

% --- local functions ---

function pd = tissue_pd(config, subject, protocol)
% Tissue PD [GM WM CSF]: mean of the fits (note.numbers.pd_fit, model ME) on the other protocols of the session.
fits   = jsondecode(fileread(fullfile(config.work, 'results', sprintf('pd_fit_%s.json', protocol.ses))));
others = note.config.protocols(config, 'Session', protocol.ses);
others = others(~strcmp({others.name}, protocol.name) & ismember({others.name}, ...
    {'A900', 'B900', 'C900', 'A600', 'B600', 'C600'}));
% PD of each other protocol from results/pd_fit_<session>.json
pd = zeros(numel(others), 3);
for iOther = 1:numel(others)
    pd(iOther, :) = fits.(matlab.lang.makeValidName(sprintf('%s_%s', subject, others(iOther).name))).PD(:)';
end
pd = mean(pd, 1);
end

function curve = key_points(signals, scale)
% Model curve in plot units with its UNI folds (S1 = +-S2), DSR kinks (S1 = 0) and wraps (S2 = 0).
nPoints   = size(signals, 1);
crossings = @(values) find(diff(sign(values)) ~= 0);         % grid index before each sign change
% folds where |S1| = |S2| (inside the grid), kinks at S1 = 0, wraps at S2 = 0
fold        = [crossings(signals(:, 1) + signals(:, 2)); crossings(signals(:, 1) - signals(:, 2))];
fold        = fold(fold > 1 & fold < nPoints - 1);
kink        = crossings(signals(:, 1));
wrap        = crossings(signals(:, 2));
curve.index = [fold; kink; wrap];
curve.type  = [repmat({'UNIfold'}, numel(fold), 1); repmat({'DSRkink'}, numel(kink), 1)
    repmat({'wrap'}, numel(wrap), 1)];
curve.label = strrep(strrep(curve.type, 'UNIfold', 'UNI fold'), 'DSRkink', 'DSR kink');
curve.x     = signals(:, 2) * scale;                         % S2 on the horizontal axis
curve.y     = signals(:, 1) * scale;                         % S1 on the vertical axis
end

function limits = data_box(x, y, mask, percents, pad, extra, aspect)
% Percentile box of the voxels in mask, padded, including the points extra, widened to width/height = aspect.
percentileX = note.util.percentile(x(mask), percents);
percentileY = note.util.percentile(y(mask), percents);
x0          = percentileX(1);
x1          = percentileX(2);
y0          = percentileY(1);
y1          = percentileY(2);
% include the extra points, pad, then widen the shorter side to the aspect ratio
for iExtra = 1:size(extra, 1)
    x0 = min(x0, extra(iExtra, 1));
    x1 = max(x1, extra(iExtra, 1));
    y0 = min(y0, extra(iExtra, 2));
    y1 = max(y1, extra(iExtra, 2));
end
dx        = pad * (x1 - x0);
dy        = pad * (y1 - y0);
x0        = x0 - dx;
x1        = x1 + dx;
y0        = y0 - dy;
y1        = y1 + dy;
boxWidth  = x1 - x0;
boxHeight = y1 - y0;
% too narrow: widen around the centre; too wide: heighten around the centre
if boxWidth / boxHeight < aspect
    centreX = 0.5 * (x0 + x1);
    x0      = centreX - 0.5 * boxHeight * aspect;
    x1      = centreX + 0.5 * boxHeight * aspect;
else
    centreY = 0.5 * (y0 + y1);
    y0      = centreY - 0.5 * boxWidth / aspect;
    y1      = centreY + 0.5 * boxWidth / aspect;
end
limits = struct('xlim', round([x0 x1], 2), 'ylim', round([y0 y1], 2));
end

function draw_plane(ax, plane, rgb, limits, widthIn, sizePt)
% Signal-plane panel: voxel density image, fold/kink rays, antipodal path, model curve and its key points.
hold(ax, 'on');
% density of the voxels coloured by R1, drawn as vector pixels
density              = density_image(plane.S2d, plane.S1d, rgb, limits, widthIn);
[nRows, nColumns, ~] = size(density);
note.fig.pixel_patch(ax, density, linspace(limits.xlim(1), limits.xlim(2), nColumns + 1), ...
    linspace(limits.ylim(1), limits.ylim(2), nRows + 1));                     % vector pixels: lossless in the PDF
% dashed rays: axes (kinks, wraps) and diagonals (folds)
ray       = {'--', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6};
rayLimits = [-20 20];
plot(ax, rayLimits, [0 0], ray{:});
plot(ax, [0 0], rayLimits, ray{:});
plot(ax, rayLimits, rayLimits, ray{:});
plot(ax, rayLimits, -rayLimits, ray{:});
% model curve (white underlay, then coloured by R1) and its key points as open rings
curve = plane.curve;
plot(ax, -curve.x, -curve.y, ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);       % antipodal path
draw = 1:10:numel(curve.x);                                                     % 0.001 s^-1 steps
plot(ax, curve.x(draw), curve.y(draw), '-', 'Color', 'w', 'LineWidth', 2.6);
curveColour = note.fig.banded_colour(plane.R1Grid(draw), plane.colours, plane.edges);
% a patch with flat edge colours draws the curve with one colour per segment (NaN ends it without closing)
patch(ax, 'XData', [curve.x(draw); NaN], 'YData', [curve.y(draw); NaN], 'FaceColor', 'none', ...
    'EdgeColor', 'flat', 'FaceVertexCData', [curveColour; 0 0 0], 'LineWidth', 1.4);
for iPoint = 1:numel(curve.index)
    iGrid = curve.index(iPoint);
    plot(ax, curve.x(iGrid), curve.y(iGrid), 'o', 'MarkerSize', 4.2, 'MarkerFaceColor', 'w', ...
        'MarkerEdgeColor', plane.keyColour.(curve.type{iPoint}), 'LineWidth', 1.3);
end
% equal aspect; ticks as matplotlib would choose them for the panel size
set(ax, 'XLim', limits.xlim, 'YLim', limits.ylim, 'DataAspectRatio', [1 1 1], 'Box', 'off', 'Layer', 'top', ...
    'TickDir', 'out', 'TickLength', [2 2] / max(sizePt), 'FontSize', 6, 'LineWidth', 0.8, ...
    'TickLabelInterpreter', 'latex', 'XColor', 'k', 'YColor', 'k');
ax.XTick      = note.fig.auto_ticks(limits.xlim, min(9, floor(sizePt(1) / 18)));
ax.YTick      = note.fig.auto_ticks(limits.ylim, min(9, floor(sizePt(2) / 12)));
ax.XTickLabel = tick_labels(ax.XTick);
ax.YTickLabel = tick_labels(ax.YTick);
note.fig.draw_frame(ax, 'LineWidth', 0.8, 'Colour', 'k');
% the frame and ticks must not change the limits
ax.XLim = limits.xlim;
ax.YLim = limits.ylim;
end

function labels = tick_labels(ticks)
% Tick labels with the number of decimals of the tick step (as matplotlib's ScalarFormatter).
decimals = 0;
if numel(ticks) > 1
    % smallest number of decimals that shows the step exactly
    step = ticks(2) - ticks(1);
    while abs(step * 10 ^ decimals - round(step * 10 ^ decimals)) > 1e-9 && decimals < 4
        decimals = decimals + 1;
    end
end
labels = arrayfun(@(tick) sprintf('$%.*f$', decimals, tick), ticks, 'UniformOutput', false);
end

function imageData = density_image(pointX, pointY, rgb, limits, widthIn)
% Exact alpha blending of all voxels on a pixel grid (3.5 pixels at 300 dpi): colour = mean colour of the voxels in
% the pixel, opacity = 1 - exp(-n/n0) with n0 = 0.35 x the 95th percentile of the non-empty pixel counts; composited
% on white.

% pixel grid of the panel, and the pixel (0-based row, column) of every voxel inside it
nColumns = round(widthIn * 300 / 3.5);
nRows    = round(nColumns * diff(limits.ylim) / diff(limits.xlim));
iColumn  = floor((pointX - limits.xlim(1)) / diff(limits.xlim) * nColumns);
iRow     = floor((pointY - limits.ylim(1)) / diff(limits.ylim) * nRows);
isInside = iColumn >= 0 & iColumn < nColumns & iRow >= 0 & iRow < nRows;
pixelSubscripts = [iRow(isInside) + 1, iColumn(isInside) + 1];
% voxels per pixel; opacity saturates with the count
count     = accumarray(pixelSubscripts, 1, [nRows nColumns]);
n0        = 0.35 * note.util.percentile(count(count > 0), 95);
alpha     = 1 - exp(-count / n0);
imageData = ones(nRows, nColumns, 3);
for iChannel = 1:3
    meanColour                = accumarray(pixelSubscripts, rgb(isInside, iChannel), [nRows nColumns]) ./ max(count, 1);
    imageData(:, :, iChannel) = alpha .* meanColour + (1 - alpha);
end
end

function place_labels(ax, plane, limits, sizePt, zooms)
% R1 labels of the key points with leader lines, placed where they cover the fewest voxels and the least curve,
% inside the axes, clear of the other labels, the key points and the row name; right of the point is preferred.
% panel size in points and a map from data units to points
widthPt  = sizePt(1);
heightPt = sizePt(2);
x0       = limits.xlim(1);
x1       = limits.xlim(2);
y0       = limits.ylim(1);
y1       = limits.ylim(2);
toPt     = @(u, v) deal((u - x0) / (x1 - x0) * widthPt, (v - y0) / (y1 - y0) * heightPt);
% occupancy grid: cells with voxels or the curve (and its neighbours) are 'visible'
nBinsX           = 160;                                         % cells of about the same size in pt
nBinsY           = floor(160 * heightPt / widthPt);
counts           = histcounts2(plane.S2d, plane.S1d, linspace(x0, x1, nBinsX + 1), linspace(y0, y1, nBinsY + 1));
counts           = counts / max(sum(counts(:)), 1);
visible          = counts > 0.02 * max(counts(:));
gridX            = linspace(0, widthPt, nBinsX + 1);
gridY            = linspace(0, heightPt, nBinsY + 1);
below            = @(grid, values) sum(grid(:)' < values(:), 2);          % numpy searchsorted (left)
clampIndex       = @(index, count) min(max(index, 0), count - 1) + 1;     % 0-based clip, to 1-based
curve            = plane.curve;
[curveX, curveY] = toPt(curve.x, curve.y);
inside           = curveX >= 0 & curveX <= widthPt & curveY >= 0 & curveY <= heightPt;
curveI           = clampIndex(below(gridX, curveX(inside)) - 1, nBinsX);
curveJ           = clampIndex(below(gridY, curveY(inside)) - 1, nBinsY);
% the cells of the curve and their four neighbours
visible(sub2ind(size(visible), curveI, curveJ)) = true;
for offset = [-1 1]
    visible(sub2ind(size(visible), min(max(curveI + offset, 1), nBinsX), curveJ)) = true;
    visible(sub2ind(size(visible), curveI, min(max(curveJ + offset, 1), nBinsY))) = true;
end
% key points and zoom frames in points (labels should avoid them)
[keyX, keyY] = toPt(curve.x(curve.index), curve.y(curve.index));
zoomRect     = zeros(numel(zooms), 4);                              % [x0 y0 x1 y1] [pt] per zoom
for iZoom = 1:numel(zooms)
    [zoomX0, zoomY0]   = toPt(zooms(iZoom).xlim(1), zooms(iZoom).ylim(1));
    [zoomX1, zoomY1]   = toPt(zooms(iZoom).xlim(2), zooms(iZoom).ylim(2));
    zoomRect(iZoom, :) = [zoomX0 zoomY0 zoomX1 zoomY1];
end
% candidate positions of each label: 3 radii x 24 angles around its point, each with a cost
boxWidth   = 44;
boxHeight  = 19;
candidates = {};
for iPoint = 1:numel(curve.index)
    iGrid            = curve.index(iPoint);
    [pointX, pointY] = toPt(curve.x(iGrid), curve.y(iGrid));
    if ~(pointX > 0 && pointX < widthPt && pointY > 0 && pointY < heightPt)
        continue
    end
    list = zeros(0, 10);                                         % cost dx dy hAlign box(4) leader end(2)
    for radius = [28 40 54]
        for angleDeg = -180:15:165
            dx = radius * cosd(angleDeg);
            dy = radius * sind(angleDeg);
            % text alignment from the direction of the offset
            if abs(dx) < 10
                horizontalAlignment = 0;
                shift               = boxWidth / 2; % centre
            elseif dx > 0
                horizontalAlignment = 1;
                shift               = 0; % left
            else
                horizontalAlignment = 2;
                shift               = boxWidth; % right
            end
            labelX = pointX + dx - shift;
            labelY = pointY + dy - boxHeight / 2;
            box    = [labelX, labelY, labelX + boxWidth, labelY + boxHeight];
            % the label box must lie inside the axes and clear of the panel name in the upper left
            if box(1) < 2 || box(2) < 2 || box(3) > widthPt - 2 || box(4) > heightPt - 2
                continue
            end
            if box(1) < 0.5 * widthPt && box(4) > 0.86 * heightPt
                continue
            end
            % cost: covered voxels/curve, leader over them, key points under the box, zoom frames
            boxI      = below(gridX, box(1)) + 1:below(gridX, box(3));
            boxJ      = below(gridY, box(2)) + 1:below(gridY, box(4));
            cost      = mean(visible(boxI, boxJ), 'all');
            fractions = linspace(0.2, 1, 16);
            leaderI   = clampIndex(below(gridX, pointX + fractions * dx) - 1, nBinsX);
            leaderJ   = clampIndex(below(gridY, pointY + fractions * dy) - 1, nBinsY);
            cost      = cost + 0.5 * mean(visible(sub2ind(size(visible), leaderI, leaderJ)));
            cost      = cost + 5 * sum(keyX > box(1) - 4 & keyX < box(3) + 4 & keyY > box(2) - 4 & keyY < box(4) + 4);
            for iZoom = 1:size(zoomRect, 1)
                zoomBox = zoomRect(iZoom, :);
                hit     = ~(box(3) < zoomBox(1) || box(1) > zoomBox(3) || box(4) < zoomBox(2) || box(2) > zoomBox(4));
                fully   = box(1) > zoomBox(1) && box(3) < zoomBox(3) && box(2) > zoomBox(2) && box(4) < zoomBox(4);
                cost    = cost + 0.3 * (hit && ~fully) + 0.1 * fully;
            end
            % small penalties: left of the point, larger radius
            cost = cost + 0.08 * (dx < 0) + 0.04 * (radius - 28) / 12;
            list(end + 1, :) = [cost, dx, dy, horizontalAlignment, box, pointX + dx, pointY + dy]; %#ok<AGROW>
        end
    end
    if ~isempty(list)
        % keep the 25 cheapest candidates per label
        [~, order] = sort(list(:, 1));
        list       = list(order(1:min(25, end)), :);
        candidates{end + 1} = struct('i', iGrid, 'label', curve.label{iPoint}, 'px', pointX, 'py', pointY, ...
            'list', list); %#ok<AGROW>
    end
end
nLabels = numel(candidates);
if nLabels == 0
    return
end
% exhaustive search for the combination of candidates (one per label) with the lowest own + pairwise cost, in the
% order of itertools.product (last label fastest); the pairwise costs are skipped when the own costs alone are too high
sizes    = cellfun(@(candidate) size(candidate.list, 1), candidates);
best     = [];
bestCost = Inf;
choice   = ones(1, nLabels);
while true
    own = sum(arrayfun(@(iLabel) candidates{iLabel}.list(choice(iLabel), 1), 1:nLabels));
    if own < bestCost
        total = own;
        for iLabel = 1:nLabels
            for jLabel = iLabel + 1:nLabels
                total = total + pair_cost(candidates{iLabel}, choice(iLabel), candidates{jLabel}, choice(jLabel));
            end
        end
        if total < bestCost
            best     = choice;
            bestCost = total;
        end
    end
    % next combination (odometer order)
    position = nLabels;
    while position >= 1 && choice(position) == sizes(position)
        choice(position) = 1;
        position         = position - 1;
    end
    if position < 1
        break
    end
    choice(position) = choice(position) + 1;
end
% draw the chosen labels with a light box and a leader line
alignmentNames = {'center', 'left', 'right'};
for iLabel = 1:nLabels
    candidate  = candidates{iLabel};
    row        = candidate.list(best(iLabel), :);              % cost dx dy hAlign box(4) leader end(2)
    dx         = row(2);
    dy         = row(3);
    % the key point and the label centre, in data units
    xData      = plane.curve.x(candidate.i);
    yData      = plane.curve.y(candidate.i);
    xText      = xData + dx / widthPt * (x1 - x0);
    yText      = yData + dy / heightPt * (y1 - y0);
    textHandle = text(ax, xText, yText, {candidate.label, sprintf('$R_1$=%.2f', plane.R1Grid(candidate.i))}, ...
        'FontSize', 5.5, ...
        'Interpreter', 'latex', ...
        'HorizontalAlignment', alignmentNames{row(4) + 1}, ...
        'VerticalAlignment', 'middle');
    % the text box (data units) with 0.4 font sizes of padding: a light patch behind the text, and the leader starts
    % at its edge
    extension = textHandle.Extent;
    padX      = 0.4 * 5.5 / widthPt * (x1 - x0);
    padY      = 0.4 * 5.5 / heightPt * (y1 - y0);
    boxX      = [extension(1) - padX, extension(1) + extension(3) + padX];
    boxY      = [extension(2) - padY, extension(2) + extension(4) + padY];
    % leader from the edge of the text box to 2.5 pt before the point
    tLine    = linspace(0, 1, 401);                          % 0 at the text, 1 at the point
    lineX    = xText + (xData - xText) * tLine;
    lineY    = yText + (yData - yText) * tLine;
    outside  = find(lineX < boxX(1) | lineX > boxX(2) | lineY < boxY(1) | lineY > boxY(2), 1);
    lengthPt = hypot(dx, dy);
    tEnd     = 1 - 2.5 / lengthPt;
    if ~isempty(outside) && tLine(outside) < tEnd
        keep = tLine >= tLine(outside) & tLine <= tEnd;
        plot(ax, lineX(keep), lineY(keep), '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 0.5);
    end
    patch(ax, boxX([1 2 2 1]), boxY([1 1 2 2]), 'w', 'FaceAlpha', 0.75, 'EdgeColor', 'none');
    uistack(textHandle, 'top');
end
end

function cost = pair_cost(candidate1, iChoice1, candidate2, iChoice2)
% Overlap of two label boxes, crossing leaders and leaders through the other box.
row1 = candidate1.list(iChoice1, :);
row2 = candidate2.list(iChoice2, :);
box1 = row1(5:8);
box2 = row2(5:8);
if ~(box1(3) < box2(1) - 2 || box1(1) > box2(3) + 2 || box1(4) < box2(2) - 2 || box1(2) > box2(4) + 2)
    % overlapping boxes (2 pt margin): prohibitive
    cost = 10;
    return
end
% crossing leaders (orientation test), and a leader through the other box
point1  = [candidate1.px candidate1.py];
end1    = row1(9:10);
point2  = [candidate2.px candidate2.py];
end2    = row2(9:10);
cross2d = @(u, v) u(1) * v(2) - u(2) * v(1);
side1   = cross2d(end1 - point1, point2 - point1);
side2   = cross2d(end1 - point1, end2 - point1);
side3   = cross2d(end2 - point2, point1 - point2);
side4   = cross2d(end2 - point2, end1 - point2);
cost    = 1.0 * (side1 * side2 < 0 && side3 * side4 < 0);
% does the segment fromPoint -> toPoint pass through the box (2 pt margin)? tested at 9 points along it
through = @(box, fromPoint, toPoint) any(arrayfun(@(fraction) ...
    box(1) - 2 < fromPoint(1) + fraction * (toPoint(1) - fromPoint(1)) && fromPoint(1) + fraction ...
    * (toPoint(1) - fromPoint(1)) < box(3) + 2 ...
    && box(2) - 2 < fromPoint(2) + fraction * (toPoint(2) - fromPoint(2)) && fromPoint(2) + fraction ...
    * (toPoint(2) - fromPoint(2)) < box(4) + 2, ...
    linspace(0.1, 0.9, 9)));
cost = cost + 0.5 * through(box1, point2, end2) + 0.5 * through(box2, point1, end1);
end

function [affine, regions] = region_setup(R1File, tissueFile, lookups, regionParameters)
% Canonical (RAS) R1 maps of the look-ups, the slice through each region and its crop.
% R1 maps of the look-ups and the brain mask in canonical (RAS) orientation
axesOf  = struct('ax', [3 1 2], 'sag', [1 2 3], 'cor', [2 1 3]);   % normal, column and row axes (1-based)
names   = struct('ax', {{'axial', 'z'}}, 'sag', {{'sagittal', 'x'}}, 'cor', {{'coronal', 'y'}});
volumes = struct();
for iLookup = 1:numel(lookups)
    file = R1File(lookups{iLookup});
    info = niftiinfo(file);
    [volumes.(lookups{iLookup}), affine] = to_canonical(double(note.data.read(file)), nifti_affine(info));
end
brain = 0;
for iTissue = 1:3
    file  = tissueFile(iTissue);
    brain = brain + to_canonical(double(note.data.read(file)), nifti_affine(niftiinfo(file)));
end
brain   = brain > 0.5;                                           % c1 + c2 + c3 > 0.5, as brainThreshold
% voxel size along each axis
voxel   = sqrt(sum(affine(1:3, 1:3) .^ 2, 1));
regions = struct('title', {}, 'planeName', {}, 'axisName', {}, 'position', {}, 'crop', {}, 'brain', {}, ...
    'toPixel', {}, 'voxel', {}, 'greyRange', {});
for iRegion = 1:numel(regionParameters)
    regionParameter = regionParameters(iRegion);
    if iscell(regionParameters)
        regionParameter = regionParameters{iRegion};
    end
    % slice through the region centre and a crop of +-box mm around it
    sliceAxes  = axesOf.(regionParameter.plane);
    normalAxis = sliceAxes(1);
    columnAxis = sliceAxes(2);
    rowAxis    = sliceAxes(3);
    world      = @(u, v) world_vector(regionParameter.position, u, v, sliceAxes);
    centre     = affine \ world(regionParameter.box(1), regionParameter.box(2));
    sliceIndex = round(centre(normalAxis)) + 1;                         % 0-based voxel -> 1-based index
    halfU      = regionParameter.box(3);
    halfV      = regionParameter.box(end);
    if numel(regionParameter.box) < 4
        halfV = regionParameter.box(3);
    end
    % crop bounds (0-based voxel indices) along the column and row axes
    i0 = round(centre(columnAxis) - halfU / voxel(columnAxis));
    i1 = round(centre(columnAxis) + halfU / voxel(columnAxis));
    j0 = round(centre(rowAxis) - halfV / voxel(rowAxis));
    j1 = round(centre(rowAxis) + halfV / voxel(rowAxis));
    % crops of all look-ups and the brain, and a map from world (mm) to crop pixels
    crop = struct();
    for iLookup = 1:numel(lookups)
        crop.(lookups{iLookup}) = take_crop(volumes.(lookups{iLookup}), normalAxis, sliceIndex, i0, i1, j0, j1);
    end
    regions(iRegion).title     = regionParameter.title;
    regions(iRegion).planeName = names.(regionParameter.plane){1};
    regions(iRegion).axisName  = names.(regionParameter.plane){2};
    regions(iRegion).position  = regionParameter.position;
    regions(iRegion).crop      = crop;
    regions(iRegion).brain     = take_crop(double(brain), normalAxis, sliceIndex, i0, i1, j0, j1) > 0.5;
    regions(iRegion).toPixel   = @(u, v) to_pixel(affine \ world(u, v), columnAxis, rowAxis, i0, j1);
    regions(iRegion).voxel     = voxel([columnAxis rowAxis]);
    regions(iRegion).greyRange = regionParameter.greyRange(:)';
end
end

function worldPoint = world_vector(position, u, v, sliceAxes)
% World point (homogeneous) of in-plane position (u, v) on the slice at position.
worldPoint               = ones(4, 1);
worldPoint(sliceAxes(1)) = position;
worldPoint(sliceAxes(2)) = u;
worldPoint(sliceAxes(3)) = v;
end

function pixel = to_pixel(voxel, columnAxis, rowAxis, i0, j1)
% Voxel coordinates (0-based) -> (column, row) of the displayed crop, 1-based pixel centres.
pixel = [voxel(columnAxis) - i0 + 1, (j1 - 1) - voxel(rowAxis) + 1];
end

function imageData = take_crop(volumeData, normalAxis, sliceIndex, i0, i1, j0, j1)
% Slice through the region, crop [i0, i1) x [j0, j1) (0-based), row axis up, column axis to the right.
sliceData = squeeze(subsref(volumeData, struct('type', '()', ...
    'subs', {replace_cell({':', ':', ':'}, normalAxis, sliceIndex)})));
imageData = flipud(sliceData(i0 + 1:i1, j0 + 1:j1).');
end

function cells = replace_cell(cells, index, value)
% The cell array with element index replaced by value (for subsref).
cells{index} = value;
end

function affine = nifti_affine(info)
% Voxel (0-based) to world matrix from the sform of the header.
raw = info.raw;
assert(raw.sform_code > 0, 'note:fig4', 'No sform in %s.', info.Filename);
affine = [raw.srow_x; raw.srow_y; raw.srow_z; 0 0 0 1];
end

function [volume, affine] = to_canonical(volume, affine)
% Reorder and flip the voxel axes to the closest RAS+ orientation (as nibabel's as_closest_canonical).
% nearest rotation to the direction cosines; the largest component of each axis picks its output axis
rotation                       = affine(1:3, 1:3) ./ sqrt(sum(affine(1:3, 1:3) .^ 2, 1));
[leftVectors, ~, rightVectors] = svd(rotation);
rotation                       = leftVectors * rightVectors';

outputAxis = zeros(1, 3);
flipSign   = zeros(1, 3);
for inputAxis = 1:3
    [~, outputAxis(inputAxis)]         = max(abs(rotation(:, inputAxis)));
    flipSign(inputAxis)                = sign(rotation(outputAxis(inputAxis), inputAxis));
    rotation(outputAxis(inputAxis), :) = 0;                    % each output axis is used once
end
% matrix from the new to the old voxel index; flipped axes count from the far end
volumeSize = size(volume);
voxelMap   = eye(4);                                                     % new voxel -> old voxel (0-based)
for inputAxis = 1:3
    voxelMap(inputAxis, :) = 0;
    if flipSign(inputAxis) > 0
        voxelMap(inputAxis, outputAxis(inputAxis)) = 1;
    else
        voxelMap(inputAxis, outputAxis(inputAxis)) = -1;
        voxelMap(inputAxis, 4)                     = volumeSize(inputAxis) - 1;
        volume                                     = flip(volume, inputAxis);
    end
end
% permute to RAS order
[~, order] = sort(outputAxis);
volume     = permute(volume, order);
affine     = affine * voxelMap;
end

function draw_region(ax, region, key, iRegion, marks, style)
% R1 map of a region with the marks (ellipses) of this look-up, or an automatic ring at the densest disagreement.
imageData = region.crop.(key);
hold(ax, 'on');
% grey scale of the R1 map within greyRange, drawn as vector pixels
grey              = (imageData - region.greyRange(1)) / diff(region.greyRange);
grey(isnan(grey)) = 0;
grey              = min(max(grey, 0), 1);
% vector pixels
note.fig.pixel_patch(ax, repmat(grey, 1, 1, 3), 0.5:size(imageData, 2) + 0.5, 0.5:size(imageData, 1) + 0.5);
set(ax, 'DataAspectRatio', [1 1 1], 'XTick', [], 'YTick', [], 'Box', 'on', 'LineWidth', 0.6, 'YDir', 'reverse', ...
    'XLim', [0.5, size(imageData, 2) + 0.5], 'YLim', [0.5, size(imageData, 1) + 0.5]);
% rings only for the UNI and DSR look-ups; marks from config/fig4_params.json if given
ringColour = struct('UNI1D', style.uni, 'UNIw2D', style.uni, 'DSRw2D', style.dsr);
if ~isfield(ringColour, key)
    return
end
if iscell(marks)
    marks = [marks{:}];
end
regionMarks = marks(strcmp({marks.lookup}, key) & [marks.region] == iRegion);
if ~isempty(regionMarks)
    for mark = regionMarks(:)'
        centre        = region.toPixel(mark.centre(1), mark.centre(2));
        ellipseWidth  = 2 * mark.radius(1) / region.voxel(1);
        ellipseHeight = 2 * mark.radius(2) / region.voxel(2);
        draw_ellipse(ax, centre, ellipseWidth, ellipseHeight, ringColour.(key));
    end
    return
end
% automatic ring: densest disagreement with ATR (> 0.08 s^-1) within 3 mm, in CSF/GM (region 1) or WM (region 2)
atrMap = region.crop.ATR1D;
if iRegion == 1
    tissueMask = atrMap < 0.9;
else
    tissueMask = atrMap >= 0.9;
end
% share of disagreeing voxels in a (2r+1)^2 box; edges excluded
errors  = double(abs(imageData - atrMap) > 0.08 & region.brain & tissueMask);
radius  = max(round(3.0 / region.voxel(1)), 1);
density = zeros(size(errors));
for shiftRows = -radius:radius
    for shiftColumns = -radius:radius
        density = density + circshift(errors, [shiftRows shiftColumns]);
    end
end
density = density / (2 * radius + 1) ^ 2;
density([1:radius, end - radius + 1:end], :) = 0;
density(:, [1:radius, end - radius + 1:end]) = 0;
[peak, ~]       = max(density(:));
[rows, columns] = find(density == peak);
[~, first]      = min((rows - 1) * size(density, 2) + columns);        % first in row-major order, as numpy argmax
if peak > 0.15
    draw_ellipse(ax, [columns(first), rows(first)], 2 * 1.7 * radius, 2 * 1.7 * radius, ringColour.(key));
end
end

function draw_ellipse(ax, centre, ellipseWidth, ellipseHeight, colour)
% Ellipse in the contrast colour with a thin white inner ring.
rectangle(ax, 'Position', [centre(1) - ellipseWidth / 2, centre(2) - ellipseHeight / 2, ellipseWidth, ...
    ellipseHeight], 'Curvature', [1 1], ...
    'EdgeColor', colour, 'LineWidth', 1.3);
rectangle(ax, 'Position', [centre(1) - (ellipseWidth - 1.1) / 2, centre(2) - (ellipseHeight - 1.1) / 2, ...
    ellipseWidth - 1.1, ellipseHeight - 1.1], ...
    'Curvature', [1 1], 'EdgeColor', 'w', 'LineWidth', 0.5);
end

function grey_bar(fig, position, greyRange)
% Horizontal grey-scale colour bar with numbers at both end points.
axBar = axes(fig, 'Units', 'normalized', 'Position', position);
hold(axBar, 'on');
note.fig.colour_strip(axBar, gray(256), linspace(greyRange(1), greyRange(2), 257)', 'Orientation', 'horizontal');
% ticks at both ends and at multiples of 0.5 not too close to them
low        = greyRange(1);
high       = greyRange(2);
ticks      = unique([low, high, 0:0.5:high - 1e-9]);
ticks      = ticks(ticks == low | ticks == high | (ticks > low + 0.15 & ticks < high - 0.15));
tickLength = [2.5 2.5] / (position(3) * fig.Position(3) * 72);   % 2.5 pt in units of the bar length
set(axBar, 'XLim', greyRange, 'YLim', [0 1], 'YTick', [], 'XTick', ticks, 'TickDir', 'out', 'LineWidth', 0.5, ...
    'FontSize', 6.5, 'TickLabelInterpreter', 'latex', 'Box', 'off', 'TickLength', tickLength, 'Layer', 'top');
note.fig.draw_frame(axBar, 'LineWidth', 0.5, 'Colour', 'k');
axBar.XTickLabel = arrayfun(@(tick) sprintf('$%.1f$', tick), ticks, 'UniformOutput', false);
xlabel(axBar, '$R_1$ [s$^{-1}$]', 'FontSize', 7, 'Interpreter', 'latex');
end

function banded_bar(fig, position, colours, vMax)
% Vertical colour bar of the banded batlow scale, the last label marked >= vMax.
axBar = axes(fig, 'Units', 'normalized', 'Position', position);
hold(axBar, 'on');
note.fig.colour_strip(axBar, colours, linspace(0, vMax, size(colours, 1) + 1)', 'Orientation', 'vertical');
% ticks every 0.3 s^-1; the last label reads >= vMax
ticks       = 0:0.3:vMax;
labels      = arrayfun(@(tick) sprintf('$%.1f$', tick), ticks, 'UniformOutput', false);
labels{end} = sprintf('$\\geq$%.1f', vMax);
set(axBar, 'YDir', 'normal', 'XLim', [0 1], 'YLim', [0 vMax], 'XTick', [], 'YTick', ticks, 'YTickLabel', labels, ...
    'YAxisLocation', 'right', 'TickDir', 'out', 'LineWidth', 0.5, 'FontSize', 6.5, 'TickLabelInterpreter', 'latex', ...
    'Box', 'off', 'TickLength', [2.5 2.5] / (position(4) * fig.Position(4) * 72), 'Layer', 'top');
% left and bottom edges (ticks on the right)
plot(axBar, [1 0 0], [0 0 vMax], 'k-', 'LineWidth', 0.5, 'Clipping', 'off');
plot(axBar, [0 1], [vMax vMax], 'k-', 'LineWidth', 0.5, 'Clipping', 'off');
ylabel(axBar, '$R_1$ [s$^{-1}$]', 'FontSize', 7, 'Interpreter', 'latex');
end
