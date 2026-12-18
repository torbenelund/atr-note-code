classdef util
%UTIL Smoothing, percentiles, turning points and the receive-field fit of the proton density.
%   note.util.gauss_smooth     separable Gaussian smoothing of a 3-D array
%   note.util.smooth_half      the same at half resolution (for the smooth receive field)
%   note.util.percentile       percentiles as numpy computes them
%   note.util.turning_points   where a sampled curve changes direction
%   note.util.fit_receive      tissue PD and a smooth receive field from the signal ratio
%   help note.util.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function smoothed = gauss_smooth(volumeData, sigmaVoxels)
        %GAUSS_SMOOTH Separable Gaussian smoothing of a 3-D array with zero padding.
        %   smoothed = note.util.gauss_smooth(volumeData, sigmaVoxels)
        %
        %   The Gaussian is truncated at 4 sigma; outside the array the data are zero, so divide by the smoothed mask
        %   for a normalised convolution.
        %
        %   Inputs
        %     volumeData    3-D array
        %     sigmaVoxels   1 x 3 standard deviation of the Gaussian [voxels], one per dimension
        %
        %   Outputs
        %     smoothed      3-D array of the size of volumeData

        arguments
            volumeData (:, :, :) double
            sigmaVoxels (1, 3) double {mustBePositive}
        end
        smoothed = volumeData;
        for dimension = 1:3
            % one 1-D convolution per dimension (the Gaussian is separable)
            halfWidth        = ceil(4 * sigmaVoxels(dimension));
            offsets          = -halfWidth:halfWidth;
            kernel           = exp(-offsets .^ 2 / (2 * sigmaVoxels(dimension) ^ 2));
            kernel           = kernel / sum(kernel);
            shape            = ones(1, 3);
            shape(dimension) = numel(kernel);
            smoothed         = convn(smoothed, reshape(kernel, shape), 'same');
        end
        end

        function smoothed = smooth_half(volumeData, sigmaVoxels)
        %SMOOTH_HALF Gaussian smoothing at half resolution: 2 x 2 x 2 block mean, smoothing, nearest upsampling.
        %   smoothed = note.util.smooth_half(volumeData, sigmaVoxels)
        %
        %   The receive field is smooth on the 10 mm scale, so this is accurate and eight times cheaper than
        %   note.util.gauss_smooth. A trailing odd slice in any dimension is left at 0.
        %
        %   Inputs
        %     volumeData    3-D array
        %     sigmaVoxels   1 x 3 standard deviation of the Gaussian [voxels of volumeData]
        %
        %   Outputs
        %     smoothed      3-D array of the size of volumeData
        %
        %   See also note.util.fit_receive.

        % --- 2 x 2 x 2 block mean on the even part of the array ---

        arguments
            volumeData {mustBeNumeric}
            sigmaVoxels (1, 3) {mustBeNumeric}
        end
        volumeSize = size(volumeData);
        evenSize   = volumeSize - mod(volumeSize, 2);
        halfVolume = volumeData(1:evenSize(1), 1:evenSize(2), 1:evenSize(3));
        halfVolume = reshape(halfVolume, 2, evenSize(1) / 2, 2, evenSize(2) / 2, 2, evenSize(3) / 2);
        halfVolume = squeeze(mean(mean(mean(halfVolume, 1), 3), 5));

        % --- smooth at half resolution, then copy each value back to its 8 voxels ---
        halfVolume = note.util.gauss_smooth(halfVolume, sigmaVoxels / 2);
        smoothed   = zeros(volumeSize);
        smoothed(1:evenSize(1), 1:evenSize(2), 1:evenSize(3)) = repelem(halfVolume, 2, 2, 2);
        end

        function values = percentile(data, percents)
        %PERCENTILE Percentiles with linear interpolation between order statistics (numpy's default method).
        %   values = note.util.percentile(data, percents)
        %
        %   Uses the position (n - 1) * percent / 100 in the sorted data, as numpy.percentile; MATLAB's prctile uses
        %   another definition, which differs slightly for small samples. NaN values are ignored.
        %
        %   Inputs
        %     data       array of values
        %     percents   array of percentiles [0-100]
        %
        %   Outputs
        %     values     array of the size of percents

        arguments
            data {mustBeNumeric}
            percents {mustBeNumeric}
        end
        sorted   = sort(double(data(:)));
        sorted   = sorted(~isnan(sorted));
        nValues  = numel(sorted);
        position = (nValues - 1) * percents(:)' / 100 + 1;
        low      = floor(position);
        high     = min(low + 1, nValues);
        values   = sorted(low)' + (position - low) .* (sorted(high)' - sorted(low)');
        values   = reshape(values, size(percents));
        end

        function index = turning_points(curve)
        %TURNING_POINTS Indices where a sampled curve changes direction (UNI folds, DSR kinks).
        %   index = note.util.turning_points(curve)
        %
        %   Inputs
        %     curve   vector of samples
        %
        %   Outputs
        %     index   column of the indices k (2 to numel(curve) - 1) where the sign of the slope differs between
        %             k - 1 -> k and k -> k + 1

        arguments
            curve {mustBeNumeric, mustBeVector}
        end
        index = find(diff(sign(diff(curve(:)))) ~= 0) + 1;
        end

        function [pdTissue, receiveField] = fit_receive(signalRatio, mask, weights, pure, options)
        %FIT_RECEIVE Tissue PD (GM = 1) and a smooth receive field from the ratio q = |s| / |S_model(R1)|.
        %   [pdTissue, receiveField] = note.util.fit_receive(signalRatio, mask, weights, pure, ...
        %       'SigmaVoxels', sigmaVoxels, 'Iterations', iterations)
        %
        %   Iterates the receive field A = smooth(q / PD_v) / smooth(mask) (note.util.smooth_half), the tissue PD
        %   PD_t = median(q / A) in the pure voxels of tissue t, and the voxel PD PD_v = weights * PD_t, with
        %   PD_GM = 1, starting from equal PD in all tissues.
        %
        %   Inputs
        %     signalRatio    n x 1 ratio q of the n mask voxels (in the order of find(mask))
        %     mask           3-D logical array of the voxels used
        %     weights        n x 3 tissue fractions (GM, WM, CSF) of the voxels, rows summing to 1
        %     pure           n x 3 logical, voxels of pure tissue (fraction above the tissue threshold)
        %
        %   Options (both required)
        %     'SigmaVoxels'  1 x 3 standard deviation of the smoothing [voxels]
        %     'Iterations'   number of iterations
        %
        %   Outputs
        %     pdTissue       1 x 3 PD of GM, WM, CSF, relative to GM
        %     receiveField   n x 1 receive field at the mask voxels
        %
        %   See also note.numbers.pd_fit.

        arguments
            signalRatio (:, 1) double
            mask logical
            weights (:, 3) double
            pure (:, 3) {mustBeA(pure, 'logical')}
            options.SigmaVoxels (1, 3) double {mustBePositive}
            options.Iterations (1, 1) double {mustBeInteger, mustBePositive}
        end
        % both options are required
        if ~isfield(options, 'SigmaVoxels') || ~isfield(options, 'Iterations')
            error('note:fit_receive', 'The options SigmaVoxels and Iterations are required.');
        end
        sigmaVoxels = options.SigmaVoxels;
        iterations  = options.Iterations;
        index      = find(mask);
        maskSmooth = note.util.smooth_half(double(mask), sigmaVoxels);
        pdTissue   = ones(1, 3);
        for iteration = 1:iterations
            % receive field: normalised smoothing of q / PD inside the mask
            pdVoxel            = weights * pdTissue';
            ratioVolume        = zeros(size(mask));
            ratioVolume(index) = signalRatio ./ pdVoxel;
            receiveField       = note.util.smooth_half(ratioVolume, sigmaVoxels) ./ max(maskSmooth, 1e-6);
            receiveField       = receiveField(index);

            % tissue PD: median of q / A in the pure voxels, relative to GM
            pdTissue = arrayfun(@(iTissue) median(signalRatio(pure(:, iTissue)) ./ receiveField(pure(:, iTissue))), ...
                1:3);
            pdTissue = pdTissue / pdTissue(1);
        end
        end

    end
end
