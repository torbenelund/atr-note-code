classdef util
%UTIL Smoothing, percentiles, turning points and the receive-field fit of the proton density.
%   Static functions, called as <package>.util.<name>(...); help <package>.util.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function output = gauss_smooth(volumeData, sigmaVoxels)
        %GAUSS_SMOOTH Separable Gaussian smoothing of a 3D volume with zero padding.
        %   output = note.util.gauss_smooth(volumeData, sigmaVoxels) convolves with a Gaussian of standard deviation
        %   sigmaVoxels (one value per dimension, in voxels), truncated at 4 sigma; outside the volume the data are
        %   zero. Divide by the smoothed mask for a normalised convolution.

        arguments
            volumeData (:, :, :) double
            sigmaVoxels (1, 3) double {mustBePositive}
        end
        output = volumeData;
        % one 1D convolution per dimension (the Gaussian is separable)
        for dimension = 1:3
            halfWidth        = ceil(4 * sigmaVoxels(dimension));
            offsets          = -halfWidth:halfWidth;
            kernel           = exp(-offsets .^ 2 / (2 * sigmaVoxels(dimension) ^ 2));
            kernel           = kernel / sum(kernel);
            shape            = ones(1, 3);
            shape(dimension) = numel(kernel);
            output           = convn(output, reshape(kernel, shape), 'same');
        end
        end

        function values = percentile(x, percents)
        %PERCENTILE Percentiles with linear interpolation between order statistics (numpy's default method).
        %   values = note.util.percentile(x, percents) uses the position (n - 1) * percents / 100 in the sorted data, as
        %   numpy.percentile; MATLAB's prctile uses a different definition, which gives slightly different values for
        %   small samples.

        % sorted data without NaN; 1-based position of each percentile
        x        = sort(double(x(:)));
        x        = x(~isnan(x));
        nValues  = numel(x);
        position = (nValues - 1) * percents(:)' / 100 + 1;
        low      = floor(position);
        high     = min(low + 1, nValues);
        % linear interpolation between the neighbouring order statistics
        values = x(low)' + (position - low) .* (x(high)' - x(low)');
        values = reshape(values, size(percents));
        end

        function index = turning_points(y)
        %TURNING_POINTS Indices where a sampled curve changes direction (UNI folds, DSR kinks).
        %   index = note.util.turning_points(y) returns the indices k (2..numel(y)-1) where the sign of diff(y)
        %   changes between k-1 -> k and k -> k+1.

        y   = y(:);
        % where the slope changes sign
        index = find(diff(sign(diff(y))) ~= 0) + 1;
        end

        function [pdTissue, receiveField] = fit_receive(signalRatio, mask, weights, pure, sigmaVoxels, iterations)
        %FIT_RECEIVE Tissue PD (GM = 1) and a smooth receive field from the radius ratio q = |s| / |S_model(R1)|.
        %   [pdTissue, receiveField] = note.util.fit_receive(signalRatio, mask, weights, pure, sigmaVoxels, iterations)
        %   with signalRatio, weights (n x 3, tissue fractions normalised to sum 1) and pure (n x 3 logical, c_t >
        %   threshold) for the n voxels of mask (in find order) iterates A = smooth(signalRatio / PD_v) / smooth(mask)
        %   (Gaussian, sigmaVoxels voxels, at half resolution),
        %   PD_t = median(q / A) in the pure voxels of tissue t, PD_v = weights * PD_t, with PD_GM = 1. A is returned at
        %   the mask voxels. Shared by pd_fit (ATR paper, Figure 4) and the PD analyses of the eta paper.
        %
        %   See also pd_fit, note.util.smooth_half.

        arguments
            signalRatio (:, 1) double
            mask logical
            weights (:, 3) double
            pure (:, 3) logical
            sigmaVoxels (1, 3) double
            iterations (1, 1) double {mustBeInteger, mustBePositive}
        end
        % mask voxels, the smoothed mask (normalises the smoothing) and equal PD in all tissues to start
        index      = find(mask);
        maskSmooth = note.util.smooth_half(double(mask), sigmaVoxels);
        pdTissue   = ones(1, 3);
        for iteration = 1:iterations
            % PD of each voxel from its tissue fractions
            pdVoxel            = weights * pdTissue';
            ratioVolume        = zeros(size(mask));
            ratioVolume(index) = signalRatio ./ pdVoxel;
            % receive field: normalised smoothing of q / PD inside the mask
            receiveField = note.util.smooth_half(ratioVolume, sigmaVoxels) ./ max(maskSmooth, 1e-6);
            receiveField = receiveField(index);
            % tissue PD: median of q / A in the pure voxels, relative to GM
            pdTissue = arrayfun(@(iTissue) median(signalRatio(pure(:, iTissue)) ./ receiveField(pure(:, iTissue))), ...
                1:3);
            pdTissue = pdTissue / pdTissue(1);
        end
        end

        function output = smooth_half(volumeData, sigmaVoxels)
        %SMOOTH_HALF Gaussian smoothing at half resolution (2 x 2 x 2 block mean, smoothing, nearest upsampling).
        %   output = note.util.smooth_half(volumeData, sigmaVoxels) smooths volumeData with a Gaussian of
        %   sigmaVoxels voxels
        %   (full-resolution units), the receive field is smooth on the 10 mm scale, so this is accurate and eight times
        %   cheaper. A trailing odd slice in any dimension is left at 0.
        %
        %   See also note.util.fit_receive, note.util.gauss_smooth.

        % 2 x 2 x 2 block mean on the even part of the volume
        volumeSize = size(volumeData);
        even       = volumeSize - mod(volumeSize, 2);
        halfVolume = volumeData(1:even(1), 1:even(2), 1:even(3));
        halfVolume = reshape(halfVolume, 2, even(1) / 2, 2, even(2) / 2, 2, even(3) / 2);
        halfVolume = squeeze(mean(mean(mean(halfVolume, 1), 3), 5));
        % smooth at half resolution, then copy each value back to its 8 voxels
        halfVolume = note.util.gauss_smooth(halfVolume, sigmaVoxels / 2);
        output     = zeros(volumeSize);
        output(1:even(1), 1:even(2), 1:even(3)) = repelem(halfVolume, 2, 2, 2);
        end

    end
end
