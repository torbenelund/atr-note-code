function result = pd_fit(config, session)
%PD_FIT Tissue proton density (GM = 1) from the radius of the signal pair, per protocol (model ME).
%   result = pd_fit(config, session) fits, for every subject and protocol of the session (A, B, C), the tissue PD of
%   GM, WM and CSF with the corrected signal model (Sa2RAGE B1+ and linear eta(R1); model ME of the companion paper).
%   Per voxel, |s| = A_rx PD |S(R1; eta, B1+)|, where |s| is the radius of the signal pair after the
%   maximum-likelihood common phase (sqrt of the largest eigenvalue of the 2 x 2 scatter matrix of (I2, I1)). With
%   q = |s| / |S_model(R1)| the fit iterates: A = smooth(q / PD_v) (normalised Gaussian in the mask, sigma 10 mm, at
%   half
%   resolution), PD_t = median(q / A) in tissue t (c_t > 0.9), PD_v = sum_t c_t PD_t / sum_t c_t, with GM = 1.
%   Figure 4 divides each voxel by the PD fitted on the other protocols of the session.
%   Model ME only (the models M0, MB and M0E belong to the companion paper).
%
%   Reads:  config/protocols.json; config/analysis.json; complex INV1/INV2 and sidecars of the data set;
%           toolbox derivatives ATR1D, ATR1DB1c, ATR1DEtaR1 + eta, B1inMP2RAGE, B1valid, GM/WM/CSF probseg
%   Writes: results/pd_fit_<session>.json
%
%   See also fig4_lookup_failures, note.util.fit_receive.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
    session (1, :) char  = 'ses-1'
end
% --- settings of the fit (smoothness of the receive field, iterations, voxel limits) ---
parameters    = note.io.analysis_config(config);
fitParameters = parameters.pdFit;
subjects      = {'sub-01', 'sub-02', 'sub-03'};
names         = struct('ses_1', {{'A900', 'B900', 'C900'}}, 'ses_2', {{'A600', 'B600', 'C600'}});
protocols     = note.io.protocols(config, session);
read          = @(file) double(note.io.read_nifti(file));
result        = struct();
% per subject and protocol: fit tissue PD and a smooth receive field to the INV1/INV2 magnitudes
for subject = subjects
    for name = names.(matlab.lang.makeValidName(session))
        protocol         = protocols(strcmp({protocols.name}, name{1}));
        % sequence parameters of the series as the model uses them
        sequenceParameters = note.io.lookup_table(config, subject{1}, protocol).MP2RAGE;
        recon              = note.io.recon_files(config, subject{1}, protocol);
        % complex INV1 and INV2 images of the data set
        I1 = complex(read(recon.inv1Real), read(recon.inv1Imag));
        I2 = complex(read(recon.inv2Real), read(recon.inv2Imag));
        magnitude1Squared = abs(I1) .^ 2;
        magnitude2Squared = abs(I2) .^ 2;
        % magnitude of the INV1/INV2 pair after removing their common phase (largest eigenvalue of their 2 x 2
        % Gram matrix)
        magnitude = sqrt(0.5 * (magnitude1Squared + magnitude2Squared) + 0.5 * sqrt((magnitude2Squared ...
            - magnitude1Squared) .^ 2 + 4 * real(conj(I1) .* I2) .^ 2));
        clear I1 I2 magnitude1Squared magnitude2Squared
        % tissue probabilities c1-c3 (R1 segmentation of the toolbox)
        tissueProbability = cell(1, 3);
        for n = 1:3
            tissueProbability{n} = read(note.io.tissue_file(config, subject{1}, protocol, n));
        end
        % R1 with B1+ and eta(R1) (ATR*) and its eta map; R1 of models M0 and MB only for the mask
        R1   = read(note.io.find_derivative(config, subject{1}, protocol, 'ATR1DEtaR1'));
        eta  = read(note.io.find_derivative(config, subject{1}, protocol, 'ATR1DEtaR1', 'eta'));
        R1M0 = read(note.io.find_derivative(config, subject{1}, protocol, 'ATR1D'));
        R1MB = read(note.io.find_derivative(config, subject{1}, protocol, 'ATR1DB1c'));
        % Sa2RAGE B1+ in the MP2RAGE grid, and where it is valid
        B1      = read(note.io.find_derivative(config, subject{1}, protocol, 'B1inMP2RAGE', 'B1map'));
        B1Valid = read(note.io.find_derivative(config, subject{1}, protocol, 'B1valid', 'mask')) > 0.5;
        % voxels used: brain, valid B1+ above minB1, a signal, and R1 above minR1 in all three models
        mask    = (tissueProbability{1} + tissueProbability{2} + tissueProbability{3}) > parameters.brainThreshold ...
            & B1Valid & B1 > fitParameters.minB1 & magnitude > 0 & ...
            R1 > fitParameters.minR1 & R1M0 > fitParameters.minR1 & R1MB > fitParameters.minR1;
        clear R1M0 R1MB
        index = find(mask);
        info  = niftiinfo(recon.inv1Real);
        % Gaussian width of the receive field in voxels
        sigmaVoxels = fitParameters.sigmaMm ./ info.PixelDimensions(1:3);
        % tissue fractions of each voxel (rows sum to 1) and the pure-tissue voxels
        weights = [tissueProbability{1}(index), tissueProbability{2}(index), tissueProbability{3}(index)];
        weights = weights ./ max(sum(weights, 2), 1e-6);
        pure    = [tissueProbability{1}(index), tissueProbability{2}(index), ...
            tissueProbability{3}(index)] > parameters.tissueThreshold;
        % model signal of INV1 and INV2 for the voxel's R1, B1+ and eta (unit PD and receive field)
        sequence      = struct('TR', sequenceParameters.TR, 'TI', sequenceParameters.TIs, 'FA', ...
            sequenceParameters.FlipDegrees, 'ES', sequenceParameters.TRFLASH, ...
            'nPart', sequenceParameters.NZslices);
        signals        = atr.signal(sequence, R1(index), 'B1', B1(index), 'Eta', eta(index));
        % q = measured / model signal = PD x receive field; fit_receive separates the two
        signalRatio              = magnitude(index) ./ vecnorm(signals, 2, 2);
        [pdTissue, receiveField] = note.util.fit_receive(signalRatio, mask, weights, pure, sigmaVoxels, ...
            fitParameters.iterations);
        % residual ratio per voxel and its 10-90 % spread in pure tissue (quality of the fit)
        ratio  = signalRatio ./ (receiveField .* (weights * pdTissue'));
        spread = arrayfun(@(iTissue) diff(note.util.percentile(ratio(pure(:, iTissue)), [10 90])), 1:3);
        % PD of WM and CSF relative to GM (pdTissue = [GM WM CSF])
        key          = matlab.lang.makeValidName(sprintf('%s_%s', subject{1}, name{1}));
        result.(key) = struct('subject', subject{1}, 'protocol', name{1}, 'PD', pdTissue, 'n', sum(pure, 1), ...
            'spread', spread);
        fprintf('%s %s: WM/GM %.3f CSF/GM %.3f\n', subject{1}, name{1}, pdTissue(2), pdTissue(3));
    end
end
% results/pd_fit_<session>.json, read by Figure 4
writelines(jsonencode(result, 'PrettyPrint', true), fullfile(config.work, 'results', sprintf('pd_fit_%s.json', ...
    session)));
end
