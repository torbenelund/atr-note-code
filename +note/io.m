classdef io
%IO File access: data set, derivatives, results and configuration of the ATR paper.
%   Static functions, called as <package>.io.<name>(...); help <package>.io.<name> gives the details.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function parameters = analysis_config(config)
        %ANALYSIS_CONFIG Method constants from config/analysis.json.
        %   parameters = note.io.analysis_config(config) returns the struct of config/analysis.json (eta, thresholds,
        %   ranges, the nulling windows, ...). These values are also written as const/... keys for the manuscripts.
        %
        %   Reads:  config/analysis.json

        arguments
            config (1, 1) struct
        end
        parameters = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'analysis.json')));
        end

        function file = find_derivative(config, subject, protocol, desc, suffix)
        %FIND_DERIVATIVE File of a derivative map of the data set (atr-toolbox derivatives, BIDS names).
        %   file = note.io.find_derivative(config, subject, protocol, desc, suffix) returns
        %   <derivatives>/<subject>/<ses>/anat/<subject>_<ses>_acq-<name>_desc-<desc>_<suffix>.nii.gz; suffix defaults
        %   to R1map. Names used in this repository are translated: B1map -> TB1map, <map>NLMmatch -> <map>NLM.

        if nargin < 5 || isempty(suffix)
            suffix = 'R1map';
        end
        % --- names of this repository -> toolbox (BIDS) names ---
        desc = regexprep(desc, 'NLMmatch$', 'NLM');
        if strcmp(suffix, 'B1map')
            suffix = 'TB1map';
        end
        file = fullfile(config.derivatives, subject, protocol.ses, 'anat', ...
            sprintf('%s_%s_acq-%s_desc-%s_%s.nii.gz', subject, protocol.ses, protocol.name, desc, suffix));
        if ~isfile(file)
            error('note:data', 'Derivative not found: %s', file);
        end
        end

        function lookupTable = lookup_table(config, subject, protocol)
        %LUT The model look-up table of a series (B1+ = 1, eta 0.96) on the R1 grid of the analysis, from its sidecars.
        %   lookupTable = note.io.lookup_table(config, subject, protocol) returns the fields the analysis uses: R1, UNI,
        %   DSR, ATR, ATRValid, ATRValidR1Range, ATRFoldR1, UNIbranchR1, invEff, B1 and MP2RAGE (TR, TRFLASH, TIs,
        %   NZslices, FlipDegrees), computed with atr.sequence, atr.signal and atr.lookup_table of the toolbox.

        parameters = note.io.analysis_config(config);
        % sequence parameters from the INV1 sidecar of the series
        sequence = atr.sequence(fullfile(config.data, subject, protocol.ses, 'anat', ...
            sprintf('%s_%s_acq-%s_inv-1_MP2RAGE.json', subject, protocol.ses, protocol.name)));
        % --- the R1 grid and inversion efficiency of the R1 maps (as in their look-up) ---
        R1           = (parameters.lutR1Range(1):parameters.lutR1Step:parameters.lutR1Range(2))';
        toolboxTable = atr.lookup_table(atr.signal(sequence, R1, 'Eta', parameters.eta), R1);

        % --- the fields under the names of the analysis ---
        lookupTable = struct('R1', toolboxTable.R1Vector, 'UNI', toolboxTable.UNI, 'DSR', toolboxTable.DSR, 'ATR', ...
            toolboxTable.ATRVector, 'ATRValid', toolboxTable.ATRValid, ...
            'ATRValidR1Range', toolboxTable.ATRValidR1Range, 'ATRFoldR1', toolboxTable.ATRFoldR1, 'UNIbranchR1', ...
            toolboxTable.UNIbranchR1, ...
            'invEff', parameters.eta, 'B1', 1);
        lookupTable.MP2RAGE = struct('TR', sequence.TR, 'TRFLASH', sequence.ES, 'TIs', sequence.TI, 'NZslices', ...
            sequence.nPart, ...
            'FlipDegrees', sequence.FA);
        end

        function prot = protocols(config, session)
        %PROTOCOLS Protocol table from config/protocols.json.
        %   protocols = note.io.protocols(config) returns a struct array with the fields of config/protocols.json
        %   (name, ses, TR_s, ES_ms, TI_ms, FA_deg, matrix, pf_slice, colour), plus
        %   nPart = [before after] readout pulses around the k-space centre.
        %   protocols = note.io.protocols(config, 'ses-1') returns only the protocols of that session, in file order.

        data = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'protocols.json')));
        prot = data.protocols;
        if iscell(prot)
            prot = [prot{:}];
        end
        for k = 1:numel(prot)
            nPartitions   = prot(k).matrix(3);
            % partial Fourier: fewer partitions before the centre
            prot(k).nPart = nPartitions * [prot(k).pf_slice - 0.5, 0.5];
        end
        % keep the protocols of one session
        if nargin > 1
            prot = prot(strcmp({prot.ses}, session));
        end
        end

        function [imageData, info] = read_nifti(file)
        %READ_NIFTI Read a NIfTI image as single, with the header scaling applied.
        %   [imageData, info] = note.io.read_nifti(file) returns scl_slope * data + scl_inter. SPM's tissue maps c1-c3
        %   are uint8 with slope 1/255, so they must be read with this function (niftiread alone returns 0-255).

        arguments
            file (1, :) char
        end
        info      = niftiinfo(file);
        imageData = single(niftiread(info));
        % apply the scaling only when the header sets one (slope 0 means none)
        slope = info.MultiplicativeScaling;
        if slope ~= 0 && isfinite(slope) && (slope ~= 1 || info.AdditiveOffset ~= 0)
            imageData = imageData * single(slope) + single(info.AdditiveOffset);
        end
        end

        function [files, side] = recon_files(config, subject, protocol)
        %RECON_FILES Complex images (real/imaginary NIfTI) of an MP2RAGE series of the data set, and its
        %   acquisition facts.
        %   [files, side] = note.io.recon_files(config, subject, protocol) returns files.inv1Real ... files.inv2Imag
        %   and, from the BIDS sidecars, side with the timing (ms, deg), matrix, field of view, partial Fourier, GRAPPA,
        %   FatNav resolution, receive channels and scan time.

        % --- the four images: INV1/INV2, real/imaginary parts ---
        folder    = fullfile(config.data, subject, protocol.ses, 'anat');
        stem      = @(inversion) sprintf('%s_%s_acq-%s_inv-%d', subject, protocol.ses, protocol.name, inversion);
        imageFile = @(inversion, part) fullfile(folder, sprintf('%s_part-%s_MP2RAGE.nii.gz', stem(inversion), part));
        files     = struct('inv1Real', imageFile(1, 'real'), 'inv1Imag', imageFile(1, 'imag'), ...
            'inv2Real', imageFile(2, 'real'), 'inv2Imag', imageFile(2, 'imag'));
        if ~isfile(files.inv1Real)
            error('note:data', 'Series not found: %s', files.inv1Real);
        end

        % --- acquisition facts from the two sidecars ---
        s1   = jsondecode(fileread(fullfile(folder, [stem(1) '_MP2RAGE.json'])));
        s2   = jsondecode(fileread(fullfile(folder, [stem(2) '_MP2RAGE.json'])));
        side = struct('RepetitionTimePreparation_s', s1.RepetitionTimePreparation, ...
            'EchoSpacing_ms', 1e3 * s1.RepetitionTimeExcitation, ...
            'InversionTime_ms', 1e3 * [s1.InversionTime; s2.InversionTime], ...
            'FlipAngle_deg', [s1.FlipAngle; s2.FlipAngle], 'EchoTime_ms', 1e3 * s1.EchoTime, ...
            'Matrix', s1.AcquisitionMatrix(:), 'FOV_mm', s1.FieldOfView_mm(:), ...
            'PartialFourier', struct('phase', 1, 'slice', s1.PartialFourier), ...
            'GRAPPA', [s1.ParallelReductionFactorInPlane; 1], 'FatNavRes_mm', s1.Reconstruction.FatNavResolution_mm, ...
            'ReceiveCoilChannels', s1.ReceiveCoilChannels, 'TotalScanTime_s', s1.TotalScanTime);
        end

        function file = tissue_file(config, subject, protocol, class)
        %TISSUE_FILE SPM tissue map of the R1 map of a series: class 1 GM, 2 WM, 3 CSF (label-<tissue>_probseg).

        labels = {'GM', 'WM', 'CSF'};
        file   = fullfile(config.derivatives, subject, protocol.ses, 'anat', ...
            sprintf('%s_%s_acq-%s_label-%s_probseg.nii.gz', subject, protocol.ses, protocol.name, labels{class}));
        if ~isfile(file)
            error('note:data', 'Tissue map not found: %s', file);
        end
        end

        function ranges = tissue_ranges(config)
        %TISSUE_RANGES R1 ranges [lower upper] of CSF, GM and WM written by tissue_r1_ranges
        %   (results/tissue_r1_ranges.json).

        data       = jsondecode(fileread(fullfile(config.work, 'results', 'tissue_r1_ranges.json')));
        parameters = note.io.analysis_config(config);
        % the bounds are the lower and upper percentiles of config/analysis.json (10th and 90th)
        lower = sprintf('p%g', parameters.tissueRange.lower);
        upper = sprintf('p%g', parameters.tissueRange.upper);
        for name = {'CSF', 'GM', 'WM'}
            ranges.(name{1}) = [data.(name{1}).(lower), data.(name{1}).(upper)];
        end
        end

    end
end
