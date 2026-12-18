classdef data
%DATA Files of the data set and its derivatives, and the model look-up table of a series.
%   note.data.read            read a NIfTI image as single, with its scaling
%   note.data.derivative      file name of an atr-toolbox derivative map of a series
%   note.data.tissue_file     file name of an SPM tissue map of a series
%   note.data.tissue_maps     SPM tissue probabilities (GM, WM, CSF) of a series
%   note.data.recon_files     complex INV1/INV2 images of a series and the acquisition facts of its sidecars
%   note.data.lookup_table    model look-up table of a series (B1+ = 1, eta of the analysis)
%   note.data.tissue_ranges   R1 ranges of CSF, GM and WM written by note.numbers.tissue_r1_ranges
%   help note.data.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function [imageData, info] = read(file)
        %READ Read a NIfTI image as single, with the header scaling applied (atr.io.read_image).
        %   [imageData, info] = note.data.read(file)
        %
        %   Inputs
        %     file        NIfTI file name (.nii or .nii.gz)
        %
        %   Outputs
        %     imageData   3-D array (single) of scl_slope * data + scl_inter; SPM's tissue maps (uint8, slope 1/255)
        %                 come out as probabilities
        %     info        niftiinfo header of the file

        arguments
            file {mustBeTextScalar}
        end
        [imageData, info] = atr.io.read_image(file, 'Class', 'single');
        end

        function file = derivative(config, subject, protocol, desc, options)
        %DERIVATIVE File name of an atr-toolbox derivative map of a series (BIDS names).
        %   file = note.data.derivative(config, subject, protocol, desc)
        %   file = note.data.derivative(config, subject, protocol, desc, 'Suffix', suffix)
        %
        %   Inputs
        %     config     struct of paths (note.config.setup)
        %     subject    subject label, e.g. 'sub-02'
        %     protocol   protocol struct (note.config.protocol), for its name and session
        %     desc       desc entity of the map, e.g. 'ATR1D', 'ATR1DEtaR1', 'B1inMP2RAGE'
        %
        %   Options
        %     'Suffix'   BIDS suffix (default 'R1map'; e.g. 'eta', 'mask', 'TB1map')
        %
        %   Outputs
        %     file       NIfTI file name <derivatives>/<subject>/<ses>/anat/<subject>_<ses>_acq-<name>_desc-<desc>_
        %                <suffix>.nii.gz; an error if it does not exist

        arguments
            config (1, 1) struct
            subject (1, :) char
            protocol (1, 1) struct
            desc (1, :) char
            options.Suffix (1, :) char = 'R1map'
        end
        suffix = options.Suffix;

        file = fullfile(config.derivatives, subject, protocol.ses, 'anat', ...
            sprintf('%s_%s_acq-%s_desc-%s_%s.nii.gz', subject, protocol.ses, protocol.name, desc, suffix));
        if ~isfile(file)
            error('note:data', 'Derivative not found: %s', file);
        end
        end

        function file = tissue_file(config, subject, protocol, iTissue)
        %TISSUE_FILE File name of an SPM tissue map of the R1 map of a series (label-<tissue>_probseg).
        %   file = note.data.tissue_file(config, subject, protocol, iTissue)
        %
        %   Inputs
        %     config     struct of paths (note.config.setup)
        %     subject    subject label, e.g. 'sub-02'
        %     protocol   protocol struct (note.config.protocol)
        %     iTissue    tissue class: 1 GM, 2 WM, 3 CSF (SPM's c1-c3)
        %
        %   Outputs
        %     file       NIfTI file name of the tissue probability map; an error if it does not exist

        arguments
            config (1, 1) struct
            subject {mustBeTextScalar}
            protocol (1, 1) struct
            iTissue (1, 1) double {mustBeMember(iTissue, 1:3)}
        end
        labels = {'GM', 'WM', 'CSF'};
        file   = fullfile(config.derivatives, subject, protocol.ses, 'anat', sprintf( ...
            '%s_%s_acq-%s_label-%s_probseg.nii.gz', subject, protocol.ses, protocol.name, labels{iTissue}));
        if ~isfile(file)
            error('note:data', 'Tissue map not found: %s', file);
        end
        end

        function tissueProbability = tissue_maps(config, subject, protocol)
        %TISSUE_MAPS SPM tissue probabilities of the R1 map of a series (GM, WM, CSF).
        %   tissueProbability = note.data.tissue_maps(config, subject, protocol)
        %
        %   Inputs
        %     config              struct of paths (note.config.setup)
        %     subject             subject label, e.g. 'sub-02'
        %     protocol            protocol struct (note.config.protocol)
        %
        %   Outputs
        %     tissueProbability   1 x 3 cell of 3-D arrays (single, 0-1): GM, WM, CSF (SPM classes c1-c3)

        arguments
            config (1, 1) struct
            subject {mustBeTextScalar}
            protocol (1, 1) struct
        end
        tissueProbability = cell(1, 3);
        for iTissue = 1:3
            tissueProbability{iTissue} = note.data.read(note.data.tissue_file(config, subject, protocol, iTissue));
        end
        end

        function [files, facts] = recon_files(config, subject, protocol)
        %RECON_FILES Complex INV1/INV2 images of an MP2RAGE series and the acquisition facts of its sidecars.
        %   [files, facts] = note.data.recon_files(config, subject, protocol)
        %
        %   Inputs
        %     config     struct of paths (note.config.setup)
        %     subject    subject label, e.g. 'sub-02'
        %     protocol   protocol struct (note.config.protocol)
        %
        %   Outputs
        %     files      struct of NIfTI file names: .inv1Real, .inv1Imag, .inv2Real, .inv2Imag
        %     facts      struct from the BIDS sidecars: timing [s, ms], flip angles [deg], matrix, field of view [mm],
        %                partial Fourier, GRAPPA, FatNav resolution [mm], receive channels and scan time [s]

        % --- the four images: INV1/INV2, real/imaginary parts ---

        arguments
            config (1, 1) struct
            subject {mustBeTextScalar}
            protocol (1, 1) struct
        end
        % BIDS names of the series: <stem>_part-<real|imag>_MP2RAGE.nii.gz with stem ..._acq-<protocol>_inv-<1|2>
        folder    = fullfile(config.data, subject, protocol.ses, 'anat');
        stem      = @(inversion) sprintf('%s_%s_acq-%s_inv-%d', subject, protocol.ses, protocol.name, inversion);
        imageFile = @(inversion, part) fullfile(folder, sprintf('%s_part-%s_MP2RAGE.nii.gz', stem(inversion), part));
        files     = struct('inv1Real', imageFile(1, 'real'), 'inv1Imag', imageFile(1, 'imag'), ...
            'inv2Real', imageFile(2, 'real'), 'inv2Imag', imageFile(2, 'imag'));
        if ~isfile(files.inv1Real)
            error('note:data', 'Series not found: %s', files.inv1Real);
        end

        % --- acquisition facts from the two sidecars, in the units of the analysis (ms, s, mm) ---
        sidecar1 = jsondecode(fileread(fullfile(folder, [stem(1) '_MP2RAGE.json'])));
        sidecar2 = jsondecode(fileread(fullfile(folder, [stem(2) '_MP2RAGE.json'])));
        facts    = struct('RepetitionTimePreparation_s', sidecar1.RepetitionTimePreparation, ...
            'EchoSpacing_ms', 1e3 * sidecar1.RepetitionTimeExcitation, ...
            'InversionTime_ms', 1e3 * [sidecar1.InversionTime; sidecar2.InversionTime], ...
            'FlipAngle_deg', [sidecar1.FlipAngle; sidecar2.FlipAngle], 'EchoTime_ms', 1e3 * sidecar1.EchoTime, ...
            'Matrix', sidecar1.AcquisitionMatrix(:), 'FOV_mm', sidecar1.FieldOfView_mm(:), ...
            'PartialFourier', struct('phase', 1, 'slice', sidecar1.PartialFourier), ...
            'GRAPPA', [sidecar1.ParallelReductionFactorInPlane; 1], ...
            'FatNavRes_mm', sidecar1.Reconstruction.FatNavResolution_mm, ...
            'ReceiveCoilChannels', sidecar1.ReceiveCoilChannels, 'TotalScanTime_s', sidecar1.TotalScanTime);
        end

        function lookupTable = lookup_table(config, subject, protocol)
        %LOOKUP_TABLE Model look-up table of a series (B1+ = 1, eta of the analysis) from its inv-1 sidecar.
        %   lookupTable = note.data.lookup_table(config, subject, protocol)
        %
        %   Computed with atr.model.sequence, atr.model.signal and atr.model.lookup_table on the R1 grid of the
        %   analysis (lutR1Range, lutR1Step of config/analysis.json), as the R1 maps of the data set.
        %
        %   Inputs
        %     config        struct of paths (note.config.setup)
        %     subject       subject label, e.g. 'sub-02'
        %     protocol      protocol struct (note.config.protocol)
        %
        %   Outputs
        %     lookupTable   struct: .R1 [s^-1], .UNI, .DSR, .ATR (columns over R1), .ATRValid, .ATRValidR1Range,
        %                   .ATRFoldR1, .UNIbranchR1, .invEff (eta), .B1 (1) and .MP2RAGE (sequence parameters: TR,
        %                   TRFLASH = echo spacing, TIs, NZslices = readout pulses before/after the centre,
        %                   FlipDegrees)

        arguments
            config (1, 1) struct
            subject {mustBeTextScalar}
            protocol (1, 1) struct
        end
        parameters = note.config.analysis(config);
        sequence   = atr.model.sequence(fullfile(config.data, subject, protocol.ses, 'anat', ...
            sprintf('%s_%s_acq-%s_inv-1_MP2RAGE.json', subject, protocol.ses, protocol.name)));

        % --- the table on the R1 grid and with the eta of the R1 maps ---
        R1           = (parameters.lutR1Range(1):parameters.lutR1Step:parameters.lutR1Range(2))';
        toolboxTable = atr.model.lookup_table(atr.model.signal(sequence, R1, 'Eta', parameters.eta), R1);

        % --- the fields under the names of the analysis ---
        lookupTable = struct('R1', toolboxTable.R1Vector, 'UNI', toolboxTable.UNI, 'DSR', toolboxTable.DSR, ...
            'ATR', toolboxTable.ATRVector, 'ATRValid', toolboxTable.ATRValid, ...
            'ATRValidR1Range', toolboxTable.ATRValidR1Range, 'ATRFoldR1', toolboxTable.ATRFoldR1, ...
            'UNIbranchR1', toolboxTable.UNIbranchR1, 'invEff', parameters.eta, 'B1', 1);
        lookupTable.MP2RAGE = struct('TR', sequence.TR, 'TRFLASH', sequence.ES, 'TIs', sequence.TI, ...
            'NZslices', sequence.nPart, 'FlipDegrees', sequence.FA);
        end

        function ranges = tissue_ranges(config)
        %TISSUE_RANGES R1 ranges of CSF, GM and WM (results/tissue_r1_ranges.json of note.numbers.tissue_r1_ranges).
        %   ranges = note.data.tissue_ranges(config)
        %
        %   Inputs
        %     config    struct of paths (note.config.setup)
        %
        %   Outputs
        %     ranges    struct with .CSF, .GM, .WM, each [lower upper] R1 [s^-1]: the lower and upper percentiles of
        %               config/analysis.json (tissueRange.lower, .upper; the 10th and 90th)

        arguments
            config (1, 1) struct
        end
        values     = jsondecode(fileread(fullfile(config.work, 'results', 'tissue_r1_ranges.json')));
        parameters = note.config.analysis(config);
        lowerField = sprintf('p%g', parameters.tissueRange.lower);
        upperField = sprintf('p%g', parameters.tissueRange.upper);
        for tissue = {'CSF', 'GM', 'WM'}
            ranges.(tissue{1}) = [values.(tissue{1}).(lowerField), values.(tissue{1}).(upperField)];
        end
        end

    end
end
