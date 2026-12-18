classdef config
%CONFIG Paths, method constants and protocols of the ATR paper.
%   note.config.setup       paths of the data set, its derivatives, the toolbox and the output folder
%   note.config.analysis    method constants of config/analysis.json
%   note.config.protocols   protocols of config/protocols.json, all or one session
%   note.config.protocol    one protocol, by name and session
%   note.config.study       subjects and the six series of the paper
%   help note.config.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function config = setup(options)
        %SETUP Paths of the reproduction, stored in config/paths.json for later calls.
        %   config = note.config.setup('Data', bidsRoot, 'Toolbox', toolboxFolder)
        %   config = note.config.setup(..., Name, Value)
        %   config = note.config.setup()
        %
        %   The paths given are stored in config/paths.json (not part of the repository); a call without options, as
        %   every step of reproduce makes, reads them. A new 'Data' without 'Derivatives' resets the derivatives to
        %   those of the new data set, and the output folder stays <repository>/output unless 'Out' is given.
        %
        %   Options
        %     'Data'         folder of the BIDS data set (OpenNeuro ds009211), with the complex MP2RAGE images
        %     'Derivatives'  folder of the atr-toolbox derivatives (default <Data>/derivatives/atr-toolbox)
        %     'Toolbox'      folder of atr-toolbox (the version in requirements.json)
        %     'Out'          output folder for keys, tables, figures and results (default <repository>/output)
        %
        %   Outputs
        %     config         struct of folder names: .data, .derivatives, .toolbox, .work (the output folder) and
        %                    .repoRoot (this repository)
        %
        %   Example
        %     config = note.config.setup('Data', '~/data/ds009211', 'Toolbox', '~/code/atr-toolbox');
        %
        %   See also reproduce.

        arguments
            options.Data (1, :) char        = ''
            options.Derivatives (1, :) char = ''
            options.Toolbox (1, :) char     = ''
            options.Out (1, :) char         = ''
        end
        repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
        pathFile       = fullfile(repositoryRoot, 'config', 'paths.json');

        % --- stored paths of an earlier call ---
        config = struct('data', '', 'derivatives', '', 'toolbox', '', 'work', fullfile(repositoryRoot, 'output'));
        if isfile(pathFile)
            config = jsondecode(fileread(pathFile));
        end

        % --- a new data set brings its own derivatives and the default output folder (unless they are given too) ---
        if ~isempty(options.Data) && isempty(options.Derivatives)
            config.derivatives = '';
        end
        if ~isempty(options.Data) && isempty(options.Out)
            config.work = fullfile(repositoryRoot, 'output');
        end

        % --- the options given replace the stored paths, as absolute paths ---
        given = {'Data', 'data'; 'Derivatives', 'derivatives'; 'Toolbox', 'toolbox'; 'Out', 'work'};
        for iOption = 1:size(given, 1)
            if ~isempty(options.(given{iOption, 1}))
                config.(given{iOption, 2}) = absolute_path(options.(given{iOption, 1}));
            end
        end

        % --- the toolbox derivatives are part of the data set by default ---
        if isempty(config.derivatives) && ~isempty(config.data)
            config.derivatives = fullfile(config.data, 'derivatives', 'atr-toolbox');
        end
        if isempty(config.data) || isempty(config.toolbox)
            error('note:setup', ['Give the data set and the toolbox once: ' ...
                'note.config.setup(''Data'', folder, ''Toolbox'', folder).']);
        end
        writelines(jsonencode(config, 'PrettyPrint', true), pathFile);

        % --- the toolbox on the path (its atr_setup checks MATLAB and its toolboxes) ---
        addpath(repositoryRoot, fullfile(repositoryRoot, 'figures'));
        if ~exist('atr_setup', 'file')
            addpath(config.toolbox);
            atr_setup();
        end
        config.repoRoot = repositoryRoot;

        % --- output folders ---
        for folder = {'results', 'tex', 'tables', 'figures'}
            if ~exist(fullfile(config.work, folder{1}), 'dir')
                mkdir(fullfile(config.work, folder{1}));
            end
        end
        end

        function parameters = analysis(config)
        %ANALYSIS Method constants of the paper from config/analysis.json.
        %   parameters = note.config.analysis(config)
        %
        %   Inputs
        %     config       struct of paths (note.config.setup)
        %
        %   Outputs
        %     parameters   struct of config/analysis.json: eta, tissue thresholds, R1 grids, the nulling windows, the
        %                  PD fit and more (note.numbers.constants writes the quoted ones as const/... keys)

        arguments
            config (1, 1) struct
        end
        parameters = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'analysis.json')));
        end

        function protocols = protocols(config, options)
        %PROTOCOLS Protocols of config/protocols.json, all or those of one session.
        %   protocols = note.config.protocols(config)
        %   protocols = note.config.protocols(config, 'Session', session)
        %
        %   Inputs
        %     config      struct of paths (note.config.setup)
        %
        %   Options
        %     'Session'   session label, e.g. 'ses-1' (default: all sessions)
        %
        %   Outputs
        %     protocols   struct array, in file order, of name, ses, TR_s, ES_ms, TI_ms, FA_deg, matrix, pf_slice,
        %                 colour, and nPart = [before after], the readout pulses around the k-space centre

        arguments
            config (1, 1) struct
            options.Session (1, :) char = ''
        end
        session = options.Session;

        data      = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'protocols.json')));
        protocols = data.protocols;
        if iscell(protocols)
            protocols = [protocols{:}];
        end

        % --- readout pulses before and after the k-space centre (partial Fourier: fewer before) ---
        for iProtocol = 1:numel(protocols)
            nPartitions                = protocols(iProtocol).matrix(3);
            protocols(iProtocol).nPart = nPartitions * [protocols(iProtocol).pf_slice - 0.5, 0.5];
        end

        % --- only one session ---
        if ~isempty(session)
            protocols = protocols(strcmp({protocols.ses}, session));
        end
        end

        function protocol = protocol(config, name, session)
        %PROTOCOL One protocol of config/protocols.json, by name and session.
        %   protocol = note.config.protocol(config, name, session)
        %
        %   Inputs
        %     config     struct of paths (note.config.setup)
        %     name       protocol name, e.g. 'A900'
        %     session    session label, e.g. 'ses-1' (a protocol name can occur in several sessions)
        %
        %   Outputs
        %     protocol   struct of the protocol, as note.config.protocols gives it

        arguments
            config (1, 1) struct
            name {mustBeTextScalar}
            session {mustBeTextScalar}
        end
        protocols = note.config.protocols(config, 'Session', session);
        protocol  = protocols(strcmp({protocols.name}, name));
        if numel(protocol) ~= 1
            error('note:config', 'Protocol %s is not (once) in session %s.', name, session);
        end
        end

        function study = study(config)
        %STUDY Subjects and the series of the paper, from config/protocols.json.
        %   study = note.config.study(config)
        %
        %   Inputs
        %     config    struct of paths (note.config.setup)
        %
        %   Outputs
        %     study     struct with .subjects (cell of subject labels) and .sessions (n x 2 cell: session label and
        %               the cell of protocol names of the paper in that session), e.g. {'ses-1', {'A900', ...}}

        arguments
            config (1, 1) struct
        end
        data           = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'protocols.json')));
        study.subjects = data.subjects(:)';
        sessionFields  = fieldnames(data.paperSeries);
        study.sessions = cell(numel(sessionFields), 2);
        for iSession = 1:numel(sessionFields)
            study.sessions{iSession, 1} = strrep(sessionFields{iSession}, '_', '-');
            study.sessions{iSession, 2} = data.paperSeries.(sessionFields{iSession})(:)';
        end
        end

    end
end

% =====================================================================================================================

function pathName = absolute_path(pathName)
% Absolute path, with a leading ~ for the home folder.
if startsWith(pathName, '~')
    pathName = [getenv('HOME') pathName(2:end)];
end
pathName = char(java.io.File(pathName).getCanonicalPath());
end
