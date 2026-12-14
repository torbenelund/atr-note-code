function config = note_setup(options)
%NOTE_SETUP Paths of the reproduction: the data set, its derivatives, the toolbox and the output folder.
%   config = note_setup('Data', bidsRoot, 'Toolbox', toolboxFolder) sets the paths once and stores them in
%   config/paths.json; later calls without arguments (as every analysis and figure function makes) read them.
%   Options
%     'Data'         root of the BIDS data set (OpenNeuro), with the complex MP2RAGE images and their sidecars
%     'Derivatives'  the atr-toolbox derivatives (default <Data>/derivatives/atr-toolbox)
%     'Toolbox'      folder of atr-toolbox (the version in requirements.json)
%     'Out'          output folder for keys, tables, figures and intermediate results (default <repo>/output)
%   config has the fields data, derivatives, toolbox, work (= Out) and repoRoot.
%
%   Example
%     config = note_setup('Data', '~/data/ds-atr-mp2rage', 'Toolbox', '~/code/atr-toolbox');
%
%   See also reproduce.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    options.Data (1, :) char        = ''
    options.Derivatives (1, :) char = ''
    options.Toolbox (1, :) char     = ''
    options.Out (1, :) char         = ''
end
repositoryRoot = fileparts(mfilename('fullpath'));
pathFile       = fullfile(repositoryRoot, 'config', 'paths.json');

% --- stored paths, overridden by the options given ---
config = struct('data', '', 'derivatives', '', 'toolbox', '', 'work', fullfile(repositoryRoot, 'output'));
if isfile(pathFile)
    config = jsondecode(fileread(pathFile));
end
% options given here replace the stored paths (as absolute paths)
given = {'Data', 'data'; 'Derivatives', 'derivatives'; 'Toolbox', 'toolbox'; 'Out', 'work'};
for k = 1:size(given, 1)
    if ~isempty(options.(given{k, 1}))
        config.(given{k, 2}) = char(java.io.File(options.(given{k, 1})).getCanonicalPath());
    end
end
% the toolbox derivatives are part of the data set by default
if isempty(config.derivatives) && ~isempty(config.data)
    config.derivatives = fullfile(config.data, 'derivatives', 'atr-toolbox');
end
if isempty(config.data) || isempty(config.toolbox)
    error('note:setup', 'Give the data set and the toolbox once: note_setup(''Data'', folder, ''Toolbox'', folder).');
end
% remember the paths for the next call
writelines(jsonencode(config, 'PrettyPrint', true), pathFile);

% --- paths: this repository and the toolbox (whose atr_setup checks MATLAB and its toolboxes) ---
addpath(repositoryRoot, fullfile(repositoryRoot, 'analysis'), fullfile(repositoryRoot, 'figures'));
if ~exist('atr_setup', 'file')
    addpath(config.toolbox);
    atr_setup();
end
config.repoRoot = repositoryRoot;

% --- output folders ---
for subject = {'results', 'tex', 'tables', 'figures'}
    if ~exist(fullfile(config.work, subject{1}), 'dir')
        mkdir(fullfile(config.work, subject{1}));
    end
end
end
