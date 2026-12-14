function result = fatnav_motion(config)
%FATNAV_MOTION Head motion per subject from the FatNav motion estimates of the retroMoCoBox reconstruction.
%   result = fatnav_motion(config) takes, for every protocol of the ATR paper, the rigid transforms estimated from the
%   fat navigators (one per inversion module) and computes the RMS displacement over a sphere of radius
%   motion.sphereRadius (Jenkinson 2002; config/analysis.json) of each navigator relative to the first one. The
%   motion of a series is the mean over its navigators; that of a subject the mean over its series. The subject
%   with the least motion must be the one shown in Figure 4 (the text says so); otherwise a warning is given.
%
%   Reads:  config/protocols.json; config/analysis.json; config/fig4_params.json; derivatives/ (FatNav motion
%           estimates, desc-FatNav_motion.json) or the reconstruction's work folders
%   Writes: results/fatnav_motion.json
%
%   See also fig4_lookup_failures.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
end
% --- settings: radius of the sphere over which the RMS displacement is averaged ---
parameters = note.io.analysis_config(config);
radius     = parameters.motion.sphereRadius;
subjects   = {'sub-01', 'sub-02', 'sub-03'};
sessions   = {'ses-1', {'A900', 'B900', 'C900'}; 'ses-2', {'A600', 'B600', 'C600'}};
result     = struct('subject', {}, 'protocol', {}, 'meanRMS', {}, 'maxRMS', {});
% RMS displacement of every FatNav navigator of every series
for subject = subjects
    for iSession = 1:size(sessions, 1)
        protocols = note.io.protocols(config, sessions{iSession, 1});
        for name = sessions{iSession, 2}
            protocol   = protocols(strcmp({protocols.name}, name{1}));
            transforms = motion_transforms(config, subject{1}, protocol);
            rms        = zeros(1, size(transforms, 3));
            for k = 1:size(transforms, 3)
                % relative to the first navigator
                relativeTransform = transforms(:, :, k) / transforms(:, :, 1) - eye(4);
                linearPart        = relativeTransform(1:3, 1:3);
                translation       = relativeTransform(1:3, 4);
                % RMS displacement over a sphere of radius r: r^2/5 trace(A'A) + |t|^2 (Jenkinson 1999)
                rms(k) = sqrt(radius ^ 2 / 5 * trace(linearPart' * linearPart) + translation' * translation);
            end
            result(end + 1) = struct('subject', subject{1}, 'protocol', name{1}, 'meanRMS', mean(rms), ...
                'maxRMS', max(rms)); %#ok<AGROW>
        end
    end
end
% the text calls the Figure 4 subject the one with the least head motion: check it
perSubject = cellfun(@(iSession) mean([result(strcmp({result.subject}, iSession)).meanRMS]), subjects);
[~, least] = min(perSubject);
fig4       = jsondecode(fileread(fullfile(config.repoRoot, 'config', 'fig4_params.json')));
if ~strcmp(subjects{least}, fig4.subject)
    warning('atr:motion', 'The subject with the least motion is %s, but Figure 4 shows %s.', subjects{least}, ...
        fig4.subject);
end
% JSON with the motion of every series and the mean per subject
summary = struct('series', result, 'subjects', {subjects}, 'meanRMSPerSubject', perSubject, ...
    'leastSubject', subjects{least});
writelines(jsonencode(summary, 'PrettyPrint', true), fullfile(config.work, 'results', 'fatnav_motion.json'));
result = summary;
end

function transforms = motion_transforms(config, subject, protocol)
% FatNav transforms (4 x 4 x navigators) of the series, from the derivatives of the data set.
file = fullfile(config.derivatives, subject, protocol.ses, 'anat', ...
    sprintf('%s_%s_acq-%s_desc-FatNav_motion.json', subject, protocol.ses, protocol.name));
data = jsondecode(fileread(file));
% navigators along the third dimension
transforms = permute(data.mats, [2 3 1]);
end
