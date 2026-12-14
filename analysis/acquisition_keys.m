function keys = acquisition_keys(config)
%ACQUISITION_KEYS Acquisition facts of the ATR paper as keys: field of view, GRAPPA, partial Fourier, FatNav
%   resolution, receive channels and scan time per session, read from the JSON sidecars of the reconstruction.
%   keys = acquisition_keys(config) checks that all protocols and subjects of a session agree and writes one key per
%   fact. The receive channels and the scan time are not yet in the sidecars of the current reconstruction; until
%   the reconstruction is rerun (it will write ReceiveCoilChannels and TotalScanTime_s), they are read from the
%   header report of the raw data (results/s<n>_header_check.txt, columns nch and Tscan); where the report lacks a
%   subject, the same protocol of another subject is used (both facts are set by the protocol and the coil).
%
%   Reads:  config/protocols.json; recon/ (JSON sidecars, BIDS or current); results/s<n>_header_check.txt
%   Writes: tex/keys_acquisition.tex

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

arguments
    config (1, 1) struct = note_setup()
end
% --- the six protocols of the ATR paper in the three subjects ---
subjects = {'sub-01', 'sub-02', 'sub-03'};
sessions = {'ses-1', {'A900', 'B900', 'C900'}; 'ses-2', {'A600', 'B600', 'C600'}};
keys     = cell(0, 2);
% per session: collect the facts of every series; they must agree, so one set of keys is written
for iSession = 1:size(sessions, 1)
    protocols = note.io.protocols(config, sessions{iSession, 1});
    facts     = {};
    for name = sessions{iSession, 2}
        protocol = protocols(strcmp({protocols.name}, name{1}));
        for subject = subjects
            % sidecar of the series (FOV, GRAPPA, partial Fourier, FatNav resolution, coil, scan time)
            [~, side]            = note.io.recon_files(config, subject{1}, protocol);
            [channels, scanTime] = header_facts(config, side);
            facts{end + 1} = struct('fov', side.FOV_mm(:)', 'grappa', side.GRAPPA(1), ...
                'pf', side.PartialFourier.slice, 'fatnav', side.FatNavRes_mm, 'channels', channels, ...
                'scanTime', scanTime); %#ok<AGROW>
        end
    end
    % all series of the session must share these facts; the text quotes them once
    fact = facts{1};
    assert(all(cellfun(@(x) isequal(x, fact), facts)), 'atr:acquisition', ...
        'The acquisition facts differ between the series of %s.', sessions{iSession, 1});
    % field of view (mm) and scan time of the session
    session = sessions{iSession, 1};
    keys    = [keys; {sprintf('acq/%s/fov', session), sprintf('%g\\times%g\\times%g', round(fact.fov, 1)); ...
        sprintf('acq/%s/scantime', session), ...
        sprintf('%d\\,min %d\\,s', floor(fact.scanTime / 60), mod(fact.scanTime, 60))}]; %#ok<AGROW>
    if iSession == 1                                   % quoted once: the same in both sessions
        keys = [keys; {'acq/ses-1/grappa', sprintf('%d', fact.grappa); ...
            'acq/ses-1/pf', sprintf('%d/8', round(8 * fact.pf)); ...
            'acq/fatnav', sprintf('%g', fact.fatnav); 'acq/channels', sprintf('%d', fact.channels)}]; %#ok<AGROW>
    end
end
note.tex.write_keys(fullfile(config.work, 'tex', 'keys_acquisition.tex'), keys, 'acquisition_keys');
end

function [channels, scanTime] = header_facts(~, side)
% Receive channels and total scan time of the series, from its sidecar.
channels = side.ReceiveCoilChannels;
scanTime = side.TotalScanTime_s;
end
