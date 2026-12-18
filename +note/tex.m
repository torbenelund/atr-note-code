classdef tex
%TEX LaTeX output of the ATR paper: number keys, words, table bodies and the collected key file.
%   note.tex.num            a number (or vector) with a fixed number of decimals
%   note.tex.word           English word for a small count
%   note.tex.ordinal        ordinal of a number ('10th')
%   note.tex.write_keys     \atrset{key}{value} lines of one step
%   note.tex.write_table    body of a LaTeX table
%   note.tex.collect_keys   all key files into tex/atr_keys.tex, which the manuscript inputs
%   note.tex.read_keys      the keys of a key file
%   help note.tex.<name> gives the details of each.

% Torben Ellegaard Lund
% Copyright (C) 2026 Torben Ellegaard Lund. MIT licence, see LICENSE.

    methods (Static)

        function formatted = num(values, decimals)
        %NUM A number for the manuscript with a fixed number of decimals.
        %   formatted = note.tex.num(values)
        %   formatted = note.tex.num(values, decimals)
        %
        %   Inputs
        %     values      number or vector
        %     decimals    number of decimals (default 2); rounding is half away from zero
        %
        %   Outputs
        %     formatted   text, e.g. '0.42' for note.tex.num(0.4185, 2); the values of a vector joined with ', '

        arguments
            values double
            decimals (1, 1) double {mustBeInteger, mustBeNonnegative} = 2
        end
        parts     = arrayfun(@(value) sprintf('%.*f', decimals, round(value, decimals)), values, ...
            'UniformOutput', false);
        formatted = strjoin(parts, ', ');
        end

        function wordText = word(count)
        %WORD English word for a small count, as used in running text.
        %   wordText = note.tex.word(count)
        %
        %   Inputs
        %     count      non-negative integer
        %
        %   Outputs
        %     wordText   the word for 0-20 (note.tex.word(11) gives 'eleven'), the digits above

        arguments
            count (1, 1) double {mustBeInteger, mustBeNonnegative}
        end
        words = {'zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten', 'eleven', ...
            'twelve', 'thirteen', 'fourteen', 'fifteen', 'sixteen', 'seventeen', 'eighteen', 'nineteen', 'twenty'};
        if count <= 20
            wordText = words{count + 1};
        else
            wordText = sprintf('%d', count);
        end
        end

        function ordinalText = ordinal(number)
        %ORDINAL Ordinal of a number, e.g. '10th', '1st', '22nd'.
        %   ordinalText = note.tex.ordinal(number)
        %
        %   Inputs
        %     number        non-negative number (a percentile)
        %
        %   Outputs
        %     ordinalText   the number followed by st, nd, rd or th

        arguments
            number (1, 1) {mustBeNumeric, mustBeNonnegative}
        end
        % th, except st/nd/rd after a last digit 1/2/3 that is not part of 11-13
        suffix = 'th';
        if mod(number, 100) < 11 || mod(number, 100) > 13
            switch mod(number, 10)
                case 1
                    suffix = 'st';
                case 2
                    suffix = 'nd';
                case 3
                    suffix = 'rd';
            end
        end
        ordinalText = sprintf('%g%s', number, suffix);
        end

        function write_keys(file, keys, source)
        %WRITE_KEYS Number keys for the manuscript as \atrset{key}{value} lines.
        %   note.tex.write_keys(file, keys, source)
        %
        %   The manuscript prints a value with \atr{key}, so every number of the text comes from this code.
        %
        %   Inputs
        %     file     name of the .tex file to write (the folder is made if needed)
        %     keys     n x 2 cell {key, value}: key of letters, digits and / . _ -; value as formatted text
        %     source   name of the step that writes the keys (in the header line of the file)
        %
        %   Example
        %     note.tex.write_keys('tex/keys_protocol_table.tex', {'folds/countword', 'eleven'}, 'protocol_table');

        arguments
            file (1, :) char
            keys (:, 2) cell
            source (1, :) char
        end
        make_folder(file);

        % --- header (source and date), then one \atrset line per key ---
        texLines    = cell(size(keys, 1) + 2, 1);
        texLines{1} = header_line(source);
        texLines{2} = '%';
        for iKey = 1:size(keys, 1)
            if ~isempty(regexp(keys{iKey, 1}, '[^A-Za-z0-9/._-]', 'once'))
                error('note:tex', 'Invalid key "%s".', keys{iKey, 1});
            end
            texLines{iKey + 2} = sprintf('\\atrset{%s}{%s}', keys{iKey, 1}, keys{iKey, 2});
        end
        writelines(string(texLines), file);
        end

        function write_table(file, rows, source)
        %WRITE_TABLE Body of a LaTeX table (the manuscript keeps caption, header and rules).
        %   note.tex.write_table(file, rows, source)
        %
        %   Inputs
        %     file     name of the .tex file to write (the folder is made if needed); the manuscript \inputs it
        %     rows     cell of text, one table row each without the trailing \\; '\midrule' is written as it is
        %     source   name of the step that writes the table (in the header line of the file)

        arguments
            file (1, :) char
            rows cell
            source (1, :) char
        end
        make_folder(file);

        % --- header, then the rows; every row but \midrule ends with \\ ---
        texLines    = cell(numel(rows) + 1, 1);
        texLines{1} = header_line(source);
        for iRow = 1:numel(rows)
            if startsWith(rows{iRow}, '\midrule')
                texLines{iRow + 1} = rows{iRow};
            else
                texLines{iRow + 1} = [rows{iRow} ' \\'];
            end
        end
        writelines(string(texLines), file);
        end

        function file = collect_keys(config)
        %COLLECT_KEYS All key files of the steps into tex/atr_keys.tex, which the manuscript inputs.
        %   file = note.tex.collect_keys(config)
        %
        %   Reads <work>/tex/keys_*.tex; a key defined in two files is an error. The manuscript loads the result
        %   after atr_keys_macros.tex (\atrset, \atr).
        %
        %   Inputs
        %     config   struct of paths (note.config.setup)
        %
        %   Outputs
        %     file     name of the collected key file, <work>/tex/atr_keys.tex

        arguments
            config (1, 1) struct
        end
        texFolder = fullfile(config.work, 'tex');
        files     = dir(fullfile(texFolder, 'keys_*.tex'));
        texLines  = {sprintf('%% Generated by collect_keys on %s from %d key files. Do not edit.', ...
            char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), numel(files))};

        % --- every \atrset line of every file, with the file it came from; seen maps each key to its file, so a
        %     key defined twice is an error ---
        seen = containers.Map();
        for entry = files'
            content           = readlines(fullfile(entry.folder, entry.name));
            texLines{end + 1} = sprintf('%% --- %s', entry.name); %#ok<AGROW>
            for iLine = 1:numel(content)
                % the key of an \atrset{key}{value} line; other lines are skipped
                key = regexp(content(iLine), '^\\atrset\{([^}]*)\}', 'tokens', 'once');
                if isempty(key)
                    continue
                end
                key = char(key{1});
                if isKey(seen, key)
                    error('note:keys', 'Key "%s" is defined in %s and %s.', key, seen(key), entry.name);
                end
                seen(key)         = entry.name;
                texLines{end + 1} = char(content(iLine)); %#ok<AGROW>
            end
        end
        file = fullfile(texFolder, 'atr_keys.tex');
        writelines(string(texLines(:)), file);
        end

        function keySet = read_keys(file)
        %READ_KEYS The keys of a key file (\atrset{key}{value} lines).
        %   keySet = note.tex.read_keys(file)
        %
        %   Inputs
        %     file     name of a .tex file of \atrset lines
        %
        %   Outputs
        %     keySet   struct with .keys (cell of key names, in file order) and .map (containers.Map key -> value
        %              text, as printed in the paper)

        arguments
            file {mustBeTextScalar}
        end
        fileLines   = readlines(file);
        tokens      = regexp(fileLines, '^\\atrset\{([^}]*)\}\{(.*)\}\s*$', 'tokens', 'once');
        tokens      = tokens(~cellfun(@isempty, tokens));
        keySet.keys = cellfun(@(token) char(token(1)), tokens, 'UniformOutput', false);
        keySet.map  = containers.Map(keySet.keys, cellfun(@(token) char(token(2)), tokens, 'UniformOutput', false));
        end

    end
end

% --- local functions ---

function make_folder(file)
% Make the folder of a file if it does not exist.
outputFolder = fileparts(file);
if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end
end

function headerLine = header_line(source)
% First line of a generated .tex file: its source and date.
headerLine = sprintf('%% Generated by %s on %s. Do not edit; rerun the function instead.', source, ...
    char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')));
end
