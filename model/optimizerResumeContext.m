function context = optimizerResumeContext(periods, config)
% Objective identity for comparing saved observations during resume.
% Algorithm settings (iteration budget, direction, line search) may change.
% Byte fingerprints are deliberately conservative: resaving the model or
% rebuilding the MEX requires a fresh run, even if numerically equivalent.
    modelFile = dataPath(periods.modelFile);
    if isempty(periods.modelFile)
        modelFile = dataPath('kalmanDebug.mat');
        contents = whos('-file', modelFile);
        if ~any(strcmp({contents.name}, 'K'))
            modelFile = dataPath('kalmanDebugR.mat');
        end
    end
    names = {'kalmanObj', 'subsetKalmanModel', 'selectDays'};
    if contains(fileread(which('kalmanObj')), 'mexKalmanLogLikelihood')
        names{end+1} = 'mexKalmanLogLikelihood';
    end
    files = [{modelFile}, cellfun(@which, names, 'UniformOutput', false)];
    present = ~cellfun(@isempty, files);
    hashes = repmat({''}, size(files));
    hashes(present) = fileHashes(files(present));
    context = struct('version', 1, 'mu', config.mu, ...
        'insampleStart', periods.insampleStart, 'insampleEnd', periods.insampleEnd, ...
        'modelSHA256', hashes{1});
    context.objectiveSHA256 = hashes(2:end);
end

function hashes = fileHashes(files)
% Stream the file rather than loading large model/MEX files into memory.
% Use native OS tools so MATLAB does not need an optional Java runtime.
    if ispc
        literals = cellfun(@(file) ['''' strrep(file, '''', '''''') ''''], files, ...
            'UniformOutput', false);
        script = ['$ProgressPreference=''SilentlyContinue''; Get-FileHash -LiteralPath @(' ...
            strjoin(literals, ',') ') -Algorithm SHA256 | ForEach-Object { $_.Hash }'];
        encoded = matlab.net.base64encode(unicode2native(script, 'UTF-16LE'));
        command = ['powershell -NoProfile -NonInteractive -EncodedCommand ' encoded];
    else
        quoted = "'" + replace(string(files), "'", "'""'""'") + "'";
        fileArguments = join(quoted, ' ');
        if ismac
            command = "shasum -a 256 " + fileArguments;
        else
            command = "sha256sum -- " + fileArguments;
        end
    end
    [status, output] = system(command);
    hashes = regexp(strtrim(output), '(?m)^[0-9a-fA-F]{64}(?=\s|$)', 'match');
    if status ~= 0 || numel(hashes) ~= numel(files)
        error('kalmanrates:ResumeFingerprint', 'Could not fingerprint resume inputs.');
    end
    hashes = cellfun(@lower, hashes, 'UniformOutput', false);
end
