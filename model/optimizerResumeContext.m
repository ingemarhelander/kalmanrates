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
    hashes = cell(size(files));
    for k = 1:numel(files)
        if ispc
            [status, output] = system(['certutil -hashfile "' files{k} '" SHA256']);
        else
            quoted = "'" + replace(string(files{k}), "'", "'""'""'") + "'";
            if ismac
                command = "shasum -a 256 " + quoted;
            else
                command = "sha256sum -- " + quoted;
            end
            [status, output] = system(command);
        end
        hash = regexp(strtrim(output), '(?<![0-9a-fA-F])[0-9a-fA-F]{64}(?![0-9a-fA-F])', 'match', 'once');
        if status ~= 0 || isempty(hash)
            error('kalmanrates:ResumeFingerprint', 'Could not fingerprint resume inputs.');
        end
        hashes{k} = lower(hash);
    end
end
