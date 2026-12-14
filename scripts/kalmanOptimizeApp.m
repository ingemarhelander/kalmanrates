function kalmanOptimizeApp
% Enkelt gränssnitt för att välja inställningar och starta optimeringen.

% Hitta projektmapparna utifrån var den här filen ligger.
scriptDir = fileparts(mfilename('fullpath'));
appProjectRoot = fileparts(scriptDir);

% Lägg till projektets mappar så att readConfig och övriga funktioner hittas.
setupKalmanAppPaths(appProjectRoot);

% Läs standardinställningarna från configfilen.
configPath = fullfile(scriptDir, 'kalmanOptimizeMain.config');
uiConfig = addMissingConfigValues(readConfig(configPath));

% Skapa fönstret.
fig = uifigure( ...
    'Name', 'Kalmanoptimering', ...
    'Position', [100 100 900 620]);

tabs = uitabgroup(fig, 'Position', [20 85 860 510]);
settingsTab = uitab(tabs, 'Title', 'Optimering');
dataTab = uitab(tabs, 'Title', 'Data och startpunkt');
resultsTab = uitab(tabs, 'Title', 'Resultat');

uilabel(settingsTab, ...
    'Text', 'Inställningar för Kalmanoptimering', ...
    'FontSize', 16, ...
    'FontWeight', 'bold', ...
    'Position', [25 420 420 25]);

% Inställningsfält.
uilabel(settingsTab, 'Text', 'Max iterationer', ...
    'Position', [25 370 180 22]);
maxIterField = uieditfield(settingsTab, 'numeric', ...
    'Position', [220 370 210 22], ...
    'Limits', [1 Inf], ...
    'RoundFractionalValues', 'on', ...
    'Value', uiConfig.maxIter);

uilabel(settingsTab, 'Text', 'Noisy size', ...
    'Position', [25 330 180 22]);
noisySizeField = uieditfield(settingsTab, 'numeric', ...
    'Position', [220 330 210 22], ...
    'Limits', [1 Inf], ...
    'RoundFractionalValues', 'on', ...
    'Value', uiConfig.noisy_size);

uilabel(settingsTab, 'Text', 'Mu', ...
    'Position', [25 290 180 22]);
muField = uieditfield(settingsTab, 'numeric', ...
    'Position', [220 290 210 22], ...
    'Limits', [0 Inf], ...
    'Value', uiConfig.mu);

uilabel(settingsTab, 'Text', 'Antal startpunkter', ...
    'Position', [25 250 180 22]);
numStartsField = uieditfield(settingsTab, 'numeric', ...
    'Position', [220 250 210 22], ...
    'Limits', [1 Inf], ...
    'RoundFractionalValues', 'on', ...
    'Value', uiConfig.numStarts);

uilabel(settingsTab, 'Text', 'Seed', ...
    'Position', [25 210 180 22]);
seedField = uieditfield(settingsTab, 'numeric', ...
    'Position', [220 210 210 22], ...
    'Limits', [0 Inf], ...
    'RoundFractionalValues', 'on', ...
    'Value', uiConfig.seed);

uilabel(settingsTab, 'Text', 'Startperturbation', ...
    'Position', [25 170 180 22]);
perturbationField = uieditfield(settingsTab, 'numeric', ...
    'Position', [220 170 210 22], ...
    'Limits', [0 Inf], ...
    'Value', uiConfig.startPerturbation);

uilabel(settingsTab, 'Text', 'Line search-metod', ...
    'Position', [25 130 180 22]);
lineSearchDropDown = uidropdown(settingsTab, ...
    'Items', {'polynomial', 'backtracking', 'derivative'}, ...
    'Position', [220 130 210 22], ...
    'Value', char(uiConfig.lineSearch));

% ===== DATA OCH STARTPUNKT: in-sample, out-of-sample, init/saved/data/resume =====
uilabel(dataTab, 'Text', 'Datum anges som yyyy-mm-dd. Lämna tomt för configens standard.', ...
    'Position', [25 435 780 24]);
[insampleStartField, insampleEndField] = addDatePair(dataTab, ...
    'In-sample', 380, uiConfig, 'insample_start', 'insample_end');
[oosStartField, oosEndField] = addDatePair(dataTab, ...
    'Out-of-sample', 320, uiConfig, 'out_of_sample_start', 'out_of_sample_end');
uilabel(dataTab, 'Text', 'Startpunkt', 'Position', [25 200 180 22]);
startPointDropDown = uidropdown(dataTab, ...
    'Items', {'init', 'saved', 'data', 'resume'}, ...
    'Position', [220 200 210 22], 'Value', char(uiConfig.start_point));
startPointInfoLabel = uilabel(dataTab, ...
    'Text', '', ...
    'Position', [25 125 780 55], 'WordWrap', 'on');
startPointDropDown.ValueChangedFcn = @updateStartPointInfo;
updateStartPointInfo();

% ===== RESULTATPANEL: fylls efter en avslutad optimeringskörning =====
resultTable = uitable(resultsTab, ...
    'Data', zeros(0, 5), ...
    'ColumnName', {'Startpunkt', 'Objektivvärde', 'Iterationer', ...
                   'Tid (sek)', 'Bäst'}, ...
    'Position', [25 260 800 190]);
resultSummary = uitextarea(resultsTab, ...
    'Editable', 'off', ...
    'Position', [25 25 800 215], ...
    'Value', {'Inga resultat ännu.'});

% Visar status och eventuella fel.
statusLabel = uilabel(fig, ...
    'Text', 'Inställningarna lästes från configfilen.', ...
    'Position', [25 25 570 40], ...
    'WordWrap', 'on');

% Läs in configfilen igen och återställ fälten.
uibutton(fig, 'push', ...
    'Text', 'Läs om config', ...
    'Position', [620 25 120 40], ...
    'ButtonPushedFcn', @loadConfigButtonPushed);

% Kör optimeringen med värdena som står i fälten.
runButton = uibutton(fig, 'push', ...
    'Text', 'Kör optimering', ...
    'Position', [755 25 125 40], ...
    'ButtonPushedFcn', @runButtonPushed);

% Visa senaste sparade resultat direkt, utan att behöva köra optimeringen igen.
if isfile(fullfile(appProjectRoot, 'data', 'kalmanOptimizeResult.mat'))
    displayResults();
end

    function setFieldsFromConfig()
        % Kopierar configvärdena till gränssnittets fält.
        maxIterField.Value = uiConfig.maxIter;
        noisySizeField.Value = uiConfig.noisy_size;
        muField.Value = uiConfig.mu;
        numStartsField.Value = uiConfig.numStarts;
        seedField.Value = uiConfig.seed;
        perturbationField.Value = uiConfig.startPerturbation;
        lineSearchDropDown.Value = char(uiConfig.lineSearch);
        insampleStartField.Value = char(uiConfig.insample_start);
        insampleEndField.Value = char(uiConfig.insample_end);
        oosStartField.Value = char(uiConfig.out_of_sample_start);
        oosEndField.Value = char(uiConfig.out_of_sample_end);
        startPointDropDown.Value = char(uiConfig.start_point);
        updateStartPointInfo();
    end

    function loadConfigButtonPushed(~, ~)
        % Läser in värdena från configfilen på nytt.
        try
            uiConfig = addMissingConfigValues(readConfig(configPath));
            setFieldsFromConfig();
            statusLabel.Text = 'Configfilen lästes in.';
        catch ME
            statusLabel.Text = ['Fel vid inläsning: ' ME.message];
            uialert(fig, ME.message, 'Kunde inte läsa config');
        end
    end

    function updateStartPointInfo(~, ~)
        % Förklarar det valda startpunktsalternativet.
        switch startPointDropDown.Value
            case 'init'
                startPointInfoLabel.Text = ...
                    'Init använder modellens egna startparametrar.';
            case 'saved'
                startPointInfoLabel.Text = ...
                    ['Saved använder kalmanXoptAll.mat. Kontrollera att filen ' ...
                     'bara bygger på in-sample-data för en strikt out-of-sample-utvärdering.'];
            case 'data'
                startPointInfoLabel.Text = ...
                    ['Data beräknar startvärden för varianser från ' ...
                     'optimeringsdagarna.'];
            case 'resume'
                startPointInfoLabel.Text = ...
                    ['Resume fortsätter en tidigare körning från filen som anges ' ...
                     'med resume_file i configfilen.'];
        end
    end

    function runButtonPushed(~, ~)
        % Bygg en struct av värdena i gränssnittet.
        override = struct( ...
            'maxIter', maxIterField.Value, ...
            'noisy_size', noisySizeField.Value, ...
            'mu', muField.Value, ...
            'numStarts', numStartsField.Value, ...
            'seed', seedField.Value, ...
            'startPerturbation', perturbationField.Value, ...
            'lineSearch', lineSearchDropDown.Value, ...
            'start_point', startPointDropDown.Value);

        % Tomma datumfält betyder att configfilens datum ska gälla.
        dateOverrides = { ...
            'insample_start', insampleStartField.Value; ...
            'insample_end', insampleEndField.Value; ...
            'out_of_sample_start', oosStartField.Value; ...
            'out_of_sample_end', oosEndField.Value};
        for dateIndex = 1:size(dateOverrides, 1)
            dateValue = strtrim(dateOverrides{dateIndex, 2});
            if ~isempty(dateValue)
                override.(dateOverrides{dateIndex, 1}) = dateValue;
            end
        end

        % Visa status innan den tidskrävande optimeringen startar.
        runButton.Enable = 'off';
        restoreButton = onCleanup(@() enableRunButton(runButton)); %#ok<NASGU>

        try
            % Capture one effective configuration for both build and run.
            % Blank fields retain the values currently in the config file.
            runConfig = readConfig(configPath);
            names = fieldnames(override);
            for k = 1:numel(names)
                runConfig.(names{k}) = override.(names{k});
            end
            periods = experimentPeriods(runConfig);
            if periods.hasInsample && ...
                    ~isfile(fullfile(appProjectRoot, 'data', periods.modelFile))
                if strcmpi(periods.startPoint, 'resume')
                    error('kalmanrates:MissingResumeModel', ...
                        ['För resume behövs den ursprungliga modellen för valda perioder. ' ...
                         'Återställ modellen eller välj en annan startpunkt för att bygga en ny.']);
                end
                periodText = sprintf('In-sample: %s till %s.', ...
                    datestr(periods.insampleStart, 'yyyy-mm-dd'), ...
                    datestr(periods.insampleEnd, 'yyyy-mm-dd'));
                if ~isempty(periods.outOfSampleStart)
                    endText = 'sista tillgängliga dagen';
                    if ~isempty(periods.outOfSampleEnd)
                        endText = datestr(periods.outOfSampleEnd, 'yyyy-mm-dd');
                    end
                    periodText = sprintf('%s\nOut-of-sample: %s till %s.', ...
                        periodText, datestr(periods.outOfSampleStart, 'yyyy-mm-dd'), endText);
                end
                message = sprintf([ ...
                    'Det saknas en modell för valda perioder.\n\n%s\n\n' ...
                    'Vill du bygga modellen och sedan köra optimeringen? Bygget kan ta en stund.'], ...
                    periodText);
                choice = uiconfirm(fig, message, 'Ny modell behövs', ...
                    'Options', {'Bygg modell och kör', 'Avbryt'}, ...
                    'DefaultOption', 2, 'CancelOption', 2);
                if ~strcmp(choice, 'Bygg modell och kör')
                    statusLabel.Text = 'Körningen avbröts. Ingen modell byggdes.';
                    return;
                end
                statusLabel.Text = 'Bygger modell för valda perioder. Se Command Window för utskrifter.';
                drawnow;
                buildKalmanModelFromApp(scriptDir, runConfig);
            end
            statusLabel.Text = 'Optimeringen körs. Se Command Window för utskrifter.';
            drawnow;
            runKalmanMainFromApp(scriptDir, runConfig);
            displayResults();
            statusLabel.Text = 'Körningen är klar. Resultat visas under fliken Resultat.';
        catch ME
            statusLabel.Text = ['Körningen misslyckades: ' ME.message];
            uialert(fig, ME.message, 'Fel vid optimering');
        end

    end

    function displayResults()
        % Läs den sparade sammanfattningen och visa värden per startpunkt.
        resultPath = fullfile(appProjectRoot, 'data', 'kalmanOptimizeResult.mat');
        saved = load(resultPath, 'history', 'runs');
        h = saved.history;
        objectives = h.runObjectives(:);
        runRecords = saved.runs;
        runNumbers = (1:numel(objectives))';
        iterations = arrayfun(@(r) r.iterations, runRecords(:));
        if isfield(runRecords, 'elapsedSeconds')
            runTimes = arrayfun(@(r) r.elapsedSeconds, runRecords(:));
        else
            runTimes = nan(size(runNumbers)); % Äldre resultat sparade ingen körtid per startpunkt.
        end
        if isfield(runRecords, 'stopReason')
            stopReasons = {runRecords.stopReason};
            statusText = sprintf('Status: %d konvergerade, %d nådde max iterationer, %d avstannade.', ...
                sum(strcmp(stopReasons, 'converged')), ...
                sum(strcmp(stopReasons, 'max_iterations')), ...
                sum(strcmp(stopReasons, 'stalled')));
            invalidCount = sum(strcmp(stopReasons, 'invalid_start'));
            if invalidCount > 0
                statusText = sprintf('%s %d ogiltiga startpunkter.', statusText, invalidCount);
            end
        else
            statusText = 'Status: körningen slutfördes (äldre resultat saknar stopporsak).';
        end
        isBest = runNumbers == h.bestRunIndex;
        resultTable.Data = [runNumbers, objectives, iterations, runTimes, isBest];
        lines = {statusText, ...
                 sprintf('Bästa startpunkt: %d', h.bestRunIndex), ...
                 sprintf('Bästa objektivvärde: %.8g', objectives(h.bestRunIndex)), ...
                 sprintf('Sparad resultatfil: %s', resultPath)};
        if isfield(h, 'outOfSample')
            r = h.outOfSample;
            lines{end+1} = sprintf('Out-of-sample log likelihood: %.4f', r.logLik);
            lines{end+1} = sprintf('Out-of-sample per dag: %.4f', r.perDay);
            lines{end+1} = sprintf('Out-of-sample per observation: %.4f', r.perObs);
            lines{end+1} = sprintf('Optimering log likelihood: %.4f', r.optimizeLogLik);
            lines{end+1} = sprintf('Optimering per dag: %.4f', r.optimizePerDay);
            lines{end+1} = sprintf('Optimering per observation: %.4f', r.optimizePerObs);
            lines{end+1} = sprintf('Period: %s till %s', ...
                datestr(r.outOfSampleStart, 'yyyy-mm-dd'), ...
                datestr(r.outOfSampleEnd, 'yyyy-mm-dd'));
        end
        resultSummary.Value = lines;
    end
end

function config = addMissingConfigValues(config)
% Lägger till standardvärden om någon av raderna saknas i configfilen.

defaults = struct( ...
    'maxIter', 100, ...
    'noisy_size', 3, ...
    'mu', 1e-2, ...
    'numStarts', 1, ...
    'seed', 1, ...
    'startPerturbation', 0.1, ...
    'lineSearch', 'polynomial', ...
    'insample_start', '', 'insample_end', '', ...
    'out_of_sample_start', '', 'out_of_sample_end', '', ...
    'start_point', 'init');

names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(config, names{k})
        config.(names{k}) = defaults.(names{k});
    end
end
end

function [startField, endField] = addDatePair(parent, labelText, y, config, startKey, endKey)
% Skapar två textfält för start- och slutdatum i en period.
uilabel(parent, 'Text', [labelText ' från'], 'Position', [25 y 180 22]);
startValue = char(config.(startKey));
startField = uieditfield(parent, 'text', 'Position', [220 y 210 22], ...
    'Value', startValue);
uilabel(parent, 'Text', [labelText ' till'], 'Position', [470 y 180 22]);
endValue = char(config.(endKey));
endField = uieditfield(parent, 'text', 'Position', [665 y 160 22], ...
    'Value', endValue);
end

function runKalmanMainFromApp(scriptDir, override)
% Kör huvudskriptet i en egen funktion så det kan skapa sina variabler.
kalmanOptimizeMainConfigOverride = override; %#ok<NASGU>
run(fullfile(scriptDir, 'kalmanOptimizeMain.m'));
end

function buildKalmanModelFromApp(scriptDir, override)
% Build in a separate workspace, using the same snapshot as the optimizer.
kalmanBuildModelConfigOverride = override; %#ok<NASGU>
run(fullfile(scriptDir, 'buildKalmanModel.m'));
end

function enableRunButton(button)
if isvalid(button)
    button.Enable = 'on';
end
end

function setupKalmanAppPaths(projectRootPath)
% Kör setupPaths i en egen workspace, utanför GUI:ts statiska workspace.
run(fullfile(projectRootPath, 'setupPaths.m'));
end
