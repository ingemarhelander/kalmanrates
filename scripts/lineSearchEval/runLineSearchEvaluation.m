function result = runLineSearchEvaluation(mode, varargin)
% runLineSearchEvaluation - Utvärdering av linjesökningens parametrar (#97).
%
% Jämför Newton-polynomsökningen (line_search_main med ls_maxMethod newton)
% med olika parametervärden, och backtracking (line_search.m), på
% syntetiska testproblem. Ingen Kalman-data eller mex behövs, och
% kalmanOptimizeMain körs inte. En räknande attrapp ersätter kalmanObj
% (scripts/lineSearchEval/stubs), så kostnaden mäts i kalmanObj-körningar
% precis som i issuet.
%
% Två nivåer:
%   Linjenivå   en linjesökning per testproblem (lineSearchProblems, 18
%               st) x brusnivå x frö. Mäter andel av möjlig ökning,
%               kalmanObj-körningar, alpha = 0, alpha = 1, alpha > 1 m.m.
%   Optimering  hela loopen i kalmanOptimizeMain (SD och CG + denoise) på
%               optimizationProblems (3 st) x brus x startpunkt. Mäter
%               slutvärde, totalt antal körningar, körningar tills 99 % av
%               bästa ökningen, iterationer och tid.
%
% Bas är ls_- och ext_-raderna i kalmanOptimizeMain.config (med Newton).
% Övriga inställningar ändrar en parameter i taget (lineSearchSettings).
%
% Användning (från projektroten):
%   setupPaths; addpath scripts/lineSearchEval
%   r = runLineSearchEvaluation('quick');   % ca 2 min: 8 inställningar
%   r = runLineSearchEvaluation('full');    % ca 30-40 min: alla inställningar
%   r = runLineSearchEvaluation('line');    % bara linjenivå, alla inställningar (ca 5 min)
%
% Fler val (namn/värde):
%   'settings'   cellarray med inställningsnamn (se lineSearchSettings)
%   'lineOpts'   struct till runLineSearchBenchmark
%   'optOpts'    struct till runOptimizationBenchmark
%   'save'       true (standard): spara tabeller, figurer och .mat i
%                data/lineSearchEval_<tid>/
%   'plot'       true (standard)
%
% Ut:   result.summary.line / .lineByProblem / .opt   tabellerna
%       result.lineResults, result.optResults        alla rader
%       result.settings, result.folder

    if nargin < 1 || isempty(mode), mode = 'quick'; end
    p = inputParser;
    p.addParameter('settings', {});
    p.addParameter('lineOpts', struct());
    p.addParameter('optOpts', struct());
    p.addParameter('save', true);
    p.addParameter('plot', true);
    p.parse(varargin{:});
    args = p.Results;

    evalDir = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(evalDir));
    addpath(evalDir);
    addpath(fullfile(root, 'model'));             % readConfig
    cleanup = lineSearchEvalPaths(); %#ok<NASGU>

    switch lower(mode)
        case 'quick'
            which = 'quick';  doLine = true;  doOpt = true;
            optDefaults = struct('seeds', 1, 'noiseLevels', [0 1e-5]);
        case 'full'
            which = 'all';  doLine = true;  doOpt = true;
            optDefaults = struct();
        case 'line'
            which = 'all';  doLine = true;  doOpt = false;
            optDefaults = struct();
        case 'opt'
            which = 'all';  doLine = false;  doOpt = true;
            optDefaults = struct();
        otherwise
            error('runLineSearchEvaluation:UnknownMode', 'mode ska vara quick, full, line eller opt.');
    end
    if ~isempty(args.settings), which = args.settings; end
    settings = lineSearchSettings(which);
    optOpts = merge(optDefaults, args.optOpts);

    fprintf('Utvärdering av linjesökningen (#97), %d inställningar.\n', numel(settings));
    lineResults = [];  optResults = [];
    t = tic;
    if doLine
        fprintf('\nLinjenivå:\n');
        lineResults = runLineSearchBenchmark(settings, args.lineOpts);
    end
    if doOpt
        fprintf('\nHela optimeringen:\n');
        optResults = runOptimizationBenchmark(settings, optOpts);
    end
    fprintf('\nKlart efter %.0f s.\n', toc(t));

    summary = summarizeLineSearchEvaluation(lineResults, optResults);
    print_tables(summary);

    folder = '';
    if args.save
        folder = fullfile(root, 'data', ['lineSearchEval_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))]);
        mkdir(folder);
        save(fullfile(folder, 'lineSearchEval.mat'), 'summary', 'lineResults', 'optResults', 'settings', 'mode');
        if ~isempty(summary.line)
            writetable(summary.line, fullfile(folder, 'linje_per_installning.csv'));
            writetable(summary.lineByProblem, fullfile(folder, 'linje_gain_per_problem.csv'), 'WriteRowNames', true);
        end
        if ~isempty(summary.opt)
            writetable(summary.opt, fullfile(folder, 'optimering_per_installning.csv'));
        end
        fprintf('Sparat i %s\n', folder);
    end
    if args.plot
        plotLineSearchEvaluation(summary, folder);
    end

    result = struct('summary', summary, 'lineResults', lineResults, 'optResults', optResults, ...
                    'settings', settings, 'folder', folder);
end

function print_tables(summary)
    if ~isempty(summary.line)
        fprintf('\n=== Linjenivå, per inställning ===\n');
        disp(summary.line(:, {'setting', 'gainMean', 'gainP10', 'fracBelow90', 'evalsMean', ...
            'evalsMax', 'fracAlphaZero', 'fracWorse', 'fracAtOne', 'fracBeyondOne', 'errors'}));
    end
    if ~isempty(summary.opt)
        fprintf('\n=== Hela optimeringen, per inställning och riktning ===\n');
        disp(summary.opt(:, {'setting', 'direction', 'reachedMedian', 'evalsTo99Median', 'reached99', ...
            'evalsMean', 'evalsExtraExtMean', 'fracAlphaZero', 'fracAtOne', 'fracBeyondOne', ...
            'fracWorse', 'errors'}));
    end
end

function s = merge(a, b)
    s = a;
    names = fieldnames(b);
    for i = 1:numel(names)
        s.(names{i}) = b.(names{i});
    end
end
