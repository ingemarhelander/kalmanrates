function results = runLineSearchBenchmark(settings, opts)
% runLineSearchBenchmark - En linjesökning per inställning och testproblem (#97).
%
% Kör varje inställning (lineSearchSettings) på varje linjeproblem
% (lineSearchProblems) med varje brusnivå och frö. Samma problem, brus och
% frö för alla inställningar, så skillnaderna beror bara på inställningen.
%
% In:   settings  struct-array från lineSearchSettings
%       opts      (valfri) struct med
%         problems     namn att köra (cellarray), standard alla
%         noiseLevels  relativa brusnivåer, standard [0 1e-3 1e-2 1e-1]
%         seeds        frön för brusnivåer > 0, standard 1:3 (utan brus: bara 1)
%         isSimple     0 (standard) eller 1 (CG-stegets enkla sökning)
%         progress     true: en rad per inställning
% Ut:   results   table, en rad per (inställning, instans):
%         setting, problem, noise, seed
%         alpha        returnerad steglängd
%         gain         (phi(alpha) - phi(0))/(phi* - phi(0)) utan brus, där
%                      phi* är bästa möjliga på [0, utökningens gräns].
%                      1 = bästa möjliga, 0 = ingen förbättring, < 0 sämre.
%         gain1        samma relativt bästa möjliga på [0, 1]
%         evals        kalmanObj-körningar (startpunkten inte medräknad)
%         alphaZero    alpha = 0 returnerades
%         improved     phi(alpha) > phi(0) utan brus
%         worse        phi(alpha) < phi(0) utan brus (ett steg som sänker F)
%         atOne        alpha = 1 (taket utan utökning)
%         beyondOne    alpha > 1 (från utökningen)
%         alphaStar    sant max (på [0, gränsen])
%         alphaErr     |alpha - alphaStar|/alphaStar
%         time         sekunder
%         reason       varför sökningen stoppade
%         error        felmeddelande ('' om inget fel)

    if nargin < 2, opts = struct(); end
    opts = fill_defaults(opts, struct('problems', {{}}, 'noiseLevels', [0 1e-3 1e-2 1e-1], ...
        'seeds', 1:3, 'isSimple', 0, 'progress', true));

    cleanup = lineSearchEvalPaths(); %#ok<NASGU>

    problems = lineSearchProblems();
    if ~isempty(opts.problems)
        unknown = setdiff(opts.problems, {problems.name});
        if ~isempty(unknown)
            error('runLineSearchBenchmark:UnknownProblem', 'Okänt problem: %s', strjoin(unknown, ', '));
        end
        problems = problems(ismember({problems.name}, opts.problems));
    end

    % Instanser: problem x brusnivå x frö (utan brus räcker ett frö)
    instances = {};
    for p = 1:numel(problems)
        for noise = opts.noiseLevels
            seeds = opts.seeds;
            if noise == 0, seeds = seeds(1); end
            for seed = seeds
                instances{end+1} = lineSearchInstance(problems(p), noise, seed); %#ok<AGROW>
            end
        end
    end

    nRows = numel(settings)*numel(instances);
    rows = cell(nRows, 1);
    r = 0;
    for s = 1:numel(settings)
        tStart = tic;
        for i = 1:numel(instances)
            r = r + 1;
            rows{r} = run_one(settings(s), instances{i}, opts.isSimple);
        end
        if opts.progress
            fprintf('  %-32s %4d sökningar, %6.1f s\n', settings(s).name, numel(instances), toc(tStart));
        end
    end
    results = struct2table([rows{:}]);
end

function row = run_one(setting, inst, isSimple)
    K = inst.K;
    [f0, g0] = kalmanObj(inst.x0, K, 0, []);     % startpunkten, räknas inte
    K.counter.reset();
    alpha = NaN;  evals = struct('reason', '');
    err = '';
    t = tic;
    try
        [alpha, evals] = call_line_search(setting, inst.x0, f0, g0, inst.d, K, isSimple);
    catch e
        err = e.message;
    end
    time = toc(t);

    phiA = NaN;
    if isfinite(alpha)
        phiA = inst.trueValue(alpha);
    end
    denom = inst.phiStar - inst.f0True;
    denom1 = inst.phiStar1 - inst.f0True;
    reason = '';
    if isfield(evals, 'reason'), reason = evals.reason; end

    row = struct( ...
        'setting', string(setting.name), 'problem', string(inst.name), ...
        'noise', inst.noiseRel, 'seed', inst.seed, ...
        'alpha', alpha, ...
        'gain', (phiA - inst.f0True)/denom, ...
        'gain1', (phiA - inst.f0True)/denom1, ...
        'evals', K.counter.n, ...
        'alphaZero', alpha == 0, ...
        'improved', phiA > inst.f0True, ...
        'worse', phiA < inst.f0True, ...
        'atOne', abs(alpha - 1) <= 1e-12, ...
        'beyondOne', alpha > 1 + 1e-12, ...
        'alphaStar', inst.alphaStar, ...
        'alphaErr', abs(alpha - inst.alphaStar)/inst.alphaStar, ...
        'time', time, ...
        'reason', string(reason), ...
        'error', string(err));
end

function [alpha, evals] = call_line_search(setting, x, f, g, d, K, isSimple)
% Utan utskrifter (backtracking skriver en rad per halvering).
    alpha = NaN;  evals = struct(); %#ok<NASGU>
    switch setting.method
        case 'polynomial'
            lsOpts = setting.lsOpts;  extOpts = setting.extOpts; %#ok<NASGU>
            evalc('[alpha, ~, ~, ~, evals] = line_search_main(x, f, g, d, K, 0, [], lsOpts, isSimple, extOpts);');
        case 'backtracking'
            evalc('[alpha, ~, ~, ~, evals] = line_search(x, f, g, d, K, 0, []);');
            evals.reason = '';
        otherwise
            error('Okänd metod: %s', setting.method);
    end
end

function opts = fill_defaults(opts, def)
    names = fieldnames(def);
    unknown = setdiff(fieldnames(opts), names);
    if ~isempty(unknown)
        error('Okänd inställning: %s', strjoin(unknown, ', '));
    end
    for i = 1:numel(names)
        if ~isfield(opts, names{i})
            opts.(names{i}) = def.(names{i});
        end
    end
end
