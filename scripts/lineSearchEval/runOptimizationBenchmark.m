function results = runOptimizationBenchmark(settings, opts)
% runOptimizationBenchmark - Hela optimeringen per inställning (#97).
%
% Kör optimeringsloopen i kalmanOptimizeMain (run_single_start) på de
% syntetiska problemen i optimizationProblems, med SD och med CG + denoise,
% för varje inställning. Samma startpunkter och brus (fast frö) för alla
% inställningar.
%
% Loopen är en kopia av run_single_start i kalmanOptimizeMain.m (commit
% 53297a0), utan sparande och plottar. Ändras loopen där måste den ändras
% här också. Det gäller även extra-anropet av extend_polynomial_fit efter
% CG-stegets linjesökning: det kör kalmanObj men resultatet används bara
% för plottar (plot_live). Dess körningar räknas separat i evalsExtraExt.
%
% In:   settings  struct-array från lineSearchSettings
%       opts      (valfri) struct med
%         problems       namn (cellarray), standard alla
%         directions     {'SD', 'CG'} (standard): SD = searchDirection SD,
%                        CG = searchDirection default (CG + denoise)
%         noiseLevels    standard [0 1e-5] (se optimizationInstance)
%         seeds          standard 1:2 (1 = problemets startpunkt)
%         maxIter        standard 30
%         mirrorMainExtension  true (standard): gör extra-anropet som main
%         configFile     config för noisy_size, mu-fria denoise-rader m.m.
%         progress       true: en rad per inställning
% Ut:   results   table, en rad per (inställning, problem, riktning, brus, frö):
%         fFinal        F utan brus i slutpunkten
%         fGap          bästa fFinal för samma instans (alla inställningar)
%                       minus fFinal. 0 = bäst, fylls i på slutet
%         gNorm         ‖g‖ utan brus i slutpunkten
%         evals         alla kalmanObj-körningar (huvudmått på kostnad)
%         evalsExtraExt varav main:s extra-utökning (bara för plottar)
%         iterations, time, stopReason
%         nSearches     antal linjesökningar
%         fracAlphaZero andel sökningar som gav alpha = 0
%         fracAtOne     andel med alpha = 1, fracBeyondOne med alpha > 1
%         fracWorse     andel tagna steg som sänkte F (utan brus)
%         trace         [kumulativa evals, F utan brus] efter varje iteration
%         searches      per linjesökning: typ, alpha, evals
%         error

    if nargin < 2, opts = struct(); end
    evalDir = fileparts(mfilename('fullpath'));
    opts = fill_defaults(opts, struct('problems', {{}}, 'directions', {{'SD', 'CG'}}, ...
        'noiseLevels', [0 1e-5], 'seeds', 1:2, 'maxIter', 30, 'mirrorMainExtension', true, ...
        'configFile', fullfile(fileparts(evalDir), 'kalmanOptimizeMain.config'), 'progress', true));

    cleanup = lineSearchEvalPaths(); %#ok<NASGU>
    config = readConfig(opts.configFile);
    weights = struct('w_xi', config.w_xi, 'wbar_xi', config.wbar_xi);

    problems = optimizationProblems();
    if ~isempty(opts.problems)
        problems = problems(ismember({problems.name}, opts.problems));
        if isempty(problems)
            error('runOptimizationBenchmark:UnknownProblem', 'Inga kända problem valda.');
        end
    end
    instances = {};
    for p = 1:numel(problems)
        for noise = opts.noiseLevels
            for seed = opts.seeds
                instances{end+1} = optimizationInstance(problems(p), noise, seed, config.startPerturbation); %#ok<AGROW>
            end
        end
    end

    rows = {};
    for s = 1:numel(settings)
        tStart = tic;
        for dIdx = 1:numel(opts.directions)
            for i = 1:numel(instances)
                rows{end+1} = run_one(settings(s), instances{i}, opts.directions{dIdx}, ...
                                      opts, config, weights); %#ok<AGROW>
            end
        end
        if opts.progress
            fprintf('  %-32s %4d optimeringar, %7.1f s\n', settings(s).name, ...
                    numel(instances)*numel(opts.directions), toc(tStart));
        end
    end
    results = struct2table([rows{:}]);

    % fGap: avstånd till bästa slutvärdet för samma instans och riktning
    key = results.problem + "|" + results.direction + "|" + string(results.noise) + "|" + string(results.seed);
    [groups, ~, idx] = unique(key);
    best = -Inf(numel(groups), 1);
    for g = 1:numel(groups)
        best(g) = max(results.fFinal(idx == g));
    end
    results.fGap = best(idx) - results.fFinal;
end

function row = run_one(setting, inst, direction, opts, config, weights)
    out = struct('fFinal', NaN, 'gNorm', NaN, 'evalsExtraExt', 0, 'iterations', 0, ...
                 'stopReason', "", 'trace', zeros(0, 2), 'searches', struct('type', {}, 'alpha', {}, 'evals', {}, 'worse', {}));
    err = '';
    inst.K.counter.reset();
    t = tic;
    try
        evalc('out = optimize(setting, inst, direction, opts, config, weights);');
    catch e
        err = e.message;
    end
    time = toc(t);

    S = out.searches;
    nS = numel(S);
    alphas = [S.alpha];
    taken = S([S.worse] >= 0);           % worse = -1: steget togs inte
    row = struct('setting', string(setting.name), 'problem', string(inst.name), ...
        'direction', string(direction), 'noise', inst.noiseRel, 'seed', inst.seed, ...
        'fFinal', out.fFinal, 'fGap', NaN, 'gNorm', out.gNorm, ...
        'evals', inst.K.counter.n, 'evalsExtraExt', out.evalsExtraExt, ...
        'iterations', out.iterations, 'time', time, 'stopReason', string(out.stopReason), ...
        'nSearches', nS, ...
        'fracAlphaZero', mean_or_nan(alphas == 0), ...
        'fracAtOne', mean_or_nan(abs(alphas - 1) <= 1e-12), ...
        'fracBeyondOne', mean_or_nan(alphas > 1 + 1e-12), ...
        'fracWorse', mean_or_nan([taken.worse] == 1), ...
        'trace', {out.trace}, 'searches', {S}, 'error', string(err));
end

function out = optimize(setting, inst, direction, opts, config, weights)
% Kopia av run_single_start i kalmanOptimizeMain.m (se huvudkommentaren).
    K = inst.K;  mu = 0;  varInd = [];      % mu ligger redan i problemets F
    xLbd = inst.xLbd;
    noisy_size = config.noisy_size;
    usePolynomial = strcmpi(setting.method, 'polynomial');
    lineSearchFcn = make_line_search(setting);

    x = inst.x0;
    [f, g] = kalmanObj(x, K, mu, varInd);
    out.searches = struct('type', {}, 'alpha', {}, 'evals', {}, 'worse', {});
    out.evalsExtraExt = 0;
    out.trace = [K.counter.n, inst.trueFun(x)];
    out.stopReason = "";
    D = [];  B = [];  evalHist = {};
    iter = 1;  stalls = 0;

    while true
        xStart = x;
        if strcmpi(direction, 'SD')
            d = find_sd_direction(x, g, xLbd, usePolynomial);
            [alpha, xNew, fNew, gNew, ~, n] = timed_search(lineSearchFcn, x, f, g, d, K, mu, varInd, 0);
            out.searches(end+1) = search_log('sd', alpha, n, worse_step(inst, x, xNew));
            [x, f, g] = deal(xNew, fNew, gNew);
        else
            [d, D] = find_search_direction(x, g, xLbd, D);
            [D, B] = store_direction(D, d, noisy_size);
            simple = size(D, 2) >= noisy_size;
            [alpha, xNew, fNew, gNew, evals, n] = timed_search(lineSearchFcn, x, f, g, d, K, mu, varInd, double(simple));

            if opts.mirrorMainExtension && isfield(evals, 'fit') && ~isempty(evals.fit)
                n0 = K.counter.n;
                extend_polynomial_fit(x, d, K, mu, varInd, evals, setting.extOpts);
                out.evalsExtraExt = out.evalsExtraExt + (K.counter.n - n0);
            end
            evalHist = store_evals(evalHist, evals, noisy_size);

            if ~simple
                out.searches(end+1) = search_log('cg', alpha, n, worse_step(inst, x, xNew));
                [x, f, g] = deal(xNew, fNew, gNew);
            else
                out.searches(end+1) = search_log('cg_enkel', alpha, n, -1);   % steget tas inte
                d_prime = denoise(x, f, g, B, evalHist, noisy_size, ...
                    K, mu, varInd, xLbd, config, weights);
                if any(d_prime)
                    [alpha, xNew, fNew, gNew, evals, n] = timed_search(lineSearchFcn, x, f, g, d_prime, K, mu, varInd, 0);
                    out.searches(end+1) = search_log('denoise', alpha, n, worse_step(inst, x, xNew));
                    [x, f, g] = deal(xNew, fNew, gNew);
                    [D, B, evalHist] = ReOrthoginalizeAndReOrganize(d_prime, D, B, evalHist, noisy_size, evals);
                end
            end
        end
        out.trace(end+1, :) = [K.counter.n, inst.trueFun(x)];

        if isequal(x, xStart)
            stalls = stalls + 1;
            if stalls >= 3
                out.stopReason = "x oförändrad 3 iterationer";
                break
            end
        else
            stalls = 0;
        end
        if norm(g) < 1e-7
            out.stopReason = "liten gradient";
            break
        elseif iter >= opts.maxIter
            out.stopReason = "maxIter";
            break
        end
        iter = iter + 1;
    end
    out.iterations = iter;
    [out.fFinal, gTrue] = inst.trueFun(x);
    out.gNorm = norm(gTrue);
end

function fcn = make_line_search(setting)
% Som select_line_search i kalmanOptimizeMain.
    switch setting.method
        case 'polynomial'
            lsOpts = setting.lsOpts;  extOpts = setting.extOpts;
            fcn = @(x, f, g, d, K, mu, varInd, isSimple) ...
                line_search_main(x, f, g, d, K, mu, varInd, lsOpts, isSimple, extOpts);
        case 'backtracking'
            fcn = @(x, f, g, d, K, mu, varInd, isSimple) line_search(x, f, g, d, K, mu, varInd);
    end
end

function [alpha, xNew, fNew, gNew, evals, n] = timed_search(fcn, x, f, g, d, K, mu, varInd, isSimple)
    n0 = K.counter.n;
    [alpha, xNew, fNew, gNew, evals] = fcn(x, f, g, d, K, mu, varInd, isSimple);
    n = K.counter.n - n0;
end

function s = search_log(type, alpha, n, worse)
    s = struct('type', type, 'alpha', alpha, 'evals', n, 'worse', worse);
end

function w = worse_step(inst, x, xNew)
% 1 om steget sänker F utan brus, annars 0.
    w = double(inst.trueFun(xNew) < inst.trueFun(x));
end

function m = mean_or_nan(v)
    if isempty(v), m = NaN; else, m = mean(v); end
end

% ---- Kopior av lokala funktioner i kalmanOptimizeMain.m -----------------

function [D, B] = store_direction(D, d, noisy_size)
    if isempty(D)
        D = d;
    else
        D = [D, d];
    end
    if size(D, 2) >= noisy_size
        B = D(:, end-noisy_size+1:end);
    else
        B = [];
    end
end

function evalHist = store_evals(evalHist, evals, noisy_size)
    evalHist{end+1} = evals;
    if numel(evalHist) > noisy_size
        evalHist = evalHist(end-noisy_size+1:end);
    end
end

function [D, B, evalHist] = ReOrthoginalizeAndReOrganize(dprime, D, B, evalHist, noisy_size, evals) %#ok<INUSL>
    n = size(D, 2);
    Dprime = zeros(size(D), 'like', D);
    Dprime(:, end) = dprime/norm(dprime);
    for k = n-1:-1:1
        d = D(:, k);
        for i = k+1:n
            d = d - (Dprime(:, i)'*d)*Dprime(:, i);
        end
        Dprime(:, k) = d/norm(d);
    end
    D = Dprime;
    B = Dprime(:, end-noisy_size+1:end);
    evalHist{end} = evals;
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
