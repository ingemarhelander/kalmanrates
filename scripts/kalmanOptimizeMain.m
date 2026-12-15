%% 
% kalmanOptimizeMain.m
% Gradient ascent for the Kalman objective, with polynomial line search
% (line_search_main), backtracking (line_search) or backtracking with the
% derivative (line_search_derivative), chosen in the config.
% Local functions at the end of the file (requires MATLAB R2016b or later).

%% ------------------------------ Main ------------------------------------
%Timer för hela körningen
totalTimer = tic;

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
addpath(fullfile(fileparts(mfilename('fullpath')), 'functions'));
addpath(fullfile(fileparts(mfilename('fullpath')), 'line_search'));

config = readConfig(fullfile(fileparts(mfilename('fullpath')), 'kalmanOptimizeMain.config'));
if exist('kalmanOptimizeMainConfigOverride', 'var')
    if ~isstruct(kalmanOptimizeMainConfigOverride) || ...
            ~isscalar(kalmanOptimizeMainConfigOverride)
        error('kalmanrates:InvalidConfigOverride', ...
            'kalmanOptimizeMainConfigOverride must be a scalar struct.');
    end
    overrideFields = fieldnames(kalmanOptimizeMainConfigOverride);
    for overrideIdx = 1:numel(overrideFields)
        config.(overrideFields{overrideIdx}) = ...
            kalmanOptimizeMainConfigOverride.(overrideFields{overrideIdx});
    end
end
if ~isfield(config, 'searchDirection')
    config.searchDirection = 'default';
end
if ~isfield(config, 'keepAllDirections')
    config.keepAllDirections = true;
end
if ~isscalar(config.keepAllDirections) || ...
        ~(islogical(config.keepAllDirections) || ...
          (isnumeric(config.keepAllDirections) && ...
           isfinite(config.keepAllDirections) && ...
           any(config.keepAllDirections == [0, 1])))
    error('kalmanrates:InvalidKeepAllDirections', ...
          'keepAllDirections must be true or false (or 1 or 0).');
end
config.keepAllDirections = logical(config.keepAllDirections);
if isstring(config.searchDirection) && isscalar(config.searchDirection)
    config.searchDirection = char(config.searchDirection);
end
if ~ischar(config.searchDirection) || size(config.searchDirection, 1) ~= 1 || ...
        ~any(strcmpi(config.searchDirection, {'default', 'SD'}))
    error('kalmanrates:InvalidSearchDirection', ...
          'searchDirection must be ''default'' or ''SD''.');
end
weights = struct('w_xi', config.w_xi, 'wbar_xi', config.wbar_xi);

maxIter = config.maxIter; % Maximum number of iterations
mu = config.mu;
noisy_size = config.noisy_size; % Dimension of noisy subspace
plotLive = isfield(config, 'plot_live') && config.plot_live ~= 0;
% Separate window for side-by-side SD/CG/denoising line-search comparison.
if ~isfield(config, 'plot_direction_comparison')
    config.plot_direction_comparison = 0;
end
periods = experimentPeriods(config); % In-sample, optimization and out-of-sample periods

[K, varInd, xLbd, x, data, resume] = setup_problem(periods, config);
lineSearchFcn = select_line_search(config, K); % Line search method and its options

% Multistart settings; missing rows give a single run from the usual start.
if ~isfield(config, 'numStarts'), config.numStarts = 1; end
if ~isfield(config, 'seed'), config.seed = 1; end
if ~isfield(config, 'startPerturbation'), config.startPerturbation = 0.1; end
numStarts = config.numStarts;
if ~isscalar(numStarts) || numStarts < 1 || numStarts ~= floor(numStarts)
    error('numStarts must be a positive integer.');
end
if ~isscalar(config.startPerturbation) || config.startPerturbation < 0
    error('startPerturbation must be a nonnegative scalar.');
end
rng(config.seed, 'twister');

% Direction comparison table; disabled if missing from config.
if ~isfield(config, 'showDirectionTable')
    config.showDirectionTable = 0;
end

config.showDirectionTable = config.showDirectionTable ~= 0;

% start_point resume: every chosen run continues from its last point, with
% its path so far; numStarts and startPerturbation are not used.
if ~isempty(resume)
    startPoints = resume.X;
    numStarts = size(startPoints, 2);
    priorHistories = resume.histories;
    fprintf('Continuing %d run(s) from %s: %s\n', numStarts, resume.file, ...
        mat2str(resume.runIndex(:)'));
else
    startPoints = repmat(x, 1, numStarts);
    priorHistories = cell(numStarts, 1);
end
fprintf('Number of start points: %d\n', numStarts);

% The first run uses the configured start point; subsequent starts are
% multiplicatively perturbed and projected onto the configured lower bounds.
% If a perturbed point gives a non-finite objective, the perturbation is
% halved (same random direction) until the objective is finite. Resumed
% runs are not perturbed.
firstPerturbed = 2;
if ~isempty(resume), firstPerturbed = numStarts + 1; end
for k = firstPerturbed:numStarts
    z = randn(size(x));
    s = config.startPerturbation;
    for attempt = 1:20
        startPoints(:, k) = max(x .* exp(s .* z), xLbd);
        [fk, gk] = kalmanObj(startPoints(:, k), K, mu, varInd);
        if (isfinite(fk) && all(isfinite(gk))) || attempt == 20
            break;  % after 20 halvings the point is ~x; run_single_start skips it if still invalid

        end
        s = s / 2;
    end
    fprintf('Start point %d: perturbation %.3g', k, s);
    if s < config.startPerturbation
        fprintf(' (halved %d times to get a finite objective)', attempt - 1);
    end
    fprintf('\n');
end

% Progress per start point is saved after every iteration in
% data/kalmanOptimizeProgress.mat, so plots can show it before the run is done.
init_progress(numStarts, K, varInd, periods, data.resumeContext);

results = cell(numStarts, 1);
for k = 1:numStarts
    fprintf('\nStarting optimization run %d of %d\n', k, numStarts);
    results{k} = run_single_start( ...
        startPoints(:, k), K, mu, varInd, xLbd, ...
        noisy_size, maxIter, config, lineSearchFcn, weights, periods, k, plotLive, ...
        priorHistories{k});
    fprintf('Run %d final objective: %.8g (%d iterations)\n', ...
        k, results{k}.fFinal, results{k}.iterations);
end

scores = cellfun(@(r) r.fFinal, results);
if ~any(isfinite(scores))
    error('No start point gave a finite objective.');
end
fprintf('\nFinal objective per run:\n');
fprintf('  Run %2d: %.8g\n', [1:numStarts; scores(:)']);
[bestScore, bestIndex] = max(scores);
bestResult = results{bestIndex};
fprintf('\nBest objective: %.8g from run %d\n', bestScore, bestIndex);

history = bestResult.history;
if ~isempty(periods.outOfSampleStart)
    % Out-of-sample at the start and end point of every run.
    % history.xInit is the original start, also for resumed runs.
    oosRuns = struct('start', cell(numStarts, 1), 'final', cell(numStarts, 1));
    for k = 1:numStarts
        oosRuns(k).start = evaluateOutOfSample( ...
            data.K, data.times, results{k}.history.xInit, varInd, periods);
        oosRuns(k).final = evaluateOutOfSample( ...
            data.K, data.times, results{k}.xFinal, varInd, periods);
    end
    history.outOfSample = oosRuns(bestIndex).final;
    history.outOfSampleRuns = oosRuns;
    print_out_of_sample(history.outOfSample);
    print_out_of_sample_runs(oosRuns, bestIndex);
end
history.bestRunIndex = bestIndex;
history.runObjectives = scores;
% f and ||g|| per iteration for every start, for the convergence plot in plots.m
history.runs = cellfun(@(r) struct('fvals', r.history.fvals, ...
    'normOfgrads', r.history.normOfgrads), results);
save_result(bestResult.xFinal, varInd, data.K, periods, history, results, resume, data.resumeContext);
finish_progress(bestIndex);

% Timer för hela körningen
totalElapsed = toc(totalTimer);
hours = floor(totalElapsed / 3600);
minutes = floor(mod(totalElapsed, 3600) / 60);
seconds = mod(totalElapsed, 60);

fprintf('\nTotal kalmanOptimizeMain runtime: %02d:%02d:%05.2f\n', ...
    hours, minutes, seconds);

%% ------------------------------ Functions -------------------------------

function result = run_single_start(x0, K, mu, varInd, xLbd, noisy_size, ...
        maxIter, config, lineSearchFcn, weights, periods, runIndex, plotLive, ...
        priorHistory)
% priorHistory: the path so far of a resumed run ([] for a new run). Its
% last point is x0 and is retained without rewriting. The search directions
% (D, B) and evalHist are not saved, so a resumed run starts with the
% gradient as its first direction.

    %Timer för varje startpunkt
    runTimer = tic;

    x = x0;
    [f, g] = kalmanObj(x, K, mu, varInd);
    hasPriorHistory = nargin >= 14 && ~isempty(priorHistory);
    if ~hasPriorHistory
        history = init_history(x);
    else
        history = priorHistory;
    end
    if ~(isfinite(f) && all(isfinite(g)))
        % A perturbed start can give an invalid objective; skip that run.
        fprintf('Run %d: the start point gives a non-finite objective; skipped.\n', runIndex);
        save_progress(runIndex, history, x, -Inf, true);
        elapsedSeconds = toc(runTimer);
        result = struct('xInit', x0, 'xFinal', x0, 'fFinal', -Inf, 'gFinal', g, ...
            'history', history, 'evalHist', {{}}, 'iterations', 0, ...
            'elapsedSeconds', elapsedSeconds, 'stopReason', 'invalid_start', ...
            'degreeLogFile', '');
        return;
    end
    D = [];           % All orthogonal search directions
    B = [];           % Last noisy_size search directions (one per column)
    evalHist = {};
    degreeLog = init_degree_log(config, periods, runIndex);
    iter = 1;
    stalls = 0;
    stopReason = 'max_iterations';

    % Direction comparison table (only created when enabled in config)
    if config.showDirectionTable
        comparisonTable = table('Size', [0 7], ...
            'VariableTypes', repmat({'double'}, 1, 7), ...
            'VariableNames', {'Iteration', 'AlphaSD', 'ImprovementSD', ...
                              'AlphaCG', 'ImprovementCG', ...
                              'AlphaDenoise', 'ImprovementDenoise'});

        % Live comparison window
        fig = uifigure('Name', sprintf('Line-search comparison - Run %d', runIndex), ...
            'Position', [300 300 1100 400]);

        comparisonUI = uitable(fig, ...
            'Data', table2cell(comparisonTable), ...
            'ColumnName', {'Iteration', 'Alpha SD', 'Delta f SD', ...
                           'Alpha CG', 'Delta f CG', ...
                           'Alpha denoise', 'Delta f denoise'}, ...
            'Position', [20 20 1060 360]);
    end

    % Bästa punkten hittills. Linjesökningen tar den minst dåliga punkten
    % när ingen är bättre, så F kan minska och x är inte alltid bäst.
    xBest = x;  fBest = f;  gBest = g;
    % A resumed search continues from the last iterate, but its optimum may
    % be earlier in the retained path. Old files do not store gradients, so
    % reevaluate improving candidates to keep xBest, fBest and gBest aligned.
    candidates = find(isfinite(history.fvals));
    [~, order] = sort(history.fvals(candidates), 'descend');
    for candidateIndex = 1:numel(order)
        j = candidates(order(candidateIndex));
        if history.fvals(j) <= fBest
            break;
        end
        xPrior = history.xs(:, j);
        if any(~isfinite(xPrior)) || any(xPrior < xLbd)
            continue;
        end
        [fPrior, gPrior] = kalmanObj(xPrior, K, mu, varInd);
        if isfinite(fPrior) && all(isfinite(gPrior))
            if fPrior > fBest
                xBest = xPrior; fBest = fPrior; gBest = gPrior;
            end
        end
    end

    while true
        % The saved endpoint is already recorded. Reevaluation supplies the
        % current search state, without replacing any historical observation.
        if iter > 1 || ~hasPriorHistory
            history = update_history(history, x, f, g);
        end
        save_progress(runIndex, history, x, f, false);

        xStart = x;
        % Steepest descent if requested in the config; otherwise compare
        % steepest ascent, CG and (when available) denoising from the SAME x.
        if strcmpi(config.searchDirection, 'SD')
            d = find_sd_direction(x, g, xLbd, strcmpi(config.lineSearch, 'polynomial'));
            [alpha, xNew, fNew, gNew, evals] = ...
                lineSearchFcn(x, f, g, d, K, mu, varInd, 0);
            degreeLog = store_degree_log(degreeLog, evals, iter, false);
            history.stepSizes(end + 1, 1) = alpha;
            if plotLive, plot_iteration(history, evals, fNew, gNew, alpha, 'SD'); end
            print_iteration(iter, alpha, f, fNew, g, gNew, evals);
            [x, f, g] = update_step(xNew, fNew, gNew);

        else
            [d, D] = find_search_direction(x, g, xLbd, D);
            [D, B] = store_direction(D, d, noisy_size, config.keepAllDirections);

            % Every direction gets its own full line search. In particular,
            % CG is no longer skipped when the noisy subspace is full.
            dSteepest = find_sd_direction( ...
                x, g, xLbd, strcmpi(config.lineSearch, 'polynomial'));

            [alphaSD, ~, ~, ~, evalsSD] = ...
                lineSearchFcn(x, f, g, dSteepest, K, mu, varInd, 0);
            [alphaCG, ~, ~, ~, evalsCG] = ...
                lineSearchFcn(x, f, g, d, K, mu, varInd, 0);

            degreeLog = store_degree_log(degreeLog, evalsSD, iter, false);
            degreeLog = store_degree_log(degreeLog, evalsCG, iter, false);
            evalHist = store_evals(evalHist, evalsCG, noisy_size);

            % Denoising direction is only defined once the noisy subspace is full.
            d_prime = [];
            alphaDenoise = NaN;
            evalsDenoise = [];
            if size(D, 2) >= noisy_size
                if numel(evalHist) > noisy_size
                    evalHist = evalHist(end-noisy_size+1:end);
                end
                d_prime = denoise(x, f, g, B, evalHist, noisy_size, ...
                    K, mu, varInd, xLbd, config, weights);
                if ~isempty(d_prime) && any(d_prime)
                    [alphaDenoise, ~, ~, ~, evalsDenoise] = ...
                        lineSearchFcn(x, f, g, d_prime, K, mu, varInd, 0);
                    degreeLog = store_degree_log(degreeLog, evalsDenoise, iter, true);
                end
            end

            % Re-evaluate the three line-search candidates with kalmanObj.
            % This makes the comparison use the actual objective change,
            % rather than a shared step length or a fitted polynomial value.
            [deltaSD, xSD, fSD, gSD] = evaluate_direction( ...
                x, dSteepest, alphaSD, f, K, mu, varInd, xLbd);
            [deltaCG, xCG, fCG, gCG] = evaluate_direction( ...
                x, d, alphaCG, f, K, mu, varInd, xLbd);

            deltaDenoise = NaN;
            xDenoise = []; fDenoise = []; gDenoise = [];
            if ~isempty(d_prime) && any(d_prime) && isfinite(alphaDenoise)
                [deltaDenoise, xDenoise, fDenoise, gDenoise] = ...
                    evaluate_direction(x, d_prime, alphaDenoise, f, ...
                                       K, mu, varInd, xLbd);
            end

            improvements = [deltaSD, deltaCG, deltaDenoise];
            fprintf(['Direction comparison (delta f): SD %+.4e (alpha %.3e), ' ...
                     'CG %+.4e (alpha %.3e), denoise %+.4e (alpha %.3e)\n'], ...
                    deltaSD, alphaSD, deltaCG, alphaCG, ...
                    deltaDenoise, alphaDenoise);

            if config.showDirectionTable
                comparisonTable(end+1,:) = {iter, alphaSD, deltaSD, ...
                    alphaCG, deltaCG, alphaDenoise, deltaDenoise};
                if isvalid(comparisonUI)
                    comparisonUI.Data = table2cell(comparisonTable);
                    drawnow limitrate;
                end
            end

            % Select the feasible candidate with the largest actual increase.
            valid = find(isfinite(improvements));
            if isempty(valid)
                fprintf('No feasible candidate from SD, CG or denoising; stopping.\n');
                break;
            end
            [~, localBest] = max(improvements(valid));
            bestDirection = valid(localBest);

            switch bestDirection
                case 1
                    alpha = alphaSD; xNew = xSD; fNew = fSD; gNew = gSD;
                    selectedDirection = dSteepest;
                    selectedEvals = evalsSD; directionName = 'SD';
                case 2
                    alpha = alphaCG; xNew = xCG; fNew = fCG; gNew = gCG;
                    selectedDirection = d;
                    selectedEvals = evalsCG; directionName = 'CG';
                case 3
                    alpha = alphaDenoise; xNew = xDenoise;
                    fNew = fDenoise; gNew = gDenoise;
                    selectedDirection = d_prime;
                    selectedEvals = evalsDenoise; directionName = 'denoise';
            end

            history.stepSizes(end+1, 1) = alpha;
            % Keep the original detailed live plot (including derivative,
            % degree diagnostics, etc.) controlled only by plot_live.
            if plotLive
                plot_iteration(history, selectedEvals, fNew, gNew, alpha, directionName);
            end

            % The new side-by-side comparison has its own independent switch
            % and its own figure tag; it never replaces the original plot.
            if config.plot_direction_comparison ~= 0
                plot_direction_comparison(history, evalsSD, alphaSD, ...
                    evalsCG, alphaCG, evalsDenoise, alphaDenoise, ...
                    [deltaSD, deltaCG, deltaDenoise], directionName, runIndex);
            end
            print_iteration(iter, alpha, f, fNew, g, gNew, selectedEvals);
            [x, f, g] = update_step(xNew, fNew, gNew);

            % Re-orthogonalize the direction basis after EVERY selected step.
            % The evaluation history follows the selected direction too:
            % store_evals added this iteration's CG evaluations above, and
            % ReOrganize replaces that newest entry with selectedEvals.
            [D, B, evalHist] = ReOrthoginalizeAndReOrganize( ...
                selectedDirection, D, B, evalHist, noisy_size, selectedEvals);
        end

        if f > fBest
            xBest = x;  fBest = f;  gBest = g;
        end

        if isequal(x, xStart)
            stalls = stalls + 1;
            if stalls >= 3
                fprintf('Stopping: x has not changed in %d consecutive iterations.\n', ...
                    stalls);
                stopReason = 'stalled';
                break;
            end
        else
            stalls = 0;
        end

        if fulfills_stop_criterion(g, iter, maxIter)
            if norm(g) < 1e-7
                stopReason = 'converged';
            else
                stopReason = 'max_iterations';
            end
            break;
        end
        
        iter = iter + 1;
        fprintf('\n');
    end

    history = update_history(history, x, f, g); % last iterate; returned optimum may be earlier
    save_progress(runIndex, history, x, f, true);

    % Resultatet är den bästa punkten, inte nödvändigtvis den sista
    if fBest > f
        fprintf('Run %d: the last point is not the best; returning the best, f = %.6f (last %.6f).\n', ...
            runIndex, fBest, f);
    end
    result.xInit = x0;
    result.xFinal = xBest;
    result.fFinal = fBest;
    result.gFinal = gBest;
    result.history = history;
    result.evalHist = evalHist;
    result.iterations = iter;
    result.stopReason = stopReason;
    result.degreeLogFile = degreeLog.file;

    % Timer för varje startpunkt
    elapsed = toc(runTimer);
    result.elapsedSeconds = elapsed;
    hours = floor(elapsed / 3600);
    minutes = floor(mod(elapsed, 3600) / 60);
    seconds = mod(elapsed, 60);
    fprintf('Run %d total time: %02d:%02d:%05.2f\n', runIndex, hours, minutes, seconds);

end

function stop = fulfills_stop_criterion(g, iter, maxIter)
% Stop when the gradient is small or the iteration limit is reached.

    stop = false;
    if norm(g) < 1e-7
        fprintf('The norm of the gradient: %+.5e\n', norm(g));
        stop = true;
    elseif iter >= maxIter
        fprintf('Maximum number of iterations\n');
        stop = true;
    end
end

function lineSearchFcn = select_line_search(config, K)
% Returns the line search chosen by config.lineSearch (default polynomial).
% Keys beginning with ls_ are passed, without the prefix, as options to the
% polynomial line search (see line_search_main). The variance bounds are
% handled by find_search_direction and denoise, which scale d so that
% alpha = 1 is feasible. With parallel 1 the polynomial line search
% evaluates its four preset points in parallel (see start_parallel).

    method = 'polynomial';
    if isfield(config, 'lineSearch')
        method = config.lineSearch;
    end

    lsOpts = struct();
    keys = fieldnames(config);
    for i = 1:numel(keys)
        if startsWith(keys{i}, 'ls_')
            lsOpts.(keys{i}(4:end)) = config.(keys{i});
        end
    end

    switch lower(method)
        case 'polynomial'
            extOpts = select_extension_opts(config);   % [] om ext_enable 0
            [lsOpts.KPool, nWorkers] = start_parallel(config, K);
            if ~isempty(extOpts) && ~isempty(lsOpts.KPool)
                % Utökningens punkter mäts nWorkers åt gången
                extOpts.KPool = lsOpts.KPool;
                extOpts.batchSize = nWorkers;
            end
            lineSearchFcn = @(x, f, g, d, K, mu, varInd, isSimple) ...
                line_search_main(x, f, g, d, K, mu, varInd, lsOpts, isSimple, extOpts);
        case 'backtracking'
            if ~isempty(fieldnames(lsOpts))
                warning('ls_ options are ignored by the backtracking line search.');
            end
            lineSearchFcn = @(x, f, g, d, K, mu, varInd, isSimple) ...
                line_search(x, f, g, d, K, mu, varInd);
        case 'derivative'
            if ~isempty(fieldnames(lsOpts))
                warning('ls_ options are ignored by the derivative line search.');
            end
            lineSearchFcn = @(x, f, g, d, K, mu, varInd, isSimple) ...
                line_search_derivative(x, f, g, d, K, mu, varInd);
        otherwise
            error(['Unknown lineSearch in config: %s ' ...
                   '(use polynomial, backtracking or derivative)'], method);
    end
    fprintf('Line search: %s\n', lower(method));
end

function [KPool, nWorkers] = start_parallel(config, K)
% parallel 1: starts (or reuses) a pool of parallel_workers workers (default
% 4, at most the number of cores) and sends K to the workers once, as a
% parallel.pool.Constant. An open pool of another size is restarted.
% Returns [] (serial line search) when parallel is 0 or missing, or when
% Parallel Computing Toolbox is not installed.
    KPool = [];
    nWorkers = 1;
    if ~isfield(config, 'parallel') || ~isequal(config.parallel, 1)
        return;
    end
    if isempty(ver('parallel')) || ~license('test', 'Distrib_Computing_Toolbox')
        warning('kalmanrates:NoParallel', ...
            'parallel 1, but Parallel Computing Toolbox is not installed: the line search runs serially.');
        return;
    end
    wanted = 4;
    if isfield(config, 'parallel_workers')
        wanted = config.parallel_workers;
    end
    wanted = max(1, min(wanted, feature('numcores')));
    pool = gcp('nocreate');
    if ~isempty(pool) && pool.NumWorkers ~= wanted
        fprintf('Restarting the parallel pool: %d -> %d workers\n', pool.NumWorkers, wanted);
        delete(pool);
        pool = [];
    end
    if isempty(pool)
        pool = parpool('Processes', wanted);
    end
    nWorkers = pool.NumWorkers;
    KPool = parallel.pool.Constant(K);
    fprintf('Parallel line search on %d workers\n', nWorkers);
end

function print_iteration(iter, alpha, f, fNew, g, gNew, evals)
% One line per iteration. evals: the line search's evaluations; the number
% of (valid) kalmanObj runs is printed, start point not counted.
    fprintf('Iter %3d: alpha = %.3e, fNew-fPrev = %+.3e, fNew = %.6f, |g| = %.3e, LS evals = %d\n', ...
            iter, alpha, fNew-f, fNew, norm(gNew), numel(evals.F) - 1);
end

function [D, B] = store_direction(D, d, noisy_size, keepAllDirections)
% B contains the noisy_size most recent directions; D optionally retains all.
    if isempty(D)
        D = d;
    else
        D = [D, d];
    end
    if size(D, 2) >= noisy_size
        B = D(:, end-noisy_size+1:end);
    else
        B = D;
    end
    if ~keepAllDirections
        D = B;
    end

end

function degreeLog = init_degree_log(config, periods, runIndex)
% Tom logg för gradvalet. Med ls_saveFits 1 får den ett filnamn i data/,
% märkt med starttiden, och sparas efter varje linjesökning.
    degreeLog.file = '';
    degreeLog.modelFile = periods.modelFile;
    degreeLog.searches = struct('iter', {}, 'denoise', {}, 'fits', {});
    if isfield(config, 'ls_saveFits') && config.ls_saveFits
        degreeLog.file = dataPath(sprintf('degreeLog_%s_run%02d.mat', ...
            datestr(now, 'yyyy-mm-dd_HHMMSS'), runIndex));
        fprintf('Degree selection log: %s\n', degreeLog.file);
    end
end

function degreeLog = store_degree_log(degreeLog, evals, iter, isDenoise)
% Lägger till gradvalen från en linjesökning och sparar filen. Görs efter
% varje sökning, så att loggen finns kvar om körningen avbryts.
    if isempty(degreeLog.file) || ~isfield(evals, 'fits')
        return
    end
    degreeLog.searches(end+1) = struct('iter', iter, 'denoise', isDenoise, 'fits', {evals.fits});
    save(degreeLog.file, '-struct', 'degreeLog');
end

function evalHist = store_evals(evalHist, evals, noisy_size)
% Keeps the evaluations (x, f, g) of the noisy_size most recent steps.
% evalHist{k} belongs to step k of the window (oldest first), so it lines
% up with the columns of D.

    evalHist{end+1} = evals;
    if numel(evalHist) > noisy_size
        evalHist = evalHist(end-noisy_size+1:end);
    end
end


function [D, B, evalHist] = ReOrthoginalizeAndReOrganize(dprime, D, B, evalHist, noisy_size, evals)
    Dprime = ReOrthogonalize(dprime, D);
    firstB = max(1, size(Dprime, 2) - noisy_size + 1);
    Bprime = Dprime(:, firstB:end);
    evalHistPrime = ReOrganize(evalHist, evals);
    D = Dprime;
    B = Bprime;
    evalHist = evalHistPrime;
end

function Dprime = ReOrthogonalize(dprime, D)

    %Some error checks that copilot suggested
    if ~isnumeric(D) || isempty(D)
        error('D must be a nonempty numeric matrix.');
    end
    if ~isnumeric(dprime) || size(dprime, 2) ~= 1 || ...
            size(dprime, 1) ~= size(D, 1)
        error('dprime must be a numeric column vector with the same row count as D.');
    end
    if any(~isfinite(D(:))) || any(~isfinite(dprime(:)))
        error('D and dprime must contain only finite values.');
    end
    if ~isfinite(norm(dprime)) || norm(dprime) == 0
        error('dprime must have a finite, nonzero norm.');
    end

    %Initialize Dprime to be empty except for dprime as the last column.
    n = size(D, 2);
    Dprime = zeros(size(D), 'like', D);
    Dprime(:, end) = dprime / norm(dprime);

    % Go from n-1 down to 1 (so skip the last d that we added) and find the orthogonalized version of each column of D.
    for k = n-1:-1:1
        %extract d
        d = D(:, k);

        %Remove the components of d that are in the direction of thecolumns already in Dprime (from k+1 to n)
        for i = k+1:1:n
            d = d - (Dprime(:, i)' * d) * Dprime(:, i);
        end

        %Check that the resulting vector is finite.
        if ~isfinite(norm(d))
            error('Orthogonalization produced a non-finite residual.');
        end

        %Add in the new normalized direction.
        Dprime(:, k) = d / norm(d);
    end
end

function evalHistPrime = ReOrganize(evalHist, evals)
    %The new evalHist should be exactly evalHist except we remove the last evals that correspond to di and replace with the new evals that correspond to di prime.
    evalHistPrime = evalHist;
    evalHistPrime{end} = evals; % Rewrite the last entry with the new evaluations
end

%% Help function given by Jörgen.

function [K, varInd, xLbd, x, data, resume] = setup_problem(periods, config)
% Loads the model for the periods, sets the starting point, selects which
% variables to optimize and builds the lower bounds for them. K holds the
% optimization days; data holds the whole model for the out-of-sample
% evaluation. resume is [] unless start_point is resume (see load_resume).

    [K, times, ricAll, KI] = loadKalmanModel(periods.modelFile);
    check_model_periods(KI, periods);
    optimizeIdx = selectDays(times, periods.insampleStart, periods.insampleEnd);
    resumeContext = optimizerResumeContext(periods, config);
    resume = [];

    % Index ranges of each parameter block in the full parameter vector
    thetaFInd = (1:length(K.thetaF));
    SigmavInd = (1:length(K.Sigmav)) + thetaFInd(end);
    SigmawInd = (1:length(K.Sigmaw)) + SigmavInd(end);
    axInd     = (1:length(K.ax))     + SigmawInd(end);
    Sigma0Ind = (1:length(K.Sigma0)) + axInd(end);
    EfVecInd  = (1:length(K.Ef(:)))  + Sigma0Ind(end);

    % Start point: the model's own start parameters (init), the first
    % stored optimum (saved), variances from the data (data) or saved runs
    % to continue (resume)
    switch periods.startPoint
        case 'init'
            fprintf('Start point: the model''s own start parameters\n');
        case 'saved'
            S = load(dataPath('kalmanXoptAll.mat'), 'xOptAll');
            xOpt = S.xOptAll(:,1);
            if numel(xOpt) ~= EfVecInd(end)
                error('kalmanrates:ModelAlignment', ...
                      ['kalmanXoptAll.mat has %d parameters but the model needs %d. ' ...
                       'Use start_point init for this model.'], numel(xOpt), EfVecInd(end));
            end
            if periods.hasInsample
                warning('kalmanrates:NotOutOfSample', ...
                        ['start_point saved: kalmanXoptAll.mat was not fitted on the ' ...
                         'in-sample days only, so the evaluation may not be out of sample.']);
            end
            K.thetaF = xOpt(thetaFInd);
            K.Sigmaw = xOpt(SigmawInd);
            K.Sigmav = xOpt(SigmavInd);
            K.ax     = xOpt(axInd);
            K.Sigma0 = xOpt(Sigma0Ind);
            K.Ef(:)  = xOpt(EfVecInd);
            fprintf('Start point: kalmanXoptAll.mat\n');
        case 'data'
            K = data_start_point(K, optimizeIdx);
        case 'resume'
            [K, resume] = load_resume(K, periods, config, resumeContext);
    end

    % Which variables to optimize
    optCase = 9;
    switch optCase
        case 1, varInd = [thetaFInd SigmavInd SigmawInd axInd Sigma0Ind EfVecInd];
        case 2, varInd = [SigmavInd SigmawInd axInd Sigma0Ind];
        case 3, varInd = [SigmavInd SigmawInd Sigma0Ind];
        case 4, varInd = [EfVecInd];
        case 5, varInd = [SigmavInd];
        case 6, varInd = [thetaFInd SigmavInd SigmawInd Sigma0Ind];
        case 7, varInd = [thetaFInd];
        case 8, varInd = [SigmawInd];
        case 9, varInd = [thetaFInd SigmavInd SigmawInd axInd Sigma0Ind];
    end

    % Contracts without quotes on the optimization days do not affect the
    % likelihood, so their parameters are not optimized (the mu penalty
    % alone would otherwise push them up without bound).
    quoted = false(1, K.nu);
    for t = optimizeIdx
        quoted = quoted | full(any(K.Iz{t}, 1));
    end
    if ~all(quoted)
        unquoted = find(~quoted);
        fprintf('Contracts without quotes on the optimization days are not optimized: %s\n', ...
                strjoin(ricAll(unquoted), ', '));
        state = K.ns + unquoted;
        varInd = setdiff(varInd, [thetaFInd(state) SigmavInd(unquoted) SigmawInd(state) ...
                                  axInd(state) Sigma0Ind(state)], 'stable');
    end

    xInitAll = [K.thetaF ; K.Sigmav ; K.Sigmaw ; K.ax ; K.Sigma0 ; K.Ef(:)];
    xLbdAll  = [-ones(size(K.thetaF))*inf ; zeros(size(K.Sigmav)) ; ...
                 zeros(size(K.Sigmaw)) ; -inf*ones(size(K.ax)) ; ...
                 zeros(size(K.Sigma0)) ; -inf*ones(size(K.Ef(:)))];

    x    = xInitAll(varInd);
    xLbd = xLbdAll(varInd);

    if ~isempty(resume) && ~isequal(resume.varInd(:), varInd(:))
        error('kalmanrates:ResumeMismatch', ...
              ['%s optimized other parameters (%d) than this run (%d). ' ...
               'Use the same model and optimization period.'], ...
              resume.file, numel(resume.varInd), numel(varInd));
    end

    % Keep the whole model (now holding the start parameters) for the
    % out-of-sample evaluation
    data = struct('K', K, 'times', times, 'resumeContext', resumeContext);
    K = subsetKalmanModel(K, optimizeIdx);
    fprintf('Optimization data: %d days, %s to %s\n', numel(optimizeIdx), ...
            datestr(floor(times(optimizeIdx(1))), 'yyyy-mm-dd'), datestr(floor(times(optimizeIdx(end))), 'yyyy-mm-dd'));
end

function check_model_periods(KI, periods)
% Stops when the loaded model was not built for the periods of the config.

    if ~periods.hasInsample
        return;
    end
    if ~all(isfield(KI, {'insampleStart', 'insampleEnd', 'pcaCutoff'}))
        error('kalmanrates:InvalidPeriods', ...
              '%s has no in-sample metadata. Build it again with buildKalmanModel.', periods.modelFile);
    end
    if floor(KI.insampleStart) ~= periods.insampleStart || floor(KI.insampleEnd) ~= periods.insampleEnd
        error('kalmanrates:InvalidPeriods', ...
              'The model is built on in-sample %s to %s but the config says %s to %s.', ...
              datestr(KI.insampleStart, 'yyyy-mm-dd'), datestr(KI.insampleEnd, 'yyyy-mm-dd'), ...
              datestr(periods.insampleStart, 'yyyy-mm-dd'), datestr(periods.insampleEnd, 'yyyy-mm-dd'));
    end
    if ~isempty(periods.outOfSampleStart) && KI.pcaCutoff > periods.outOfSampleStart
        error('kalmanrates:InvalidPeriods', ...
              'The PCA of the model uses days up to %s, after out_of_sample_start %s.', ...
              datestr(KI.pcaCutoff - 1, 'yyyy-mm-dd'), datestr(periods.outOfSampleStart, 'yyyy-mm-dd'));
    end
    fprintf('Model %s: in-sample %s to %s\n', periods.modelFile, ...
            datestr(KI.insampleStart, 'yyyy-mm-dd'), datestr(KI.insampleEnd, 'yyyy-mm-dd'));
end

function print_out_of_sample(r)
    fprintf('\nOut-of-sample %s to %s (given all earlier days):\n', ...
        datestr(r.outOfSampleStart, 'yyyy-mm-dd'), datestr(r.outOfSampleEnd, 'yyyy-mm-dd'));
    fprintf('  Out-of-sample: log likelihood %14.4f, %4d days, per day %10.4f, per observation %8.4f\n', ...
        r.logLik, r.nDays, r.perDay, r.perObs);
    fprintf('  Optimization:  log likelihood %14.4f, %4d days, per day %10.4f, per observation %8.4f\n', ...
        r.optimizeLogLik, r.optimizeDays, r.optimizePerDay, r.optimizePerObs);
end

function print_out_of_sample_runs(oosRuns, bestIndex)
% Log likelihood per day at the start and end point of every run, for the
% optimization period (in-sample) and the out-of-sample period.
    fprintf('\nLog likelihood per day, start -> end point of each run:\n');
    fprintf('  %4s  %12s %12s %10s   %12s %12s %10s\n', 'Run', ...
        'IS start', 'IS end', 'IS diff', 'OOS start', 'OOS end', 'OOS diff');
    for k = 1:numel(oosRuns)
        s = oosRuns(k).start;  e = oosRuns(k).final;
        mark = ' ';
        if k == bestIndex, mark = '*'; end
        fprintf('  %3d%s  %12.4f %12.4f %10.4f   %12.4f %12.4f %10.4f\n', k, mark, ...
            s.optimizePerDay, e.optimizePerDay, e.optimizePerDay - s.optimizePerDay, ...
            s.perDay, e.perDay, e.perDay - s.perDay);
    end
    fprintf('  (* best run; IS = optimization period, OOS = out-of-sample)\n');
end

function save_result(x, varInd, K, periods, history, results, resume, resumeContext)
% Saves the run in data/kalmanOptimizeResult.mat for plotOutOfSample, and
% a copy named by the time, data/kalmanOptimizeResult_<yyyy-mm-dd_HHMMSS>.mat,
% that later runs do not overwrite. K is the whole model holding the start
% parameters. xBase, xStart and xOpt are whole parameter vectors (as
% storeParamVec takes them); x of a run fills varInd of xBase.
%
% runs(k) holds the whole path of run k: xs (one column per iteration),
% fvals, normOfgrads and stepSizes. x/f/g describe the best point. Resume
% continues from xs(:,end), or x for older files without a recorded path.

    result.xBase = [K.thetaF ; K.Sigmav ; K.Sigmaw ; K.ax ; K.Sigma0 ; K.Ef(:)];
    result.xStart = result.xBase;
    result.xStart(varInd) = history.xInit;
    result.xOpt = result.xStart;
    result.xOpt(varInd) = x;
    result.varInd = varInd;
    result.periods = periods;
    result.modelFile = periods.modelFile;
    result.history = history;
    result.runs = cellfun(@run_record, results);
    result.resumeContext = resumeContext;
    result.resumedFrom = [];
    if ~isempty(resume)
        result.resumedFrom = struct('file', resume.file, 'runs', resume.runIndex);
    end
    result.savedAt = datestr(now, 'yyyy-mm-dd HH:MM');

    file = dataPath('kalmanOptimizeResult.mat');
    copyFile = dataPath(sprintf('kalmanOptimizeResult_%s.mat', datestr(now, 'yyyy-mm-dd_HHMMSS')));
    save(file, '-struct', 'result');
    copyfile(file, copyFile);
    fprintf('Saved the result in %s\n', file);
    fprintf('  and a copy in %s (use it as resume_file)\n', copyFile);
end

function r = run_record(res)
% The path of one run, as stored in result.runs and read by load_resume.
    h = res.history;
    r = struct('xInit', h.xInit, 'x', res.xFinal, 'f', res.fFinal, 'g', res.gFinal, ...
               'iterations', res.iterations, 'xs', h.xs, 'fvals', h.fvals, ...
               'normOfgrads', h.normOfgrads, 'stepSizes', h.stepSizes, ...
               'elapsedSeconds', res.elapsedSeconds, ...
               'stopReason', res.stopReason, 'done', true);
end

function init_progress(numStarts, K, varInd, periods, resumeContext)
% Starts data/kalmanOptimizeProgress.mat for this run. plots.m reads it
% while finished is false, so the convergence of every start point can be
% plotted before the run is done (or after it was stopped with Ctrl+C).

    p.startedAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
    p.updatedAt = p.startedAt;
    p.finished = false;
    p.bestRunIndex = [];
    p.numStarts = numStarts;
    p.modelFile = periods.modelFile;
    p.periods = periods;
    p.varInd = varInd;
    p.resumeContext = resumeContext;
    % Whole parameter vector with the start values; x of a run fills varInd
    p.xBase = [K.thetaF ; K.Sigmav ; K.Sigmaw ; K.ax ; K.Sigma0 ; K.Ef(:)];
    % xs is the whole path (one column per iteration), so a stopped run can
    % be continued with start_point resume and resume_file kalmanOptimizeProgress.mat
    p.runs = repmat(struct('fvals', [], 'normOfgrads', [], 'x', [], 'f', NaN, ...
                           'done', false, 'xInit', [], 'xs', [], 'stepSizes', []), ...
                    numStarts, 1);
    write_progress(p);
end

function save_progress(runIndex, history, x, f, done)
% Stores f and ||g|| per iteration and the current point of one start.
% A failure to write never stops the optimization.

    try
        p = load(progress_file());
        p.runs(runIndex).fvals = history.fvals;
        p.runs(runIndex).normOfgrads = history.normOfgrads;
        p.runs(runIndex).x = x;
        p.runs(runIndex).f = f;
        p.runs(runIndex).xInit = history.xInit;
        p.runs(runIndex).xs = history.xs;
        p.runs(runIndex).stepSizes = history.stepSizes;
        p.runs(runIndex).done = done;
        p.updatedAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
        write_progress(p);
    catch err
        warning('kalmanrates:ProgressNotSaved', 'Progress not saved: %s', err.message);
    end
end

function finish_progress(bestIndex)
    try
        p = load(progress_file());
        p.finished = true;
        p.bestRunIndex = bestIndex;
        p.updatedAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
        write_progress(p);
    catch err
        warning('kalmanrates:ProgressNotSaved', 'Progress not saved: %s', err.message);
    end
end

function write_progress(p)
% Writes to a temporary file first, so that plots in another MATLAB never
% reads a half-written file.
    file = progress_file();
    tmp = [file(1:end-4) '_tmp.mat'];
    save(tmp, '-struct', 'p');
    movefile(tmp, file, 'f');
end

function file = progress_file()
    file = dataPath('kalmanOptimizeProgress.mat');
end

function [x, f, g] = update_step(xNew, fNew, gNew)
% Take the step.

    x = xNew;
    f = fNew;
    g = gNew;
end

function history = init_history(xInit)
    history.xInit = xInit;
    history.fvals = [];
    history.normOfgrads = [];
    history.normOftravelledDistances = [];
    history.stepSizes = [];
    history.xs = [];
    history.grads = [];
end


function history = update_history(history, x, f, g)
% Records the state at the start of each iteration.

    history.fvals(end+1, 1) = f;
    history.normOfgrads(end+1, 1) = norm(g);
    history.normOftravelledDistances(end+1, 1) = norm(history.xInit - x);
    history.xs(:, end+1) = x;
    history.grads(:, end+1) = g;
end

function K = data_start_point(K, optimizeIdx)
% start_point data: start values set by the scale of the data on the
% optimization days, so they do not depend on the unit of the quotes.
%   Sigmaw, PCA factors: variance of the daily change of the factor scores
%                        (the scores are K.x{t}(1:np), the curve on Ef)
%   Sigmav, and Sigmaw of the cut/hike steps and the contracts:
%                        0.1 * median over contracts of the variance of
%                        the daily change of the quote
%   ax:     PCA factors = scores of the first optimization day, others 0
%   Sigma0: 10 * the Sigmaw above
% thetaF (1) and Ef are kept from the model. See docs/startpunkter.md. Tested on
% the 2005-2006, 2005-2008 and 2016-2018 models: f at the start went from
% about -50000 (init) to 50000-180000, and was better than
% kalmanXoptAll.mat (which seems to be fitted on quotes in percent).

    Ko = subsetKalmanModel(K, optimizeIdx);
    np = K.np;  nc = K.nc;  nu = K.nu;  ns = np + nc;

    scores = cell2mat(cellfun(@(x) x(1:np).', Ko.x(:), 'UniformOutput', false));
    pcaVar = var(diff(scores), 0, 1).';

    quotes = nan(numel(Ko.z), nu);
    for t = 1:numel(Ko.z)
        [row, col] = find(Ko.Iz{t});
        quotes(t, col) = Ko.z{t}(row);
    end
    quoteVar = var(diff(quotes), 0, 1, 'omitnan');
    scale = 0.1 * median(quoteVar(isfinite(quoteVar) & quoteVar > 0));
    if ~(isfinite(scale) && scale > 0)
        error('kalmanrates:DataStartPoint', ...
              'The quotes on the optimization days give no daily changes to scale the start point by.');
    end
    bad = ~(isfinite(pcaVar) & pcaVar > 0);
    if any(bad)
        warning('kalmanrates:DataStartPoint', ...
                'PCA factor(s) %s have no daily variance; they start at the noise scale.', mat2str(find(bad)'));
        pcaVar(bad) = scale;
    end

    K.Sigmav(:) = scale;
    K.Sigmaw(1:np) = pcaVar;
    K.Sigmaw(np + (1:nc)) = scale;
    K.Sigmaw(ns + (1:nu)) = scale;

    % Initial state: the PCA factors start at the market curve of the first
    % optimization day (the filter starts on that day, also in the
    % out-of-sample evaluation); the steps and the contract factors are
    % deviations and start at 0. Sigma0 is about three days of movement
    % (10 daily variances), so the level stays in the curve instead of
    % moving into the contract factors, which ax = 0 with Sigma0 = 1 let it
    % do (about 2 percentage points, 2005-2006 model).
    K.ax(:) = 0;
    K.ax(1:np) = Ko.x{1}(1:np);
    K.Sigma0(1:np) = 10 * pcaVar;
    K.Sigma0(np + (1:nc)) = 10 * scale;
    K.Sigma0(ns + (1:nu)) = 10 * scale;

    fprintf(['Start point: from the data (%d days). Sigmav and Sigmaw of steps ' ...
             'and contracts %.3g (std %.3g), Sigmaw of the PCA factors %s, ' ...
             'ax of the PCA factors %s (first day''s curve), Sigma0 = 10 * Sigmaw\n'], ...
            numel(optimizeIdx), scale, sqrt(scale), mat2str(pcaVar.', 3), ...
            mat2str(K.ax(1:np).', 3));
end

function [K, resume] = load_resume(K, periods, config, resumeContext)
% start_point resume: continues runs saved by kalmanOptimizeMain.
%   resume_file  file in data/ (or a full path): kalmanOptimizeResult.mat
%                (default), a copy kalmanOptimizeResult_<time>.mat, or
%                kalmanOptimizeProgress.mat for a run that was stopped
%   resume_runs  all (default), best, or run numbers, e.g. 3 or 1 4 7
% The whole parameter vector (Ef and the parameters that are not
% optimized) is taken from the file, so the run continues exactly there.

    file = 'kalmanOptimizeResult.mat';
    if isfield(config, 'resume_file'), file = char(string(config.resume_file)); end
    if ~isfile(file), file = dataPath(file); end
    if ~isfile(file)
        error('kalmanrates:ResumeFile', 'resume_file not found: %s', file);
    end
    S = load(file);
    if ~all(isfield(S, {'modelFile', 'xBase', 'varInd', 'runs'}))
        error('kalmanrates:ResumeFile', ...
              '%s has no saved runs to continue (saved by an older kalmanOptimizeMain?).', file);
    end
    if ~strcmp(S.modelFile, periods.modelFile)
        error('kalmanrates:ResumeMismatch', ...
              '%s was optimized with model %s, but the config gives %s.', ...
              file, S.modelFile, periods.modelFile);
    end
    if isfield(S, 'resumeContext')
        if ~isequaln(S.resumeContext, resumeContext)
            error('kalmanrates:ResumeMismatch', ...
                'Resume requires unchanged model data, objective implementation, mu and in-sample period.');
        end
    else
        allowUnverified = isfield(config, 'resume_allow_unverified') && ...
            isequal(config.resume_allow_unverified, 1);
        if ~allowUnverified
            error('kalmanrates:ResumeUnverified', ...
                ['This older file has no objective/data fingerprint. Verify compatibility, then ' ...
                 'set resume_allow_unverified 1 to explicitly allow legacy resume.']);
        end
        warning('kalmanrates:ResumeUnverified', ...
            'Legacy resume: unchanged data, objective and mu cannot be verified.');
    end
    xBase = [K.thetaF ; K.Sigmav ; K.Sigmaw ; K.ax ; K.Sigma0 ; K.Ef(:)];
    if numel(S.xBase) ~= numel(xBase)
        error('kalmanrates:ResumeMismatch', '%s has %d parameters, the model %d.', ...
              file, numel(S.xBase), numel(xBase));
    end
    K = set_param_vec(K, S.xBase);

    % Runs that have a point to continue from
    f = arrayfun(@(r) r.f, S.runs(:)');
    ok = find(arrayfun(@(r) ~isempty(r.x), S.runs(:)') & isfinite(f));
    % Progress x/f describe the last iterate. Rank resumable runs by their
    % best finite historical score, as finished result files already do.
    for k = ok
        r = S.runs(k);
        if isfield(r, 'xs') && ~isempty(r.xs) && isfield(r, 'fvals')
            valid = isfinite(r.fvals(:)) & all(isfinite(r.xs), 1)';
            if any(valid), f(k) = max(f(k), max(r.fvals(valid))); end
        end
    end
    which = 'all';
    if isfield(config, 'resume_runs'), which = config.resume_runs; end
    if ischar(which) || isstring(which)
        which = lower(strtrim(char(which)));
        switch which
            case 'all',  runIndex = ok;
            case 'best', [~, i] = max(f(ok)); runIndex = ok(i);
            otherwise
                runIndex = str2num(which); %#ok<ST2NM> e.g. "1 4 7"
                if isempty(runIndex)
                    error('kalmanrates:ResumeRuns', 'resume_runs must be all, best or run numbers, got "%s".', which);
                end
        end
    else
        runIndex = which;
    end
    runIndex = runIndex(:)';
    missing = setdiff(runIndex, ok);
    if ~isempty(missing) || isempty(runIndex)
        error('kalmanrates:ResumeRuns', 'Run(s) %s in %s have no finite point to continue from (runs that do: %s).', ...
              mat2str(missing), file, mat2str(ok));
    end

    resume.file = file;
    resume.varInd = S.varInd;
    resume.runIndex = runIndex;
    resume.X = zeros(numel(S.varInd), numel(runIndex));
    resume.histories = cell(numel(runIndex), 1);
    for k = 1:numel(runIndex)
        r = S.runs(runIndex(k));
        resume.histories{k} = resumed_history(r);
        resume.X(:, k) = resume.histories{k}.xs(:, end);
    end
end

function h = resumed_history(r)
% Recorded path, independent of whether r.x is its best or last point.
    xs = [];
    if isfield(r, 'xs'), xs = r.xs; end
    if isempty(xs)
        xs = r.x;                         % older file: only the last point
        fvals = r.f;  normOfgrads = NaN;
    else
        fvals = r.fvals(:);  normOfgrads = r.normOfgrads(:);
    end
    xInit = xs(:, 1);
    if isfield(r, 'xInit') && ~isempty(r.xInit), xInit = r.xInit; end
    h.xInit = xInit;
    h.fvals = fvals;
    h.normOfgrads = normOfgrads;
    h.normOftravelledDistances = sqrt(sum((xs - xInit).^2, 1)).';
    h.stepSizes = [];
    if isfield(r, 'stepSizes') && isfield(r, 'xs') && ~isempty(r.xs)
        h.stepSizes = r.stepSizes(:);
    end
    h.xs = xs;
    h.grads = nan(size(xs));              % gradients are not saved per run
end

function K = set_param_vec(K, xAll)
% Puts a whole parameter vector into K (the order of kalmanObj).
    n = cumsum([0 numel(K.thetaF) numel(K.Sigmav) numel(K.Sigmaw) ...
                numel(K.ax) numel(K.Sigma0) numel(K.Ef)]);
    K.thetaF = xAll(n(1)+1:n(2));
    K.Sigmav = xAll(n(2)+1:n(3));
    K.Sigmaw = xAll(n(3)+1:n(4));
    K.ax     = xAll(n(4)+1:n(5));
    K.Sigma0 = xAll(n(5)+1:n(6));
    K.Ef(:)  = xAll(n(6)+1:n(7));
end

function extensionOpts = select_extension_opts(config)
% Keys beginning with ext_ are passed, without the prefix, to
% extend_polynomial_fit. The pole is not a setting: it follows from the
% 0.99 scaling in find_search_direction and denoise.

    if isfield(config, 'ext_enable') && config.ext_enable == 0
        extensionOpts = [];
        return
    end

    extensionOpts = struct();
    keys = fieldnames(config);
    for i = 1:numel(keys)
        if startsWith(keys{i}, 'ext_') && ~strcmp(keys{i}, 'ext_enable')
            extensionOpts.(keys{i}(5:end)) = config.(keys{i});
        end
    end

    extensionOpts.pole = 1/0.99;
    margin = 1e-5;
    if isfield(extensionOpts, 'limitMargin')
        margin = extensionOpts.limitMargin;
        extensionOpts = rmfield(extensionOpts, 'limitMargin');
    end
    extensionOpts.alphaLimit = extensionOpts.pole - margin;
    if isfield(extensionOpts, 'verbose')
        extensionOpts.verbose = extensionOpts.verbose ~= 0;
    end
end

function [deltaF, xCandidate, fCandidate, gCandidate] = evaluate_direction( ...
        x, d, alpha, fStart, K, mu, varInd, xLbd)

    deltaF = NaN;
    xCandidate = [];
    fCandidate = NaN;
    gCandidate = [];

    if isempty(d) || ~isfinite(alpha) || any(~isfinite(d))
        return;
    end

    xCandidate = x + alpha * d;

    % Check lower bounds and finite values before evaluating the objective.
    if any(xCandidate < xLbd) || any(~isfinite(xCandidate))
        xCandidate = [];
        return;
    end

    [fCandidate, gCandidate] = kalmanObj(xCandidate, K, mu, varInd);

    if ~isreal(fCandidate) || ~isfinite(fCandidate) || ...
            any(~isfinite(gCandidate))
        xCandidate = [];
        fCandidate = NaN;
        gCandidate = [];
        return;
    end

    deltaF = fCandidate - fStart;
end

function plot_direction_comparison(history, evalsSD, alphaSD, ...
        evalsCG, alphaCG, evalsDenoise, alphaDenoise, improvements, selectedName, runIndex)
% One live figure, one tab per iteration, with the three line searches side by side.
% Each panel shows the final ML polynomial (when available), its observations,
% and the alpha selected by that line search. Backtracking has no polynomial.

    maxTabs = 100;
    [fig, tabs] = get_direction_figure(runIndex);
    iter = numel(history.fvals);
    tab = uitab(tabs, 'Title', sprintf('Iter %d', iter));
    while numel(tabs.Children) > maxTabs
        delete(tabs.Children(1));
    end

    tl = tiledlayout(tab, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Run %d, iteration %d — vald riktning: %s', ...
        runIndex, iter, selectedName), 'Interpreter', 'none');

    plot_one_direction(tl, 1, 'Steepest ascent (SD)', evalsSD, alphaSD, improvements(1));
    plot_one_direction(tl, 2, 'Conjugate gradient (CG)', evalsCG, alphaCG, improvements(2));
    plot_one_direction(tl, 3, 'Denoising', evalsDenoise, alphaDenoise, improvements(3));

    tabs.SelectedTab = tab;
    drawnow;
end

function plot_one_direction(tl, tileIndex, panelTitle, evals, alpha, improvement)
    ax = nexttile(tl, tileIndex);
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    title(ax, panelTitle, 'Interpreter', 'none');
    xlabel(ax, '\alpha');
    ylabel(ax, 'F - F_0');

    if isempty(evals) || ~isstruct(evals)
        text(ax, 0.5, 0.5, 'Ingen linjesökning tillgänglig', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
        return;
    end

    if isfield(evals, 'A') && isfield(evals, 'F') && ...
            ~isempty(evals.A) && ~isempty(evals.F)
        aPts = evals.A(:);
        fPts = evals.F(:);
        f0 = fPts(1);
        plot(ax, aPts, fPts - f0, 'ko', 'MarkerFaceColor', 'k', ...
            'DisplayName', 'observationer');
    else
        aPts = [];
        f0 = NaN;
    end

    hasFit = isfield(evals, 'fit') && ~isempty(evals.fit) && ...
        iscell(evals.fit) && ~isempty(evals.fit{end}) && ...
        isfield(evals, 'fitAlphaMax') && ~isempty(evals.fitAlphaMax) && ...
        ~isempty(evals.fitAlphaMax{end}) && ~isempty(aPts);

    if hasFit
        fit = evals.fit{end};
        scale = evals.fitAlphaMax{end};
        aMax = max(aPts);
        if isfinite(alpha), aMax = max(aMax, alpha); end
        aGrid = linspace(min([0; aPts]), max(aMax, eps), 600)';
        tGrid = aGrid ./ scale;
        try
            fCurve = poly_value(fit, tGrid) - f0;
            plot(ax, aGrid, fCurve, '-', 'LineWidth', 2, ...
                'DisplayName', sprintf('ML-polynom (grad %d)', numel(fit.y)-1));
        catch plotError
            text(ax, 0.5, 0.82, ['Kunde inte rita polynomet: ' plotError.message], ...
                'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                'Interpreter', 'none');
        end
    elseif isfield(evals, 'A')
        text(ax, 0.5, 0.78, 'Ingen ML-polynomanpassning i denna sökning', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
    else
        text(ax, 0.5, 0.5, 'Ingen polynomdata (t.ex. backtracking)', ...
            'Units', 'normalized', 'HorizontalAlignment', 'center');
    end

    if isfinite(alpha)
        xline(ax, alpha, 'r-', sprintf('\alpha = %.4g', alpha), ...
            'LineWidth', 1.5, 'LabelVerticalAlignment', 'middle');
    end
    if isfinite(improvement)
        subtitle(ax, sprintf('\Delta f = %+.4e', improvement));
    else
        subtitle(ax, '\Delta f = ej tillgänglig');
    end
    legend(ax, 'show', 'Location', 'best');
end

function [fig, tabs] = get_direction_figure(runIndex)
% Reuse the dedicated comparison window for this run, or create it.
    tag = sprintf('kalmanDirectionLineSearchLive_%d', runIndex);
    fig = findobj('Type', 'figure', 'Tag', tag);
    if ~isempty(fig)
        fig = fig(1);
        tabs = findobj(fig, 'Type', 'uitabgroup');
        if ~isempty(tabs)
            tabs = tabs(1);
            return;
        end
        delete(fig);
    end
    fig = figure('Tag', tag, ...
        'Name', sprintf('Linjesökning – riktningsjämförelse (run %d)', runIndex), ...
        'NumberTitle', 'off', 'Units', 'normalized', ...
        'Position', [0.03 0.08 0.94 0.78]);
    tabs = uitabgroup(fig, 'Units', 'normalized', 'Position', [0 0 1 1]);
end
