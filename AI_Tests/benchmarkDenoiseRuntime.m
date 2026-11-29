function results = benchmarkDenoiseRuntime()
% BENCHMARKDENOISERUNTIME compares denoiser accuracy and runtime.

    root = fileparts(fileparts(mfilename('fullpath')));
    implementationPath = fullfile(root, 'AI_Implementations');
    originalPath = fullfile(root, 'scripts', 'functions');
    savedPath = path;
    addpath(implementationPath);
    addpath(originalPath);
    cleanup = onCleanup(@() path(savedPath));

    rngState = rng;
    rngCleanup = onCleanup(@() rng(rngState));
    rng(7, 'twister');

    dimensions = [2, 5];
    results = repmat(struct('dimension', 0, 'sampleCount', 0, ...
        'originalCosine', 0, 'robustCosine', 0, ...
        'originalSeconds', 0, 'robustSeconds', 0), 1, numel(dimensions));
    for k = 1:numel(dimensions)
        n = dimensions(k);
        [center, trueGradient, basis, evals] = make_case(n);
        config = struct('fixed_or_exact', 1);
        weights = struct('w_xi', 1, 'wbar_xi', 1);
        lowerBounds = -inf(n, 1);

        originalDirection = run_original(center, 0, trueGradient, basis, ...
            evals, lowerBounds, config, weights);
        robustDirection = run_robust(center, 0, trueGradient, basis, ...
            evals, lowerBounds, config, weights);
        expectedDirection = trueGradient / norm(trueGradient);

        originalTimer = @() run_original(center, 0, trueGradient, basis, ...
            evals, lowerBounds, config, weights);
        robustTimer = @() run_robust(center, 0, trueGradient, basis, ...
            evals, lowerBounds, config, weights);
        originalSeconds = timeit(originalTimer);
        robustSeconds = timeit(robustTimer);

        results(k) = struct('dimension', n, ...
            'sampleCount', size(evals.X, 2), ...
            'originalCosine', expectedDirection' * originalDirection, ...
            'robustCosine', expectedDirection' * robustDirection, ...
            'originalSeconds', originalSeconds, ...
            'robustSeconds', robustSeconds);
        fprintf(['%d-D, %d samples: cosine existing %.4f, robust %.4f; ' ...
            'time existing %.6g s, robust %.6g s (%.2fx)\n'], ...
            results(k).dimension, results(k).sampleCount, ...
            results(k).originalCosine, results(k).robustCosine, ...
            results(k).originalSeconds, results(k).robustSeconds, ...
            results(k).robustSeconds / results(k).originalSeconds);
    end
end


function [center, trueGradient, basis, evals] = make_case(n)
    center = zeros(n, 1);
    trueGradient = linspace(1, 2, n)';
    hessian = diag(1:n) + 0.05 * (ones(n) - eye(n));
    if n == 2
        [offsetX, offsetY] = ndgrid(-2:1:2, -2:1:2);
        offsets = [offsetX(:)'; offsetY(:)'];
    else
        offsets = 4 * randn(n, 100);
    end

    X = center + offsets;
    F = trueGradient' * offsets - 0.5 * sum(offsets .* (hessian * offsets), 1);
    G = trueGradient - hessian * offsets;
    evals = struct('X', X, 'F', F, 'G', G);
    basis = eye(n);
end


function direction = run_original(x, f, g, B, evals, xLbd, config, weights) %#ok<INUSD>
    [~, direction] = evalc( ...
        'denoise(x, f, g, B, {evals}, numel(x), [], [], [], xLbd, config, weights);');
end


function direction = run_robust(x, f, g, B, evals, xLbd, config, weights) %#ok<INUSD>
    [~, direction] = evalc( ...
        'denoise_robust(x, f, g, B, {evals}, numel(x), [], [], [], xLbd, config, weights);');
end


