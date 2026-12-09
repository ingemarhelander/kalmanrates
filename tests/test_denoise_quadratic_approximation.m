function tests = test_denoise_quadratic_approximation
% Tests the quadratic approximation used inside denoise using small examples.
% The approximation is a local function in denoise.m, so these tests call
% denoise with identity directions and check its estimated gradient.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    testCase.TestData.originalPath = path;
    projectRoot = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(projectRoot, 'scripts', 'functions'));
end

function teardownOnce(testCase)
    path(testCase.TestData.originalPath);
end

function testQuadraticFunction(testCase)
    runBothMethods(testCase, @quadraticFunctionForMethod);
end

function testCanUseFittedQDirection(testCase)
    [f, g] = makeFunction(1);
    center = [0.35; -0.2];
    X = [0 1 -1 0 0.5 -0.5 0.3 center(1);
         0 0  0 1 -1   0.5 -0.2 center(2)];
    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));
    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end
    evals = struct('X', X, 'F', F, 'G', G);
    weights = struct('w_xi', 1, 'wbar_xi', 1);
    expectedDirection = g(center) / norm(g(center));

    for method = [0, 1]
        config = struct('fixed_or_exact', method, ...
            'denoise_use_newton_direction', false);
        d = denoise(center, f(center), g(center), eye(2), {evals}, 2, ...
            [], [], [], -inf(2, 1), config, weights);
        verifyEqual(testCase, d, expectedDirection, 'AbsTol', 1e-6);
    end
end

function quadraticFunctionForMethod(testCase, method)
    [f, g] = makeFunction(1);
    checkDenoising(testCase, f, g, 11, method);
end

function testSmoothCubicFunction(testCase)
    runBothMethods(testCase, @smoothCubicFunctionForMethod);
end

function smoothCubicFunctionForMethod(testCase, method)
    [f, g] = makeFunction(2);
    checkDenoising(testCase, f, g, 22, method);
end

function testSmoothSineFunction(testCase)
    runBothMethods(testCase, @smoothSineFunctionForMethod);
end

function smoothSineFunctionForMethod(testCase, method)
    [f, g] = makeFunction(3);
    checkDenoising(testCase, f, g, 33, method);
end

function testFixedPointMatchesDirect(testCase)
    % Exakt kvadratisk funktion utan brus
    [f, g] = makeFunction(1);

    center = [0.35; -0.2];

    X = [0 1 -1 0 0.5 -0.5 0.3;
         0 0  0 1 -1   0.5 -0.2];

    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));

    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    % Deterministiskt brus för reproducerbart test
    F = F + 0.001 * sin(1:numel(F));
    G = G + 0.001 * [sin(1:size(G,2)); cos(1:size(G,2))];

    evals.X = X;
    evals.F = F;
    evals.G = G;

    weights = struct('w_xi', 1, 'wbar_xi', 1);
    xLbd = -inf(2, 1);

    % Fixed-point iteration
    config.fixed_or_exact = 0;
    dFixed = denoise(center, f(center), g(center), ...
        eye(2), {evals}, 2, [], [], [], ...
        xLbd, config, weights);

    % Direkt lösning
    config.fixed_or_exact = 1;
    dDirect = denoise(center, f(center), g(center), ...
        eye(2), {evals}, 2, [], [], [], ...
        xLbd, config, weights);

    % Metoderna ska ge samma sökriktning
    verifyEqual(testCase, dFixed, dDirect, ...
        'AbsTol', 1e-6);
end

function testDistanceWeightingFavorsNearbySamples(testCase)
    runBothMethods(testCase, @distanceWeightingFavorsNearbySamplesForMethod);
end

function distanceWeightingFavorsNearbySamplesForMethod(testCase, method)
    % The function's slope is negative near zero and positive farther away.
    xSamples = [-2 -1 -0.1 -0.05 -0.02 -0.01 ...
        0.01 0.02 0.05 0.1 1 2 0];
    f = @(x) x.^3 - x;
    g = @(x) 3 * x.^2 - 1;
    evals.X = xSamples;
    evals.F = f(xSamples);
    evals.G = g(xSamples);

    config.fixed_or_exact = method;
    weights = struct('w_xi', 1, 'wbar_xi', 1);
    d = denoise(0, f(0), g(0), 1, {evals}, 1, ...
        [], [], [], -inf, config, weights);

    % Nearby observations indicate a negative slope; distant ones indicate
    % a positive slope, so the local weighting should select the former.
    verifyLessThan(testCase, d, 0);

    % Weak weighting gives the model direction +1, opposite to g(0) = -1.
    % The ascent correction is switched off (cos >= -1 always) so that only
    % the weighting is tested; see testAscentCorrection* for the correction.
    config.denoise_distance_weight_scale = 1000;
    config.denoise_min_cos_angle = -1;
    dWeakWeighting = denoise(0, f(0), g(0), 1, {evals}, 1, ...
        [], [], [], -inf, config, weights);
    verifyGreaterThan(testCase, dWeakWeighting, 0);
end

function testAscentCorrectionOppositeDirection(testCase)
    runBothMethods(testCase, @ascentCorrectionOppositeDirectionForMethod);
end

function ascentCorrectionOppositeDirectionForMethod(testCase, method)
    % Same 1-D data: the model direction +1 is opposite to g(0) = -1, so
    % there is no plane to rotate in and the correction returns g/|g|.
    xSamples = [-2 -1 -0.1 -0.05 -0.02 -0.01 ...
        0.01 0.02 0.05 0.1 1 2 0];
    f = @(x) x.^3 - x;
    g = @(x) 3 * x.^2 - 1;
    evals = struct('X', xSamples, 'F', f(xSamples), 'G', g(xSamples));
    config = struct('fixed_or_exact', method, 'denoise_distance_weight_scale', 1000);
    weights = struct('w_xi', 1, 'wbar_xi', 1);
    d = denoise(0, f(0), g(0), 1, {evals}, 1, [], [], [], -inf, config, weights);
    verifyEqual(testCase, d, -1, 'AbsTol', 1e-12);
end

function testAscentCorrectionExactAngle(testCase)
    runBothMethods(testCase, @ascentCorrectionExactAngleForMethod);
end

function ascentCorrectionExactAngleForMethod(testCase, method)
    % 2-D linear function with gradient [1; 0] at every sample, but the
    % current (noisy) gradient is [-1; 0.5]: the model direction is not an
    % ascent direction for it and must be rotated to cos(angle) = minCos.
    X = [0 1 -1 0  0 0.5 -0.5;
         0 0  0 1 -1 0.5 -0.5];
    evals = struct('X', X, 'F', X(1, :), 'G', repmat([1; 0], 1, size(X, 2)));
    x = [0; 0];
    gNoisy = [-1; 0.5];
    weights = struct('w_xi', 1, 'wbar_xi', 1);
    for minCos = [1e-7 0.1 0.5]
        config = struct('fixed_or_exact', method, 'denoise_min_cos_angle', minCos);
        d = denoise(x, 0, gNoisy, eye(2), {evals}, 2, [], [], [], -inf(2, 1), ...
            config, weights);
        cosAngle = gNoisy' * d / (norm(gNoisy) * norm(d));
        verifyEqual(testCase, cosAngle, minCos, 'AbsTol', 1e-12);
        verifyEqual(testCase, norm(d), 1, 'AbsTol', 1e-12);
    end
end

function testInsufficientSamples(testCase)
    runBothMethods(testCase, @insufficientSamplesForMethod);
end

function insufficientSamplesForMethod(testCase, method)
    % Endast en mätpunkt i två dimensioner
    x = [0.5; 0.3];
    f = 2;
    g = [1; -1];

    evals.X = x;
    evals.F = f;
    evals.G = g;

    B = eye(2);
    xLbd = -inf(2, 1);

    config.fixed_or_exact = method;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    [diagnostics, d] = evalc(['denoise(x, f, g, B, {evals}, 2, ' ...
        '[], [], [], xLbd, config, weights)']);

    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);
    verifyTrue(testCase, contains(diagnostics, ...
        'regularization applied: yes (s='));
end

function testRegularizesWhenSpreadCheckCannotFixBasis(testCase)
    runBothMethods(testCase, @regularizesWhenSpreadCheckCannotFixBasisForMethod);
end

function regularizesWhenSpreadCheckCannotFixBasisForMethod(testCase, method)
    X = [0 1;
         0 1];
    f = @(x) -(x(1)-1)^2 - x(2)^2;
    g = @(x) [-2*(x(1)-1); -2*x(2)];
    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));
    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    evals.X = X;
    evals.F = F;
    evals.G = G;
    config.fixed_or_exact = method;
    config.denoise_check_spread = true;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    [diagnostics, d] = evalc(['denoise(X(:, end), F(end), G(:, end), ' ...
        'eye(2), {evals}, 2, [], [], [], -inf(2, 1), config, weights)']);

    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);
    verifyTrue(testCase, contains(diagnostics, ...
        'Using 2 of 2 dimensions (0 removed); S_bar is ill-conditioned; regularization applied: yes (s='));
end

function testDenoiseRespectsLowerBounds(testCase)
    runBothMethods(testCase, @denoiseRespectsLowerBoundsForMethod);
end

function denoiseRespectsLowerBoundsForMethod(testCase, method)
    % Startpunkt nära undre gränsen
    x = [0.1; 0];
    xLbd = [0; -inf];

    % Syntetiska mätpunkter, med startpunkten sist
    X = [0 1 -1 0 0.5 -0.5 0.3 0.1;
         0 0  0 1 -1   0.5 -0.2 0];

    % Kvadratisk målfunktion
    f = @(z) -(z(1) + 1)^2 - z(2)^2;
    g = @(z) [-2*(z(1) + 1); -2*z(2)];

    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));

    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    evals.X = X;
    evals.F = F;
    evals.G = G;

    config.fixed_or_exact = method;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    d = denoise(x, f(x), g(x), eye(2), {evals}, 2, ...
        [], [], [], xLbd, config, weights);

    % Riktningen ska vara ändlig och inte noll
    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);

    % Riktningen ska peka mot den undre gränsen
    verifyLessThan(testCase, d(1), 0);

    % Ett helt steg får inte överskrida gränsen
    verifyGreaterThanOrEqual(testCase, x + d, xLbd);
end

function testCollinearSamples(testCase)
    runBothMethods(testCase, @collinearSamplesForMethod);
end

function collinearSamplesForMethod(testCase, method)
    % Flera mätpunkter, men alla ligger på samma linje
    X = [-2 -1 0 1 2;
          0  0 0 0 0];

    f = @(x) -(x(1)-1)^2 - x(2)^2;
    g = @(x) [-2*(x(1)-1); -2*x(2)];

    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));

    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    evals.X = X;
    evals.F = F;
    evals.G = G;

    x = X(:, end);
    config.fixed_or_exact = method;
    config.denoise_check_spread = true;
    config.denoise_spread_removal_method = 0;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    [diagnostics, d] = evalc(['denoise(x, F(end), G(:, end), ' ...
        'eye(2), {evals}, 2, [], [], [], -inf(2,1), config, weights)']);

    % The unsupported direction is removed, while the supported direction
    % still provides a usable search direction in the original space.
    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);
    verifyLessThan(testCase, abs(d(2)), 1e-12);
    verifyTrue(testCase, contains(diagnostics, ...
        'Using 1 of 2 dimensions (1 removed); S_bar is well-conditioned; regularization applied: no.'));

    % With filtering disabled, the full basis is retained and regularized.
    config.denoise_check_spread = false;
    [noSpreadDiagnostics, dWithoutSpreadCheck] = evalc( ...
        ['denoise(x, F(end), G(:, end), eye(2), {evals}, 2, ' ...
         '[], [], [], -inf(2,1), config, weights)']);
    verifyTrue(testCase, all(isfinite(dWithoutSpreadCheck)));
    verifyGreaterThan(testCase, norm(dWithoutSpreadCheck), 0);
    verifyTrue(testCase, contains(noSpreadDiagnostics, ...
        'Using 2 of 2 dimensions (0 removed); S_bar is ill-conditioned; regularization applied: yes (s='));

    % The SVD-based removal mode is selectable from the config as well.
    config.denoise_check_spread = true;
    config.denoise_spread_removal_method = 1;
    [svdDiagnostics, dSvd] = evalc(['denoise(x, F(end), G(:, end), ' ...
        'eye(2), {evals}, 2, [], [], [], -inf(2,1), config, weights)']);
    verifyTrue(testCase, all(isfinite(dSvd)));
    verifyGreaterThan(testCase, norm(dSvd), 0);
    verifyTrue(testCase, contains(svdDiagnostics, ...
        'Using 1 of 2 dimensions (1 removed); S_bar is well-conditioned; regularization applied: no.'));
end

function testPoorSpreadIsKeptWhenOriginalSbarIsWellConditioned(testCase)
    runBothMethods(testCase, @poorSpreadIsKeptWhenOriginalSbarIsWellConditionedForMethod);
end

function poorSpreadIsKeptWhenOriginalSbarIsWellConditionedForMethod(testCase, method)
    % The second direction has little spread, but the original S_bar is
    % well-conditioned, so the spread filter should not remove it.
    X = [-2 -1 0 1 2;
         1e-8 * [0 1 -1 1 0]];

    f = @(x) -(x(1)-1)^2 - x(2)^2;
    g = @(x) [-2*(x(1)-1); -2*x(2)];
    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));
    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    evals.X = X;
    evals.F = F;
    evals.G = G;
    config.fixed_or_exact = method;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    [diagnostics, d] = evalc(['denoise(X(:, end), F(end), G(:, end), ' ...
        'eye(2), {evals}, 2, [], [], [], -inf(2, 1), config, weights)']);

    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);
    verifyTrue(testCase, contains(diagnostics, ...
        'Using 2 of 2 dimensions (0 removed); S_bar is well-conditioned; regularization applied: no.'));
end

function testIllConditionedModelContinuesWithOrWithoutSpreadCheck(testCase)
    runBothMethods(testCase, @illConditionedModelContinuesWithOrWithoutSpreadCheckForMethod);
end

function illConditionedModelContinuesWithOrWithoutSpreadCheckForMethod(testCase, method)
    X = [-2 -1 0 1 2;
         0.3 * [-2 -1 0 1 2] + 1e-7 * [0 1 -1 1 0]];

    f = @(x) -(x(1)-1)^2 - x(2)^2;
    g = @(x) [-2*(x(1)-1); -2*x(2)];
    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));
    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    evals.X = X;
    evals.F = F;
    evals.G = G;
    config.fixed_or_exact = method;
    config.denoise_check_spread = false;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    lastwarn('');
    [diagnostics, d] = evalc(['denoise(X(:, end), F(end), G(:, end), ' ...
        'eye(2), {evals}, 2, [], [], [], -inf(2, 1), config, weights)']);
    [~, warningId] = lastwarn;

    if method == 0
        verifyEqual(testCase, warningId, 'fixed_point:noConvergence');
    else
        verifyEmpty(testCase, warningId);
    end
    verifyTrue(testCase, contains(diagnostics, ...
        'Using 2 of 2 dimensions (0 removed); S_bar is ill-conditioned; regularization applied: no.'));
    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);

    config.denoise_check_spread = true;
    lastwarn('');
    [diagnostics, d] = evalc(['denoise(X(:, end), F(end), G(:, end), ' ...
        'eye(2), {evals}, 2, [], [], [], -inf(2, 1), config, weights)']);
    [~, warningId] = lastwarn;

    if method == 0
        verifyEqual(testCase, warningId, 'fixed_point:noConvergence');
    else
        verifyEmpty(testCase, warningId);
    end
    verifyTrue(testCase, contains(diagnostics, ...
        'Using 2 of 2 dimensions (0 removed); S_bar is ill-conditioned; regularization applied: no.'));
    verifyTrue(testCase, all(isfinite(d)));
    verifyGreaterThan(testCase, norm(d), 0);
end

function testMultipleEvaluationHistories(testCase)
    runBothMethods(testCase, @multipleEvaluationHistoriesForMethod);
end

function multipleEvaluationHistoriesForMethod(testCase, method)
    % Kvadratisk målfunktion
    [f, g] = makeFunction(1);

    X = [0 1 -1 0 0.5 -0.5 0.3 0.1;
         0 0  0 1 -1  0.5 -0.2 0.2];

    F = zeros(1, size(X, 2));
    G = zeros(2, size(X, 2));

    for i = 1:size(X, 2)
        F(i) = f(X(:, i));
        G(:, i) = g(X(:, i));
    end

    % Alla observationer i en historikpost
    evalsAll.X = X;
    evalsAll.F = F;
    evalsAll.G = G;

    % Samma observationer fördelade på två historikposter
    evals1.X = X(:, 1:4);
    evals1.F = F(1:4);
    evals1.G = G(:, 1:4);

    evals2.X = X(:, 5:8);
    evals2.F = F(5:8);
    evals2.G = G(:, 5:8);

    x = X(:, end);
    config.fixed_or_exact = method;
    weights = struct('w_xi', 1, 'wbar_xi', 1);

    % Kör med en respektive två historikposter
    dAll = denoise(x, F(end), G(:,end), ...
        eye(2), {evalsAll}, 2, [], [], [], ...
        -inf(2,1), config, weights);

    dSplit = denoise(x, F(end), G(:,end), ...
        eye(2), {evals1, evals2}, 2, [], [], [], ...
        -inf(2,1), config, weights);

    % Samma mätpunkter ska ge samma resultat
    verifyEqual(testCase, dSplit, dAll, ...
        'AbsTol', 1e-10);

    % Resultatet ska vara en användbar sökriktning
    verifyTrue(testCase, all(isfinite(dSplit)));
    verifyEqual(testCase, norm(dSplit), 1, ...
        'AbsTol', 1e-10);
end

function checkDenoising(testCase, f, g, seed, method)
% Sample a small cloud around one point and add modest measurement noise.
    previousRng = rng;
    rngCleanup = onCleanup(@() rng(previousRng)); %#ok<NASGU>
    rng(seed, 'twister');

    center = [0.35; -0.2];
    sampleCount = 31;
    cloudRadius = 0.12;

    % Keep the centre as the final sample because the model is centred there.
    X = [center + cloudRadius * randn(2, sampleCount - 1), center];
    F = zeros(1, sampleCount);
    G = zeros(2, sampleCount);

    for sample = 1:sampleCount
        F(sample) = f(X(:, sample));
        G(:, sample) = g(X(:, sample));
    end

    % Add independent noise to the function and gradient measurements.
    trueGradient = g(center);
    functionNoise = 0.01 * randn(size(F));
    gradientNoise = 0.08 * randn(size(G));

    % Make the centre gradient noticeably noisy so the test can check that
    % information from the surrounding cloud improves its direction.
    perpendicular = [-trueGradient(2); trueGradient(1)];
    perpendicular = perpendicular / norm(perpendicular);
    gradientNoise(:, end) = 0.6 * norm(trueGradient) * perpendicular;

    noisyF = F + functionNoise;
    noisyG = G + gradientNoise;

    % denoise's other inputs are not needed for this isolated test. Identity
    % directions make it use the full two-dimensional sample cloud.
    evals.X = X;
    evals.F = noisyF;
    evals.G = noisyG;
    estimatedDirection = denoise(center, noisyF(end), noisyG(:, end), ...
        eye(2), {evals}, 2, [], [], [], -inf(2, 1), ...
        struct('fixed_or_exact', method), struct('w_xi', 1, 'wbar_xi', 1));

    trueDirection = trueGradient / norm(trueGradient);
    noisyCenterDirection = noisyG(:, end) / norm(noisyG(:, end));

    % Compare directions, not gradient magnitudes: denoise returns a unit
    % search direction rather than the fitted gradient itself.
    rawError = norm(noisyCenterDirection - trueDirection);
    denoisedError = norm(estimatedDirection - trueDirection);

    verifyLessThan(testCase, denoisedError, rawError);
    verifyLessThan(testCase, denoisedError, 0.25);
end

function runBothMethods(testCase, testFunction)
    for method = [0, 1]
        testFunction(testCase, method);
    end
end

function [f, g] = makeFunction(whichFunction)
% Three inexpensive objectives: quadratic and two smooth nonquadratics.
    H = [2.0, 0.3; 0.3, 1.4];
    b = [0.8; 0.6];

    switch whichFunction
        case 1
            f = @(x) 0.5 * x' * H * x + b' * x;
            g = @(x) H * x + b;
        case 2
            f = @(x) 0.5 * x' * H * x + b' * x + ...
                0.1 * (x(1)^3 - 0.5 * x(2)^3);
            g = @(x) H * x + b + [0.3 * x(1)^2; -0.15 * x(2)^2];
        case 3
            f = @(x) 0.5 * x' * H * x + b' * x + ...
                0.15 * sin(x(1)) + 0.1 * cos(x(2));
            g = @(x) H * x + b + [0.15 * cos(x(1)); -0.1 * sin(x(2))];
        otherwise
            error('Unknown test function number.');
    end
end
