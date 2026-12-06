classdef testLineSearchStrongWolfe < matlab.unittest.TestCase

    methods (TestClassSetup)
        function addPaths(testCase)
            testDir = fileparts(mfilename('fullpath'));
            root = fileparts(testDir);
            paths = {
                fullfile(root, 'AI_Implementations')
                fullfile(root, 'scripts', 'line_search')
                fullfile(root, 'scripts', 'functions')
                fullfile(root, 'tests', 'stubs')
            };
            for k = 1:numel(paths)
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture(paths{k}));
            end
        end
    end

    methods (Test)
        function comparesWithCurrentPolynomialSearch(testCase)
            target = [0.4; 0];
            K = @(x) quadratic_objective(x, target);
            x = [0; 0];
            d = [1; 0];
            [f, g] = K(x);

            [alphaWolfe, xWolfe, fWolfe, ~, evalsWolfe] = ...
                line_search_strong_wolfe(x, f, g, d, K, [], [], ...
                struct('c2', 0.1));

            polyOpts.maxEvals = 15;
            evalc('[alphaPoly, xPoly, fPoly] = line_search_main(x, f, g, d, K, [], [], polyOpts);');

            testCase.verifyTrue(evalsWolfe.accepted, evalsWolfe.reason);
            testCase.verifyEqual(evalsWolfe.status, 'strongWolfe');
            testCase.verifyGreaterThan(fWolfe, f);
            testCase.verifyGreaterThan(fPoly, f);
            testCase.verifyLessThanOrEqual(abs(alphaWolfe - target(1)), 1e-7);
            testCase.verifyLessThanOrEqual(abs(alphaPoly - target(1)), 0.05);
            testCase.verifyEqual(xWolfe, x + alphaWolfe * d, 'AbsTol', 1e-12);
            testCase.verifyEqual(xPoly, x + alphaPoly * d, 'AbsTol', 1e-12);
            testCase.verifyLessThanOrEqual(max(evalsWolfe.A), 1);
        end

        function comparesBothMethodsAtFeasibleUpperBound(testCase)
            K = @(x) deal(x(1), [1; 0]);
            x = [0; 0];
            d = [1; 0];
            [f, g] = K(x);

            [alphaWolfe, ~, fWolfe, ~, evalsWolfe] = ...
                line_search_strong_wolfe(x, f, g, d, K, [], []);
            evalc('[alphaPoly, ~, fPoly] = line_search_main(x, f, g, d, K, [], [], struct());');

            testCase.verifyTrue(evalsWolfe.accepted, evalsWolfe.reason);
            testCase.verifyEqual(evalsWolfe.status, 'boundary');
            testCase.verifyEqual(alphaWolfe, 1);
            testCase.verifyEqual(alphaPoly, 1);
            testCase.verifyGreaterThan(fWolfe, f);
            testCase.verifyGreaterThan(fPoly, f);
        end

        function comparesEvaluationPerformanceWithPolynomialSearch(testCase)
            targets = [0.25, 0.4, 0.7];
            wolfeCalls = zeros(size(targets));
            polynomialCalls = zeros(size(targets));
            wolfeSeconds = zeros(size(targets));
            polynomialSeconds = zeros(size(targets));
            x = [0; 0];
            d = [1; 0];

            for k = 1:numel(targets)
                target = targets(k);
                K = @(x) one_dimensional_quadratic(x, target);
                [f, g] = K(x);

                timer = tic;
                [alphaWolfe, ~, fWolfe, ~, evalsWolfe] = ...
                    line_search_strong_wolfe(x, f, g, d, K, [], [], ...
                    struct('c2', 0.1));
                wolfeSeconds(k) = toc(timer);

                timer = tic;
                evalc(['[alphaPoly, ~, fPoly, ~, evalsPoly] = ' ...
                    'line_search_main(x, f, g, d, K, [], [], struct());']);
                polynomialSeconds(k) = toc(timer);

                wolfeCalls(k) = numel(evalsWolfe.A) - 1;
                polynomialCalls(k) = numel(evalsPoly.A) - 1;
                testCase.verifyTrue(evalsWolfe.accepted, evalsWolfe.reason);
                testCase.verifyGreaterThan(fWolfe, f);
                testCase.verifyGreaterThan(fPoly, f);
                testCase.verifyLessThanOrEqual(abs(alphaWolfe - target), 1e-6);
                testCase.verifyLessThanOrEqual(abs(alphaPoly - target), 0.08);
            end

            testCase.verifyLessThan(sum(wolfeCalls), sum(polynomialCalls), ...
                sprintf('Strong-Wolfe used %d evaluations; polynomial used %d.', ...
                sum(wolfeCalls), sum(polynomialCalls)));

            fprintf(['\nLine-search performance on smooth quadratics ' ...
                '(elapsed time is informational):\n']);
            fprintf('%8s %14s %14s %14s %14s\n', ...
                'alpha*', 'Wolfe evals', 'Poly evals', 'Wolfe sec', 'Poly sec');
            for k = 1:numel(targets)
                fprintf('%8.2f %14d %14d %14.4g %14.4g\n', ...
                    targets(k), wolfeCalls(k), polynomialCalls(k), ...
                    wolfeSeconds(k), polynomialSeconds(k));
            end
        end

        function rejectsNonAscentDirectionWithoutMoving(testCase)
            K = @(x) deal(-sum(x.^2), -2*x);
            x = [0; 0];
            [f, g] = K(x);

            [alpha, xNew, fNew, gNew, evals] = ...
                line_search_strong_wolfe(x, f, g, [1; 0], K, [], []);

            testCase.verifyEqual(alpha, 0);
            testCase.verifyEqual(xNew, x);
            testCase.verifyEqual(fNew, f);
            testCase.verifyEqual(gNew, g);
            testCase.verifyFalse(evals.accepted);
            testCase.verifyEqual(evals.status, 'nonAscent');
            testCase.verifyEqual(numel(evals.A), 1);
        end

        function failedSearchDoesNotReturnInvalidTrial(testCase)
            K = @(x) invalid_above_threshold(x, 0.6);
            x = [0; 0];
            [f, g] = K(x);

            [alpha, xNew, fNew, ~, evals] = ...
                line_search_strong_wolfe(x, f, g, [1; 0], K, [], [], ...
                struct('maxEvals', 8));

            testCase.verifyFalse(evals.accepted);
            testCase.verifyEqual(alpha, 0);
            testCase.verifyEqual(xNew, x);
            testCase.verifyEqual(fNew, f);
            testCase.verifyTrue(any(~isfinite(evals.F(2:end))));
        end

        function rejectsMalformedOptions(testCase)
            testCase.verifyError(@() line_search_strong_wolfe( ...
                [0; 0], 0, [1; 0], [1; 0], @(x) deal(-x(1)^2, [-2*x(1); 0]), ...
                [], [], struct('unknownOption', 1)), ...
                'line_search_strong_wolfe:unknownOption');
        end
    end
end

function [f, g] = quadratic_objective(x, target)
    delta = x - target;
    f = -0.5 * (delta(1)^2 + 2 * delta(2)^2);
    g = [-delta(1); -2 * delta(2)];
end

function [f, g] = one_dimensional_quadratic(x, target)
    delta = x(1) - target;
    f = -0.5 * delta^2;
    g = [-delta; 0];
end

function [f, g] = invalid_above_threshold(x, threshold)
    if x(1) > threshold
        f = Inf;
        g = [NaN; NaN];
    else
        f = x(1);
        g = [1; 0];
    end
end
