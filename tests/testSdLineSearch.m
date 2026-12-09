classdef testSdLineSearch < matlab.unittest.TestCase
    % Component integration, using the same mode-dependent normalization as
    % kalmanOptimizeMain. No market data, model object or MEX is used.

    properties (TestParameter)
        searchMethod = {'polynomial', 'backtracking'};
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            testDir = fileparts(mfilename('fullpath'));
            root = fileparts(testDir);
            for folder = {'functions', 'line_search'}
                testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                    fullfile(root, 'scripts', folder{1})));
            end
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(testDir, 'stubs')));
            testCase.assertEqual(which('kalmanObj'), fullfile(testDir, 'stubs', 'kalmanObj.m'));
        end
    end

    methods (Test)
        function recoversKnownQuadraticMaximum(testCase, searchMethod)
            % f = -||x-target||^2, so the exact maximum is f=0 at target.
            % SD has norm 1 for polynomial, norm 0.6 for backtracking.
            % Backtracking must reject alpha=1 and accept alpha=1/2.
            target = [0.18; 0.24];
            K = @(z) deal(-sum((z-target).^2), -2*(z-target));
            x = zeros(2, 1);
            [f, g] = K(x);
            d = find_sd_direction(x, g, -inf(2, 1), strcmp(searchMethod, 'polynomial'));
            [alpha, xNew, fNew, gNew, evals] = search(searchMethod, x, f, g, d, K);
            testCase.verifyEqual(xNew, x + alpha*d, 'AbsTol', 1e-12);
            [expectedF, expectedG] = K(xNew);
            testCase.verifyEqual(fNew, expectedF, 'AbsTol', 1e-12);
            testCase.verifyEqual(gNew, expectedG, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(fNew, f);
            if strcmp(searchMethod, 'backtracking')
                testCase.verifyEqual(alpha, 0.5, 'AbsTol', 1e-12);
                testCase.verifyEqual(xNew, target, 'AbsTol', 1e-12);
                testCase.verifyEqual(evals.X(:, 2), x+d, 'AbsTol', 1e-12);
                testCase.verifyEqual(size(evals.X, 2), 3);
            else
                % Existing search stops near a previously measured point;
                % a 0.05 alpha tolerance is its established integration bound.
                testCase.verifyEqual(alpha, 0.3, 'AbsTol', 0.05);
                testCase.verifyEqual(fNew, max(evals.F(2:end)));
                testCase.verifyNotEmpty(evals.fit);
            end
        end

        function allEvaluatedPointsRespectVarianceBound(testCase, searchMethod)
            % Unconstrained optimum x(1)=-1 lies outside x(1)>=0. The best
            % point on the allowed SD segment is therefore its endpoint.
            K = @boundedObjective;
            x = [0.1; 0];
            lower = [0; -inf];
            [f, g] = K(x);
            d = find_sd_direction(x, g, lower, strcmp(searchMethod, 'polynomial'));
            [alpha, xNew, fNew, gNew, evals] = search(searchMethod, x, f, g, d, K);
            testCase.verifyEqual(alpha, 1, 'AbsTol', 1e-12);
            testCase.verifyEqual(xNew, [0.001; 0], 'AbsTol', 1e-12);
            testCase.verifyEqual(fNew, -(1.001)^2, 'AbsTol', 1e-12);
            testCase.verifyEqual(gNew, [-2.002; 0], 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(fNew, f);
            testCase.verifyTrue(all(all(evals.X >= lower)));
            testCase.verifyTrue(all(isfinite(evals.F)));
            testCase.verifyTrue(all(isfinite(evals.G(:))));
        end
    end
end

function [alpha, xNew, fNew, gNew, evals] = search(method, x, f, g, d, K)
    if strcmp(method, 'polynomial')
        [alpha, xNew, fNew, gNew, evals] = line_search_main( ...
            x, f, g, d, K, [], [], struct('verbose', 0));
    else
        transcript = evalc('[alpha, xNew, fNew, gNew, evals] = line_search(x, f, g, d, K, [], []);'); %#ok<NASGU>
    end
end

function [f, g] = boundedObjective(z)
    assert(z(1) >= 0, 'testSdLineSearch:InfeasibleEvaluation', ...
        'Line search evaluated a negative variance.');
    f = -(z(1)+1)^2 - z(2)^2;
    g = [-2*(z(1)+1); -2*z(2)];
end
