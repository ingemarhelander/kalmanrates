classdef testLineSearchDerivative < matlab.unittest.TestCase
    % line_search_derivative: handledarens backtracking där steget bedöms
    % efter derivatans tecken i stället för efter förbättring av F.
    % Påhittade målfunktioner via stubbens kalmanObj; inget Kalmanfilter,
    % data eller mex.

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
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(testDir, 'helpers')));
            testCase.assertEqual(which('kalmanObj'), fullfile(testDir, 'stubs', 'kalmanObj.m'));
        end
    end

    methods (Test)
        function halvesUntilDerivativeTurnsPositive(testCase)
            % F kvadratisk längs d med topp i alpha = 0.5. I alpha = 1 är
            % derivatan negativ; i 0.5 är den 0, så 0.5 godtas.
            target = [0.18; 0.24];
            K = @(z) deal(-sum((z-target).^2), -2*(z-target));
            [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(K, zeros(2, 1), -inf(2, 1));
            testCase.verifyEqual(alpha, 0.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(xNew, target, 'AbsTol', 1e-12);
            testCase.verifyEqual(size(evals.X, 2), 3);
            verifyConsistent(testCase, K, alpha, xNew, fNew, gNew, x, f, d);
        end

        function rejectsBetterPointPastTheTop(testCase)
            % F = log(z) - z, topp i z = 1, start z = 0.2, d = 4. alpha 1,
            % 1/2 och 1/4 ger bättre F men negativ derivata; 1/8 (z = 0.7)
            % har positiv derivata och godtas. Backtracking tar 1/2.
            K = @(z) deal(log(z) - z, 1/z - 1);
            [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(K, 0.2, 0);
            testCase.verifyEqual(evals.X(2:end), 0.2 + [1 1/2 1/4 1/8]*d, 'AbsTol', 1e-12);
            testCase.verifyEqual(alpha, 1/8, 'AbsTol', 1e-12);
            testCase.verifyGreaterThanOrEqual(gNew'*d, 0);
            verifyConsistent(testCase, K, alpha, xNew, fNew, gNew, x, f, d);

            g = 4;
            alphaBacktracking = NaN;
            evalc('alphaBacktracking = line_search(x, f, g, d, K, [], []);');
            testCase.verifyEqual(alphaBacktracking, 0.5, 'AbsTol', 1e-12);
        end

        function positiveDerivativeInFirstStepIsAccepted(testCase)
            % Första steget 100/(g'*d) = 0.0625 ligger före toppen (0.5):
            % derivatan är positiv och steget godtas direkt.
            K = @(z) deal(-(z-20)^2, -2*(z-20));
            [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(K, 0, -inf);
            testCase.verifyEqual(alpha, 0.0625, 'AbsTol', 1e-12);
            testCase.verifyEqual(size(evals.X, 2), 2);
            verifyConsistent(testCase, K, alpha, xNew, fNew, gNew, x, f, d);
        end

        function nanObjectiveHalvesTheStep(testCase)
            % F och g är NaN bortom z = 0.5. alpha = 1 ger NaN och halveras;
            % 0.5 träffar toppen z = 0.3.
            [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(@nanBeyondHalf, 0, -inf);
            testCase.verifyTrue(isnan(evals.F(2)));
            testCase.verifyEqual(alpha, 0.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(xNew, 0.3, 'AbsTol', 1e-12);
            verifyConsistent(testCase, @nanBeyondHalf, alpha, xNew, fNew, gNew, x, f, d);
        end

        function nanObjectiveWithPositiveDerivativeIsRejected(testCase)
            % F är NaN bortom z = 0.5 men gradienten är ändlig och pekar
            % uppåt (dfNew > 0). Punkten får inte godtas; steget halveras.
            K = @nanObjectiveFiniteGradient;
            [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(K, 0, -inf);
            testCase.verifyTrue(isnan(evals.F(2)));
            testCase.verifyGreaterThan(evals.G(:, 2)'*d, 0);
            testCase.verifyEqual(alpha, 0.5, 'AbsTol', 1e-12);
            testCase.verifyTrue(isfinite(fNew));
            verifyConsistent(testCase, K, alpha, xNew, fNew, gNew, x, f, d);
        end

        function allEvaluatedPointsRespectVarianceBound(testCase)
            % Toppen x(1) = -1 ligger utanför x(1) >= 0. d är skalad så att
            % alpha = 1 är sista tillåtna punkten; derivatan är positiv där.
            lower = [0; -inf];
            [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(@boundedObjective, [0.1; 0], lower);
            testCase.verifyEqual(alpha, 1, 'AbsTol', 1e-12);
            testCase.verifyEqual(xNew, [0.001; 0], 'AbsTol', 1e-12);
            testCase.verifyTrue(all(all(evals.X >= lower)));
            verifyConsistent(testCase, @boundedObjective, alpha, xNew, fNew, gNew, x, f, d);
        end

        function configSelectsDerivativeLineSearch(testCase)
            % Hela kalmanOptimizeMain i sandlådan med lineSearch derivative:
            % ett SD-steg på F = -(x(1)-0.6)^2 från x(1) = 0.1 ska nå 0.6.
            s = OptimizerSandbox(testCase);
            s.setBasePoint([0.1; 0.2; 0.3; -0.4; 0.5; 7]);
            s.setObjective(@(x) deal(-(x(1)-0.6)^2, [-2*(x(1)-0.6); zeros(numel(x)-1, 1)]));
            s.configure(struct('numStarts', 1, 'maxIter', 1, 'lineSearch', 'derivative'));
            [saved, transcript] = s.run();
            testCase.verifySubstring(transcript, 'Line search: derivative');
            testCase.verifyEqual(saved.xOpt(1), 0.6, 'AbsTol', 1e-12);
        end
    end
end

function [alpha, xNew, fNew, gNew, evals, x, f, d] = runSearch(K, x, lower)
    [f, g] = K(x);
    d = find_sd_direction(x, g, lower, false);   % onormerad, som originalet
    transcript = evalc('[alpha, xNew, fNew, gNew, evals] = line_search_derivative(x, f, g, d, K, [], []);'); %#ok<NASGU>
end

function verifyConsistent(testCase, K, alpha, xNew, fNew, gNew, x, f, d)
    testCase.verifyEqual(xNew, x + alpha*d, 'AbsTol', 1e-12);
    [expectedF, expectedG] = K(xNew);
    testCase.verifyEqual(fNew, expectedF, 'AbsTol', 1e-12);
    testCase.verifyEqual(gNew, expectedG, 'AbsTol', 1e-12);
    testCase.verifyGreaterThan(fNew, f);
end

function [f, g] = nanBeyondHalf(z)
    if z > 0.5
        f = NaN;  g = NaN;
    else
        f = -(z-0.3)^2;  g = -2*(z-0.3);
    end
end

function [f, g] = nanObjectiveFiniteGradient(z)
    % Topp i z = 1 (start 0, d = 2, alpha 1 -> z = 2). F är NaN för
    % z > 1.5, men g är fortfarande den ändliga, positiva 1.
    if z > 1.5
        f = NaN;  g = 1;
    else
        f = -(z-1)^2;  g = -2*(z-1);
    end
end

function [f, g] = boundedObjective(z)
    assert(z(1) >= 0, 'testLineSearchDerivative:InfeasibleEvaluation', ...
        'Line search evaluated a negative variance.');
    f = -(z(1)+1)^2 - z(2)^2;
    g = [-2*(z(1)+1); -2*z(2)];
end
