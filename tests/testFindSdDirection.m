classdef testFindSdDirection < matlab.unittest.TestCase
    % SD maximizes the objective: its direction has the gradient's sign.
    % Bounds may shorten the whole vector after optional normalization.

    properties (TestParameter)
        normalizeDirection = {false, true};
        gradientScale = {1e-150, 1, 1e150};
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'scripts', 'functions')));
        end
    end

    methods (Test)
        function defaultAndEmptyOptionUseRawGradient(testCase)
            x = zeros(3, 1);
            g = [3; -4; 0];
            lower = -inf(3, 1);
            testCase.verifyEqual(find_sd_direction(x, g, lower), g);
            testCase.verifyEqual(find_sd_direction(x, g, lower, []), g);
        end

        function preservesAscentAndScale(testCase, normalizeDirection, gradientScale)
            g = gradientScale * [3; -4; 0];
            d = find_sd_direction(zeros(3, 1), g, -inf(3, 1), normalizeDirection);
            if normalizeDirection
                expected = [0.6; -0.8; 0];
            else
                expected = g;
            end
            testCase.verifyEqual(d, expected, 'RelTol', 1e-12);
            testCase.verifyGreaterThan(g' * d, 0);
            testCase.verifySize(d, size(g));
        end

        function tightestBoundScalesEveryComponent(testCase, normalizeDirection)
            % Ratios to the two finite bounds differ; component 2 binds.
            % Normalization must happen before bound scaling. In both modes
            % the same boundary-limited vector results, with 1% slack.
            x = [2.4; 0.3; -7];
            lower = [2; 0; -inf];
            g = [-2; -3; 4];
            d = find_sd_direction(x, g, lower, normalizeDirection);
            testCase.verifyEqual(d, 0.099*g, 'AbsTol', 1e-14);
            testCase.verifyEqual(x(2) + d(2), 0.003, 'AbsTol', 1e-14);
            testCase.verifyGreaterThan(g' * d, 0);
            % All points on the permitted segment must remain feasible.
            points = x + d*[0 0.25 0.5 0.75 1];
            testCase.verifyTrue(all(all(points >= lower)));
        end

        function inactiveBoundsDoNotShortenDirection(testCase, normalizeDirection)
            x = [2; 5; -2];
            lower = [2; 0; -inf];
            g = [3; 0; -4];
            d = find_sd_direction(x, g, lower, normalizeDirection);
            expected = g;
            if normalizeDirection, expected = g/5; end
            testCase.verifyEqual(d, expected, 'AbsTol', 1e-14);
        end

        function zeroGradientStaysFiniteAndZero(testCase, normalizeDirection)
            d = find_sd_direction([0; 2], zeros(2, 1), [0; -inf], normalizeDirection);
            testCase.verifyEqual(d, zeros(2, 1));
            testCase.verifyTrue(all(isfinite(d)));
        end

        function outwardDirectionAtActiveBoundCannotMove(testCase, normalizeDirection)
            % The current algorithm scales the whole SD vector; it does not
            % project individual components onto the feasible tangent cone.
            d = find_sd_direction([0; 2], [-3; 4], [0; -inf], normalizeDirection);
            testCase.verifyEqual(d, zeros(2, 1));
        end

        function nanGradientIsRejected(testCase, normalizeDirection)
            % Production currently throws an error without an identifier.
            testCase.verifyError(@() find_sd_direction( ...
                [1; 2], [NaN; 1], [0; -inf], normalizeDirection), ?MException);
        end

        function finiteGradientNormalizesEvenWhenItsNormOverflows(testCase)
            % Every input and every expected output component is finite.
            % The mathematical unit vector exists although norm(g) > realmax.
            g = realmax * [0.75; -0.75];
            d = find_sd_direction(zeros(2, 1), g, -inf(2, 1), true);
            testCase.verifyEqual(d, [1; -1]/sqrt(2), 'AbsTol', 1e-12);
        end
    end
end
