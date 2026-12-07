
classdef testFindSearchDirection < matlab.unittest.TestCase

    properties (TestParameter)
        gradientScale = {1e-150, 1, 1e150};
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'scripts', 'functions')));
        end
    end

    methods (Test)

        function finiteGradientNormalizesEvenWhenItsNormOverflows(testCase)
            g = realmax * [0.75; -0.75];
            d = find_search_direction(zeros(2, 1), g, -inf(2, 1), []);
            testCase.verifyEqual(d, [1; -1]/sqrt(2), 'AbsTol', 1e-12);
        end

        function overflowingGradientPreservesOrthogonalityWithHistory(testCase)
            % The history removes no component of g, so the exact direction
            % is known independently of the Gram-Schmidt implementation.
            g = realmax * [0.75; -0.75; 0];
            D = [0; 0; 1];
            [d, retained] = find_search_direction(zeros(3, 1), g, -inf(3, 1), D);
            testCase.verifyEqual(d, [1; -1; 0]/sqrt(2), 'AbsTol', 1e-12);
            testCase.verifyEqual(D' * d, 0, 'AbsTol', 1e-12);
            testCase.verifyEqual(retained, D);
        end

        function scaledGradientPreservesProjectionAndBounds(testCase, gradientScale)
            g = gradientScale * [-3; 4; 5];
            x = [0.1; 2; 0];
            lower = [0; -inf; -inf];
            D = [0; 0; 1];
            [d, retained] = find_search_direction(x, g, lower, D);
            % Remove g(3), normalize [-3;4;0], then shorten at x(1)=0.
            testCase.verifyEqual(d, [-0.099; 0.132; 0], 'AbsTol', 1e-12);
            testCase.verifyEqual(D' * d, 0, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(g' * d, 0);
            testCase.verifyGreaterThanOrEqual(x+d, lower);
            testCase.verifyEqual(retained, D);
        end

        function zeroGradientIsFiniteWithAndWithoutHistory(testCase)
            for history = {[], [0; 0; 1]}
                D = history{1};
                [d, retained] = find_search_direction( ...
                    [0.1; 2; 0], zeros(3, 1), [0; -inf; -inf], D);
                testCase.verifyEqual(d, zeros(3, 1));
                testCase.verifyEqual(retained, D);
            end
        end

        function overflowingGradientInSpanPrunesHistory(testCase)
            g = realmax * [0.75; 0.75; 0];
            D = [1; 1; 0]/sqrt(2);
            [d, retained] = find_search_direction(zeros(3, 1), g, -inf(3, 1), D);
            testCase.verifyEqual(d, D, 'AbsTol', 1e-12);
            testCase.verifyEmpty(retained);
        end

        function initialDirectionIsNormalizedGradient(testCase)
            x = [0; 0];
            g = [3; 4];
            xLbd = [-inf; -inf];
            D = [];

            d = find_search_direction(x, g, xLbd, D);

            testCase.verifyEqual(d, [0.6; 0.8], ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(norm(d), 1, ...
                'AbsTol', 1e-12);
        end

        function newDirectionIsOrthogonal(testCase)
            x = zeros(3, 1);
            g = [2; 3; 4];
            xLbd = -inf(3, 1);
            D = [1; 0; 0];

            d = find_search_direction(x, g, xLbd, D);

            testCase.verifyEqual(D' * d, 0, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(norm(d), 1, ...
                'AbsTol', 1e-12);
        end

        function directionRespectsLowerBounds(testCase)
            x = [0.1; 2];
            g = [-2; 1];
            xLbd = [0; -inf];
            D = [];

            d = find_search_direction(x, g, xLbd, D);

            % alpha = 1 ska vara tillåtet
            testCase.verifyGreaterThanOrEqual( ...
                x + d, xLbd);

            % Sökriktningen ska fortfarande vara en uppåtriktning
            testCase.verifyGreaterThan(g' * d, 0);
        end

        function gradientInPreviousSpanResetsHistory(testCase)
            x = zeros(3, 1);
            g = [3; 4; 0];
            xLbd = -inf(3, 1);

            % Gradientens riktning finns redan i D
            D = [0.6; 0.8; 0];

            [d, Dnew] = find_search_direction(x, g, xLbd, D);

            % Algoritmen ska återgå till normaliserad gradient
            testCase.verifyEqual(d, g / norm(g), ...
                'AbsTol', 1e-12);

            % Historiken ska nollställas
            testCase.verifyEmpty(Dnew);

            % Riktningen ska fortfarande vara en uppåtriktning
            testCase.verifyGreaterThan(g' * d, 0);
        end
    end
end
