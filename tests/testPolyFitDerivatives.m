classdef testPolyFitDerivatives < matlab.unittest.TestCase
    % Coefficients are in ascending powers of s. Without a pole s=t;
    % with pole c, s=-log(1-t/c). All samples stay strictly below c.

    properties (TestParameter)
        coefficients = struct('constant', 3, 'linear', [1; 2], ...
            'quadratic', [0; 0; -1], 'cubic', [1; -2; 3; -0.5]);
        pole = struct('identity', [], 'logarithmic', 2);
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'scripts', 'line_search')));
        end
    end

    methods (Test)
        function valueAndSlopeMatchAnalyticModel(testCase, coefficients, pole)
            fit = makeFit(coefficients, pole);
            t = [-0.5 0 0.5 1.8];
            [expectedValue, expectedSlope] = analyticModel(coefficients, pole, t);
            [value, slope] = eval_poly_fit(fit, t);
            testCase.verifyEqual(value, expectedValue(:), 'AbsTol', 1e-12);
            testCase.verifyEqual(slope, expectedSlope(:), 'AbsTol', 1e-12);
            for shape = {[1 4], [4 1], [2 2]}
                points = reshape(t, shape{1});
                testCase.verifyEqual(poly_value(fit, points), ...
                    reshape(expectedValue, shape{1}), 'AbsTol', 1e-12);
                testCase.verifyEqual(poly_slope(fit, points), ...
                    reshape(expectedSlope, shape{1}), 'AbsTol', 1e-12);
            end
        end

        function curvatureMatchesChainRule(testCase, coefficients, pole)
            fit = makeFit(coefficients, pole);
            % Includes the reported t=0.5, P(s)=-s^2, c=2 reproduction.
            t = [-0.5 0 0.5 1.8];
            [~, ~, expectedCurvature] = analyticModel(coefficients, pole, t);
            for shape = {[1 4], [4 1], [2 2]}
                testCase.verifyEqual(poly_curvature(fit, reshape(t, shape{1})), ...
                    reshape(expectedCurvature, shape{1}), ...
                    'AbsTol', 1e-12, 'RelTol', 1e-12);
            end
        end

        function derivativesAgreeWithCentralDifferences(testCase, coefficients, pole)
            fit = makeFit(coefficients, pole);
            t = [-0.25 0 0.5 1.8];
            % Central first differences have O(h^2)+O(eps/h) error.
            % Scale h by distance to the pole to stay inside the domain.
            h = eps^(1/3)*ones(size(t));
            if ~isempty(pole), h = h .* min(1, pole-t); end
            numericSlope = (poly_value(fit, t+h)-poly_value(fit, t-h))./(2*h);
            numericCurvature = (poly_slope(fit, t+h)-poly_slope(fit, t-h))./(2*h);
            testCase.verifyEqual(poly_slope(fit, t), numericSlope, ...
                'AbsTol', 2e-8, 'RelTol', 2e-8);
            testCase.verifyEqual(poly_curvature(fit, t), numericCurvature, ...
                'AbsTol', 2e-8, 'RelTol', 2e-8);
        end

        function emptyPoleEqualsMissingPole(testCase)
            plain = struct('y', [1; -2; 3]);
            emptyPole = struct('y', plain.y, 'pole', []);
            t = [-0.5 0; 0.5 1.8];
            testCase.verifyEqual(poly_value(emptyPole, t), poly_value(plain, t));
            testCase.verifyEqual(poly_slope(emptyPole, t), poly_slope(plain, t));
            testCase.verifyEqual(poly_curvature(emptyPole, t), poly_curvature(plain, t));
        end

        function transformationCanReverseCurvatureSign(testCase)
            % P(s)=3s-s^2 is concave in s, but at t=0, c=2:
            % d^2P(s(t))/dt^2 = (-2+3)/2^2 = +1/4.
            % Newton's c<0 safeguard must use curvature in t, not in s.
            fit = struct('y', [0; 3; -1], 'pole', 2);
            testCase.verifyEqual(poly_slope(fit, 0), 1.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(poly_curvature(fit, 0), 0.25, 'AbsTol', 1e-12);
        end

        function fittingConvertsObservedSlopesToModelCoordinates(testCase, pole)
            % Exact quadratic data verify the inverse chain rule in
            % select_poly_degree: dF/ds = (c-t)*dF/dt when a pole is used.
            y = [-2; 3; -4];
            t = linspace(-0.25, 1.8, 12);
            [F, S] = analyticModel(y, pole, t);
            opts = struct('pole', pole);
            [q, fit] = select_poly_degree(t, F, S, opts);
            testCase.verifyEqual(q, 2);
            testCase.verifyEqual(fit.pole, pole);
            testCase.verifyEqual(fit.y, y, 'AbsTol', 1e-8);
            testCase.verifyEqual(poly_value(fit, t), F, 'AbsTol', 1e-8);
            testCase.verifyEqual(poly_slope(fit, t), S, 'AbsTol', 1e-8);
        end
    end
end

function fit = makeFit(coefficients, pole)
    fit = struct('y', coefficients);
    if ~isempty(pole), fit.pole = pole; end
end

function [value, slope, curvature] = analyticModel(y, pole, t)
    s = t;
    if ~isempty(pole), s = -log(1-t/pole); end
    % MATLAB's descending-order polynomial utilities provide an independent
    % coefficient convention from the production basis-matrix evaluation.
    p = flipud(y(:));
    dp = polyder(p);
    ddp = polyder(dp);
    value = polyval(p, s);
    slope = polyval(dp, s);
    curvature = polyval(ddp, s);
    if ~isempty(pole)
        curvature = (curvature+slope)./(pole-t).^2;
        slope = slope./(pole-t);
    end
end
