classdef testOptimizerSweepResults < matlab.unittest.TestCase
    properties (TestParameter)
        sweepMode = {'cross', 'separate'};
    end

    methods (TestClassSetup)
        function addHelpers(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'helpers')));
        end
    end

    methods (Test)
        function sweepReportsSavedBestRatherThanLastIteration(testCase)
            s = OptimizerSandbox(testCase);
            s.setBasePoint([0.1; 0.2; 0.3; -0.4; 0.5; 7]);
            s.setObjective(@(x) deal(sin(3*x(1)), [3*cos(3*x(1)); zeros(numel(x)-1, 1)]));
            s.configure(struct('numStarts', 1));
            [comparison, saved] = s.sweep('seed', [17 29]);
            % Actual objective and gradient at the saved optimum x(1)=0.1.
            % Last iterate is x(1)=1.1 with a strictly worse objective.
            testCase.verifyGreaterThan(saved.runs.f, saved.runs.fvals(end));
            testCase.verifyEqual(saved.xOpt(1), 0.1, 'AbsTol', 1e-12);
            testCase.verifyEqual(comparison.ParameterValue, [17; 29]);
            testCase.verifyEqual(comparison.Objective, repmat(sin(0.3), 2, 1), 'AbsTol', 1e-12);
            testCase.verifyEqual(comparison.GradientNorm, repmat(abs(3*cos(0.3)), 2, 1), 'AbsTol', 1e-12);
        end

        function combinationsReportMatchingBestValueAndGradient(testCase, sweepMode)
            s = OptimizerSandbox(testCase); omega = 2*pi+1;
            base = [0.1;0.2;0.3;-0.4;0.5;7]; s.setBasePoint(base);
            s.setObjective(@(x) deal(sin(omega*x(1)), ...
                [omega*cos(omega*x(1)); zeros(numel(x)-1,1)]));
            s.configure(struct('numStarts',3));
            comparison = s.sweep(struct('maxIter',[1 2],'seed',[17 29]), sweepMode);
            testCase.verifyEqual(height(comparison), 4);
            for row = 1:height(comparison)
                stream = RandStream('mt19937ar', 'Seed', comparison.seed(row));
                initial = repmat(base(1:5), 1, 3);
                for k = 2:3
                    initial(:,k) = base(1:5).*exp(0.4*randn(stream,5,1));
                end
                points = initial(1,:);
                path = points;
                for iteration = 1:comparison.maxIter(row)
                    points = points+sign(cos(omega*points));
                    path = [path points]; %#ok<AGROW>
                end
                [expectedF, j] = max(sin(omega*path));
                expectedNorm = abs(omega*cos(omega*path(j)));
                testCase.verifyEqual(comparison.Objective(row), expectedF, 'AbsTol', 1e-12);
                testCase.verifyEqual(comparison.GradientNorm(row), expectedNorm, 'AbsTol', 1e-12);
            end
        end
    end
end
