classdef testDenoiseRobust < matlab.unittest.TestCase

    methods (TestClassSetup)
        function addImplementationPath(testCase)
            root = fileparts(fileparts(mfilename('fullpath')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'AI_Implementations')));
            testCase.applyFixture( ...
                matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'scripts', 'functions')));
        end
    end

    methods (Test)
        function recoversKnownAscentDirectionWithAnOutlier(testCase)
            center = [0.25; -0.5];
            trueGradient = [2; -1];
            hessian = [2, 0.3; 0.3, 1];
            [offsetX, offsetY] = ndgrid(-2:1:2, -2:1:2);
            offsets = [offsetX(:)'; offsetY(:)'];
            X = center + offsets;
            F = trueGradient' * offsets - ...
                0.5 * sum(offsets .* (hessian * offsets), 1);
            G = trueGradient - hessian * offsets;

            outlierIndex = 1;
            F(outlierIndex) = F(outlierIndex) + 1e4;
            G(:, outlierIndex) = G(:, outlierIndex) + [1e4; -1e4];

            evals = struct('X', X, 'F', F, 'G', G);
            config = struct('fixed_or_exact', 1);
            weights = struct('w_xi', 1, 'wbar_xi', 1);
            robustDirection = denoise_robust(center, 0, trueGradient, eye(2), ...
                {evals}, 2, [], [], [], -inf(2, 1), config, weights);
            originalDirection = denoise(center, 0, trueGradient, eye(2), ...
                {evals}, 2, [], [], [], -inf(2, 1), config, weights);

            expectedDirection = trueGradient / norm(trueGradient);
            robustCosine = expectedDirection' * robustDirection;
            originalCosine = expectedDirection' * originalDirection;
            testCase.verifyGreaterThan(robustCosine, 0.98);
            testCase.verifyGreaterThan(robustCosine, originalCosine);
        end

        function robustFitOutperformsLegacyAcrossSeveralOutlierPatterns(testCase)
            center = [0.25; -0.5];
            trueGradient = [2; -1];
            hessian = [2, 0.3; 0.3, 1];
            [offsetX, offsetY] = ndgrid(-2:1:2, -2:1:2);
            offsets = [offsetX(:)'; offsetY(:)'];
            X = center + offsets;
            cleanF = trueGradient' * offsets - ...
                0.5 * sum(offsets .* (hessian * offsets), 1);
            cleanG = trueGradient - hessian * offsets;
            cases = {
                [1, 2, 3], [], 'function-value outliers';
                [], [1, 2, 3], 'gradient outliers';
                [1, 2, 3, 4, 5], [1, 2, 3, 4, 5], 'five joint outliers'
            };
            config = struct('fixed_or_exact', 1);
            weights = struct('w_xi', 1, 'wbar_xi', 1);
            expectedDirection = trueGradient / norm(trueGradient);

            for k = 1:size(cases, 1)
                F = cleanF;
                G = cleanG;
                valueOutliers = cases{k, 1};
                gradientOutliers = cases{k, 2};
                F(valueOutliers) = F(valueOutliers) + 1e4;
                if ~isempty(gradientOutliers)
                    G(:, gradientOutliers) = G(:, gradientOutliers) + ...
                        repmat([1e4; -1e4], 1, numel(gradientOutliers));
                end

                evals = struct('X', X, 'F', F, 'G', G);
                robustDirection = denoise_robust(center, 0, trueGradient, ...
                    eye(2), {evals}, 2, [], [], [], -inf(2, 1), config, weights);
                originalDirection = denoise(center, 0, trueGradient, ...
                    eye(2), {evals}, 2, [], [], [], -inf(2, 1), config, weights);

                robustCosine = expectedDirection' * robustDirection;
                originalCosine = expectedDirection' * originalDirection;
                testCase.verifyGreaterThan(robustCosine, 0.9, cases{k, 3});
                testCase.verifyGreaterThan(robustCosine, originalCosine, cases{k, 3});
            end
        end
    end
end
