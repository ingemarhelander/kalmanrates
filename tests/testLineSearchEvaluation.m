classdef testLineSearchEvaluation < matlab.unittest.TestCase
    % testLineSearchEvaluation - Tester för utvärderingssviten i
    % scripts/lineSearchEval (#97): att testproblemen, räknaren och
    % körningarna mäter det de ska. Själva jämförelsen körs med
    % runLineSearchEvaluation, inte här.
    %
    % Kör från projektroten med:  setupPaths; runtests('tests/testLineSearchEvaluation.m')

    methods (TestClassSetup)
        function addPaths(testCase)
            testDir = fileparts(mfilename('fullpath'));
            root = fileparts(testDir);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'scripts', 'lineSearchEval')));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root, 'model')));
        end
    end

    methods (Test)
        function stubCountsAndPathIsRestored(testCase)
            evalDir = fileparts(which('lineSearchEvalPaths'));
            stubFile = fullfile(evalDir, 'stubs', 'kalmanObj.m');
            cleanup = lineSearchEvalPaths();
            testCase.verifyEqual(which('kalmanObj'), stubFile);
            K = struct('fun', @(x) deal(-x^2, -2*x), 'valid', @(x) true, 'counter', EvalCounter());
            for k = 1:3
                kalmanObj(k, K, 0, []);
            end
            testCase.verifyEqual(K.counter.n, 3);
            testCase.verifyTrue(valid_line_search_point(1, K, []));
            clear cleanup
            testCase.verifyNotEqual(which('kalmanObj'), stubFile);
        end

        function pseudoNoiseIsDeterministicAndStandardNormal(testCase)
            stream = RandStream('twister', 'Seed', 1);
            R = randn(stream, 1, 1);  phase = 2*pi*rand(stream);
            testCase.verifyEqual(pseudoNormal(0.3, R, phase), pseudoNormal(0.3, R, phase));
            z = arrayfun(@(a) pseudoNormal(a, R, phase), linspace(0, 1, 4000));
            testCase.verifyLessThan(abs(mean(z)), 0.1);
            testCase.verifyLessThan(abs(std(z) - 1), 0.1);
            % Närliggande punkter (som de förvalda vid tau = 1e-8) ska ge olika brus
            testCase.verifyNotEqual(pseudoNormal(1e-7, R, phase), pseudoNormal(1.25e-7, R, phase));
        end

        function lineProblemsHaveKnownMaximumAndCorrectSlope(testCase)
            cleanup = lineSearchEvalPaths(); %#ok<NASGU>
            P = lineSearchProblems();
            testCase.verifyEqual(numel(unique({P.name})), numel(P));
            for i = 1:numel(P)
                inst = lineSearchInstance(P(i), 0, 1);
                testCase.verifyGreaterThan(inst.S0True, 0, P(i).name);
                % phi* är minst lika stor som phi i alla giltiga punkter
                a = linspace(0, min(inst.alphaLimit, P(i).nanAbove), 3001);
                testCase.verifyGreaterThanOrEqual(inst.phiStar, max(P(i).phi(a)) - 1e-9*abs(inst.phiStar), P(i).name);
                testCase.verifyGreaterThan(inst.phiStar, inst.f0True, P(i).name);
                % dphi stämmer med phi (central differens)
                t = [0.1 0.37 0.62 0.9]*min(1, P(i).nanAbove);
                t = t(t > 1e-6);
                h = 1e-7;
                fd = (P(i).phi(t + h) - P(i).phi(t - h))/(2*h);
                testCase.verifyEqual(P(i).dphi(t), fd, 'RelTol', 1e-4, 'AbsTol', 1e-5*abs(inst.S0True), P(i).name);
                % Inget brus vid noiseRel = 0: K ger exakt phi
                [f, g] = inst.K.fun(0.2*min(1, P(i).nanAbove));
                testCase.verifyEqual([f g], [P(i).phi(0.2*min(1, P(i).nanAbove)) P(i).dphi(0.2*min(1, P(i).nanAbove))]);
            end
        end

        function optimizationGradientsMatchFiniteDifferences(testCase)
            P = optimizationProblems();
            for i = 1:numel(P)
                x = P(i).x0;
                [~, G] = P(i).fun(x);
                h = 1e-6*max(abs(x), 1e-3);
                Gfd = zeros(size(x));
                for j = 1:numel(x)
                    e = zeros(size(x));  e(j) = h(j);
                    Gfd(j) = (P(i).fun(x + e) - P(i).fun(x - e))/(2*h(j));
                end
                testCase.verifyLessThan(norm(G - Gfd)/norm(G), 1e-5, P(i).name);
                testCase.verifyTrue(P(i).valid(x));
                xBad = x;  xBad(P(i).varIdx(1)) = -1;
                testCase.verifyFalse(P(i).valid(xBad));
                testCase.verifyTrue(isnan(P(i).fun(xBad)));
            end
        end

        function settingsAreNewtonAndOneParameterAtATime(testCase)
            S = lineSearchSettings('all');
            names = {S.name};
            testCase.verifyEqual(numel(unique(names)), numel(names));
            testCase.verifyEqual(names{1}, 'bas');
            testCase.verifyEqual(names{end}, 'backtracking');
            poly = S(strcmp({S.method}, 'polynomial'));
            testCase.verifyTrue(all(strcmp(arrayfun(@(s) s.lsOpts.maxMethod, poly, 'UniformOutput', false), 'newton')));
            base = S(1);
            for k = 2:numel(poly)
                s = poly(k);
                nDiff = numel(changed_fields(base.lsOpts, s.lsOpts)) + ...
                        ~isequal(base.extOpts, s.extOpts);
                testCase.verifyEqual(nDiff, 1, s.name);
            end
            testCase.verifyEqual(numel(lineSearchSettings('quick')), 8);
        end

        function lineBenchmarkRunsAndIsReproducible(testCase)
            S = lineSearchSettings({'bas', 'deltaF = 10', 'backtracking'});
            opts = struct('problems', {{'kvadratisk_0.3', 'barriar_1.008', 'nan_efter_0.4'}}, ...
                          'noiseLevels', [0 1e-2], 'seeds', 1, 'progress', false);
            R1 = runLineSearchBenchmark(S, opts);
            R2 = runLineSearchBenchmark(S, opts);
            testCase.verifyEqual(height(R1), 3*3*2);
            testCase.verifyEqual(R1.error, repmat("", height(R1), 1));
            testCase.verifyEqual(R1.alpha, R2.alpha);
            testCase.verifyEqual(R1.evals, R2.evals);
            testCase.verifyTrue(all(R1.evals >= 1));
            testCase.verifyLessThanOrEqual(R1.gain, 1 + 1e-9);
            back = R1(R1.setting == "backtracking", :);
            testCase.verifyLessThanOrEqual(back.alpha, 1);
            bas = R1(R1.setting == "bas", :);
            testCase.verifyLessThan(bas.alpha, 1/0.99);
            % Utan brus når bas nästan hela den möjliga ökningen här
            testCase.verifyGreaterThan(bas.gain(bas.noise == 0), 0.95);
        end

        function optimizationBenchmarkRunsBothDirections(testCase)
            % maxIter 12 > noisy_size 10, så CG-grenen når denoise
            S = lineSearchSettings({'bas', 'backtracking'});
            R = runOptimizationBenchmark(S, struct('problems', {{'faktor_6x2'}}, ...
                'noiseLevels', 0, 'seeds', 1, 'maxIter', 12, 'progress', false));
            testCase.verifyEqual(height(R), 4);
            testCase.verifyEqual(R.error, repmat("", 4, 1));
            P = optimizationProblems();
            f0 = P(1).fun(P(1).x0);
            testCase.verifyGreaterThan(R.fFinal, f0);
            for i = 1:height(R)
                tr = R.trace{i};
                testCase.verifyEqual(tr(end, 1), R.evals(i));     % räknaren = spåret
                testCase.verifyTrue(all(diff(tr(:, 1)) >= 0));
            end
            cg = R(R.direction == "CG" & R.setting == "bas", :);
            testCase.verifyTrue(any(strcmp({cg.searches{1}.type}, 'denoise')));
            testCase.verifyGreaterThan(cg.evalsExtraExt, 0);     % main:s extra-utökning
            sd = R(R.direction == "SD", :);
            testCase.verifyEqual(sd.evalsExtraExt, [0; 0]);
            testCase.verifyEqual(min(R.fGap), 0);
        end

        function summaryAndFiguresWork(testCase)
            S = lineSearchSettings({'bas', 'backtracking'});
            L = runLineSearchBenchmark(S, struct('problems', {{'kvadratisk_0.3', 'smal_topp'}}, ...
                'noiseLevels', 0, 'progress', false));
            O = runOptimizationBenchmark(S, struct('problems', {{'variansskalor'}}, ...
                'noiseLevels', 0, 'seeds', 1, 'maxIter', 3, 'directions', {{'SD'}}, 'progress', false));
            summary = summarizeLineSearchEvaluation(L, O);
            testCase.verifyEqual(summary.line.setting, ["bas"; "backtracking"]);
            testCase.verifyEqual(size(summary.lineByProblem), [2 2]);
            testCase.verifyEqual(height(summary.opt), 2);
            testCase.verifyTrue(all(summary.opt.reached99 >= 0 & summary.opt.reached99 <= 1));
            % Andel av bästa ökningen: bästa inställningen per instans har 1
            testCase.verifyEqual(max(summary.opt.reachedMedian), 1, 'AbsTol', 1e-12);
            testCase.verifyLessThanOrEqual(summary.opt.reachedMedian, 1 + 1e-12);

            old = get(groot, 'defaultFigureVisible');
            set(groot, 'defaultFigureVisible', 'off');
            figs = plotLineSearchEvaluation(summary);
            testCase.addTeardown(@() set(groot, 'defaultFigureVisible', old));
            testCase.addTeardown(@() delete(figs));
            testCase.verifyEqual(numel(figs), 3);
        end
    end
end

function names = changed_fields(a, b)
    names = {};
    f = union(fieldnames(a), fieldnames(b));
    for i = 1:numel(f)
        if ~isfield(a, f{i}) || ~isfield(b, f{i}) || ~isequal(a.(f{i}), b.(f{i}))
            names{end+1} = f{i}; %#ok<AGROW>
        end
    end
end
