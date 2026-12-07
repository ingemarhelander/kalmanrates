classdef testOptimizerMultistartResume < matlab.unittest.TestCase
    properties
        Sandbox
    end

    properties (TestParameter)
        invalidPart = {'objective', 'gradient'};
        resumeSelection = {'all', 'best', [3 1]};
        malformedResume = {'model', 'indices', 'schema'};
        resumeFileType = {'progress', 'result'};
        incompatibleChange = {'mu', 'modelData', 'objectiveCode'};
    end

    methods (TestClassSetup)
        function addHelpers(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')), 'helpers')));
        end
    end

    methods (TestMethodSetup)
        function createSandbox(testCase)
            testCase.Sandbox = OptimizerSandbox(testCase);
        end
    end

    methods (Test)
        function sameSeedReproducesStartsAndExpectedPerturbations(testCase)
            s = testCase.Sandbox;
            first = s.run(); second = s.run();
            actual = starts(first);
            testCase.verifyEqual(starts(second), actual);
            base = s.basePoint();
            stream = RandStream('mt19937ar', 'Seed', s.Config.seed);
            expected = repmat(base, 1, s.Config.numStarts);
            for k = 2:s.Config.numStarts
                expected(:, k) = base .* exp(s.Config.startPerturbation*randn(stream, size(base)));
            end
            testCase.verifyEqual(actual, expected, 'AbsTol', 1e-12);
        end

        function differentSeedsChangePerturbedStarts(testCase)
            first = testCase.Sandbox.run(struct('seed', 17));
            second = testCase.Sandbox.run(struct('seed', 29));
            a = starts(first); b = starts(second);
            testCase.verifyEqual(a(:, 1), b(:, 1));
            testCase.verifyFalse(isequal(a(:, 2:end), b(:, 2:end)));
        end

        function zeroPerturbationKeepsEveryStartAtBase(testCase)
            saved = testCase.Sandbox.run(struct('startPerturbation', 0));
            testCase.verifyEqual(starts(saved), repmat(testCase.Sandbox.basePoint(), 1, 4));
        end

        function startsRespectMixedParameterBounds(testCase)
            saved = testCase.Sandbox.run(struct('numStarts', 20, 'startPerturbation', 2));
            x = starts(saved); lower = [-inf; 0; 0; -inf; 0];
            testCase.verifyTrue(all(isfinite(x(:))));
            testCase.verifyTrue(all(all(x >= lower)));
            testCase.verifyTrue(all(all(x([2 3 5], :) > 0)));
            testCase.verifyTrue(all(x(4, :) < 0)); % negative means are unbounded
        end

        function invalidPerturbationsAreHalvedUntilValid(testCase, invalidPart)
            s = testCase.Sandbox; base = s.basePoint(); radius = 1e-3;
            s.setObjective(@(x) restrictedObjective(x, base, radius, invalidPart));
            saved = s.run(struct('startPerturbation', 0.8));
            x = starts(saved);
            testCase.verifyTrue(all(vecnorm(x-base, Inf, 1) <= radius));
            stream = RandStream('mt19937ar', 'Seed', s.Config.seed);
            for k = 2:size(x, 2)
                z = randn(stream, size(base));
                % Accepted log-perturbation stays on the original random ray.
                step = log(x(:, k)./base)./z;
                testCase.verifyEqual(step, repmat(step(1), size(step)), 'AbsTol', 1e-10);
                testCase.verifyLessThan(step(1), 0.8);
                previous = base .* exp(2*step(1)*z);
                testCase.verifyGreaterThan(norm(previous-base, Inf), radius);
            end
        end

        function unrecoverableStartsAreSkippedAndCannotWin(testCase, invalidPart)
            s = testCase.Sandbox; base = s.basePoint();
            s.setObjective(@(x) restrictedObjective(x, base, 0, invalidPart));
            saved = s.run();
            testCase.verifyEqual(saved.history.bestRunIndex, 1);
            testCase.verifyEqual(saved.history.runObjectives, [base(1); -inf; -inf; -inf]);
            testCase.verifyEqual([saved.runs(2:end).iterations], [0 0 0]);
            testCase.verifyEqual(saved.xOpt(saved.varInd), base);
        end

        function allInvalidStartsGiveExplicitFailure(testCase)
            s = testCase.Sandbox;
            s.setObjective(@(x) deal(NaN, ones(size(x))));
            testCase.verifyError(@() s.run(), ?MException);
            progress = s.progress();
            testCase.verifyEqual([progress.runs.f], -inf(1, 4));
            testCase.verifyFalse(isfile(fullfile(s.Root, 'data', 'kalmanOptimizeResult.mat')));
        end

        function highestValidRunWinsAndSavedPointMatchesScore(testCase)
            saved = testCase.Sandbox.run();
            initial = starts(saved);
            expectedScores = initial(1, :)'+1; % exact f=x(1), one unit SD step
            [score, winner] = max(expectedScores);
            testCase.verifyEqual(saved.history.runObjectives, expectedScores, 'AbsTol', 1e-12);
            testCase.verifyEqual(saved.history.bestRunIndex, winner);
            testCase.verifyEqual(saved.runs(winner).f, score, 'AbsTol', 1e-12);
            testCase.verifyEqual(saved.xOpt(saved.varInd), saved.runs(winner).x);
            testCase.verifyEqual(saved.xOpt(1), score, 'AbsTol', 1e-12);
            testCase.verifyEqual(saved.xOpt(end), 7); % Ef is not optimized
        end

        function savesBestPointWhenFinalIterationIsWorse(testCase)
            s = testCase.Sandbox;
            configureDecliningRun(s);
            saved = s.run();
            h = saved.history;
            testCase.verifyEqual(h.fvals, [sin(0.3); sin(3.3)], 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(h.fvals(1), h.fvals(end));
            testCase.verifyEqual(saved.xOpt(1), 0.1, 'AbsTol', 1e-12);
            testCase.verifyEqual(saved.runs.f, max(h.fvals), 'AbsTol', 1e-12);
            testCase.verifyNotEqual(saved.runs.x, h.xs(:, end));
        end

        function savedParametersUseFirstColumnAndPreserveUnoptimizedValues(testCase)
            s = testCase.Sandbox;
            first = [0.8; 0.6; 0.7; -0.9; 0.4; 11];
            xOptAll = [first, 2*first];
            save(fullfile(s.Root, 'data', 'kalmanXoptAll.mat'), 'xOptAll');
            saved = testCase.verifyWarning(@() s.run(struct('start_point', 'saved', 'numStarts', 1)), ...
                'kalmanrates:NotOutOfSample');
            testCase.verifyEqual(saved.xBase, first);
            testCase.verifyEqual(saved.xStart, first);
            testCase.verifyEqual(saved.xOpt, first+[1; 0; 0; 0; 0; 0], 'AbsTol', 1e-12);
        end

        function savesIntermediateBestRatherThanInitialOrLastPoint(testCase)
            s = testCase.Sandbox;
            s.setBasePoint([0.1; 0.2; 0.3; -0.4; 0.5; 7]);
            omega = 2*pi+1;
            s.setObjective(@(x) deal(sin(omega*x(1)), ...
                [omega*cos(omega*x(1)); zeros(numel(x)-1, 1)]));
            s.configure(struct('numStarts', 1, 'maxIter', 2));
            saved = s.run();
            % Exact gradients cause steps +1 then -1. The middle point wins.
            testCase.verifyEqual(saved.runs.xs(1, :), [0.1 1.1 0.1], 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(saved.runs.fvals(2), saved.runs.fvals(1));
            testCase.verifyGreaterThan(saved.runs.fvals(2), saved.runs.fvals(3));
            testCase.verifyEqual(saved.xOpt(1), 1.1, 'AbsTol', 1e-12);
            testCase.verifyEqual(saved.runs.f, sin(omega*1.1), 'AbsTol', 1e-12);
        end

        function misalignedSavedParametersAreRejected(testCase)
            s = testCase.Sandbox; xOptAll = ones(7, 1);
            save(fullfile(s.Root, 'data', 'kalmanXoptAll.mat'), 'xOptAll');
            testCase.verifyError(@() s.run(struct('start_point', 'saved')), ...
                'kalmanrates:ModelAlignment');
        end

        function resumeSelectsRunsAndAppendsTheirPaths(testCase, resumeSelection)
            s = testCase.Sandbox; first = s.run(); file = s.saveResume(first);
            if ischar(resumeSelection) && strcmp(resumeSelection, 'all')
                chosen = 1:4;
            elseif ischar(resumeSelection)
                [~, chosen] = max([first.runs.f]);
            else
                chosen = resumeSelection;
            end
            resumed = s.run(struct('start_point', 'resume', 'resume_file', file, ...
                'resume_runs', resumeSelection, 'numStarts', 9, 'seed', 999, 'startPerturbation', 20));
            testCase.verifyEqual(resumed.resumedFrom.runs, chosen);
            testCase.verifyEqual(numel(resumed.runs), numel(chosen));
            for k = 1:numel(chosen)
                prior = first.runs(chosen(k)); current = resumed.runs(k);
                testCase.verifyEqual(current.xs(:, 1:2), prior.xs);
                testCase.verifyEqual(current.fvals(1:2), prior.fvals);
                testCase.verifyEqual(current.x, prior.x+[1; 0; 0; 0; 0], 'AbsTol', 1e-12);
                testCase.verifyEqual(numel(current.stepSizes), 2);
            end
        end

        function resumeSkipsInvalidRunsAndRejectsExplicitSelection(testCase)
            s = testCase.Sandbox; first = s.run(); first.runs(2).f = -inf;
            file = s.saveResume(first);
            resumed = s.run(struct('start_point', 'resume', 'resume_file', file, 'resume_runs', 'all'));
            testCase.verifyEqual(resumed.resumedFrom.runs, [1 3 4]);
            testCase.verifyError(@() s.run(struct('start_point', 'resume', ...
                'resume_file', file, 'resume_runs', 2)), 'kalmanrates:ResumeRuns');
        end

        function malformedResumeIsRejected(testCase, malformedResume)
            s = testCase.Sandbox; saved = s.run();
            switch malformedResume
                case 'model', saved.modelFile = 'different_model.mat'; id = 'kalmanrates:ResumeMismatch';
                case 'indices', saved.varInd = fliplr(saved.varInd); id = 'kalmanrates:ResumeMismatch';
                case 'schema', saved = rmfield(saved, 'runs'); id = 'kalmanrates:ResumeFile';
            end
            file = s.saveResume(saved);
            testCase.verifyError(@() s.run(struct('start_point', 'resume', 'resume_file', file)), id);
        end

        function completedResultResumeKeepsPreviouslyRecordedPath(testCase)
            s = testCase.Sandbox; configureDecliningRun(s);
            first = s.run(); file = s.saveResume(first);
            resumed = s.run(struct('start_point', 'resume', 'resume_file', file, 'resume_runs', 'all'));
            % Resume promises to retain the path so far, including a final
            % point worse than the saved optimum. Do not prescribe where
            % a resumed search must restart; require no history loss.
            testCase.verifyGreaterThan(size(resumed.runs.xs, 2), size(first.runs.xs, 2));
            testCase.verifyEqual(resumed.runs.xs(:, 1:2), first.runs.xs);
            testCase.verifyEqual(resumed.runs.xs(1, :), [0.1 1.1 0.1], 'AbsTol', 1e-12);
        end

        function progressResumeRetainsBestPointFromEarlierHistory(testCase)
            s = testCase.Sandbox;
            base = [0.1; 0.2; 0.3; -0.4; 0.5; 7]; s.setBasePoint(base);
            omega = 2*pi-0.1;
            s.setObjective(@(x) deal(sin(omega*x(1)), ...
                [omega*cos(omega*x(1)); zeros(numel(x)-1, 1)]));
            s.configure(struct('numStarts', 1)); s.run();
            prior = s.progress(); file = s.saveResume(prior);
            resumed = s.run(struct('start_point', 'resume', 'resume_file', file));
            testCase.verifyEqual(resumed.runs.xs(:, 1:2), prior.runs.xs);
            testCase.verifyGreaterThan(prior.runs.fvals(1), max(resumed.runs.fvals(2:end)));
            [expected, j] = max(resumed.runs.fvals);
            testCase.verifyEqual(resumed.runs.f, expected, 'AbsTol', 1e-12);
            testCase.verifyEqual(resumed.xOpt(resumed.varInd), resumed.runs.xs(:, j), 'AbsTol', 1e-12);
            testCase.verifyEqual(resumed.runs.xs(1, end), 2.1, 'AbsTol', 1e-12);
            testCase.verifyEqual(resumed.runs.g, ...
                [omega*cos(omega*0.1); zeros(4, 1)], 'AbsTol', 1e-12);
        end

        function repeatedResumeKeepsEarlierOptimumAndLastIterate(testCase, resumeFileType)
            s = testCase.Sandbox; omega = 2*pi-0.1;
            configurePeriodicRun(s, omega);
            previous = s.run();
            for attempt = 1:2
                file = resumeFile(s, previous, resumeFileType);
                current = s.run(struct('start_point', 'resume', 'resume_file', file));
                verifyAppendedPath(testCase, current, previous);
                testCase.verifyEqual(current.runs.xs(1, end), 1.1+attempt, 'AbsTol', 1e-12);
                testCase.verifyEqual(current.xOpt(1), 0.1, 'AbsTol', 1e-12);
                testCase.verifyEqual(current.runs.f, sin(omega*0.1), 'AbsTol', 1e-12);
                testCase.verifyEqual(current.runs.g, ...
                    [omega*cos(omega*0.1); zeros(4, 1)], 'AbsTol', 1e-12);
                testCase.verifyEqual(current.history.runObjectives, current.runs.f);
                previous = current;
            end
        end

        function repeatedResumeCanImprovePreviousOptimum(testCase, resumeFileType)
            s = testCase.Sandbox; omega = 2*pi+0.1;
            configurePeriodicRun(s, omega);
            previous = s.run();
            for attempt = 1:2
                file = resumeFile(s, previous, resumeFileType);
                current = s.run(struct('start_point', 'resume', 'resume_file', file));
                verifyAppendedPath(testCase, current, previous);
                expectedX = 1.1+attempt;
                testCase.verifyGreaterThan(current.runs.f, previous.runs.f);
                testCase.verifyEqual(current.xOpt(1), expectedX, 'AbsTol', 1e-12);
                testCase.verifyEqual(current.runs.f, sin(omega*expectedX), 'AbsTol', 1e-12);
                testCase.verifyEqual(current.runs.g, ...
                    [omega*cos(omega*expectedX); zeros(4, 1)], 'AbsTol', 1e-12);
                previous = current;
            end
        end

        function olderFilesWithoutPathContinueFromStoredX(testCase, resumeFileType)
            s = testCase.Sandbox; s.configure(struct('numStarts', 1));
            previous = s.run();
            if strcmp(resumeFileType, 'progress'), legacy = s.progress(); else, legacy = previous; end
            oldX = legacy.runs.x;
            legacy.runs = rmfield(legacy.runs, {'xs','fvals','normOfgrads','stepSizes'});
            file = s.saveResume(legacy);
            current = s.run(struct('start_point', 'resume', 'resume_file', file));
            testCase.verifyEqual(current.runs.xs(:, 1), oldX);
            testCase.verifyEqual(current.runs.x, oldX+[1;0;0;0;0], 'AbsTol', 1e-12);
            testCase.verifyEqual(numel(current.runs.fvals), 2);
            testCase.verifyEqual(numel(current.runs.stepSizes), 1);
            testCase.verifyEqual(current.runs.g, [1;0;0;0;0]);
        end

        function resumeBestRanksProgressByHistoricalMaximum(testCase)
            s = testCase.Sandbox; omega = 2*pi-0.1;
            configurePeriodicRun(s, omega); s.run();
            progress = s.progress();
            % Run 1's last score is ~0.495, historical best ~0.580.
            % Run 2 has score 0.54 throughout: it must not win on last scores.
            other = progress.runs;
            x = other.x; x(1) = asin(0.54)/omega;
            other.x = x; other.xInit = x; other.xs = x;
            other.f = 0.54; other.fvals = 0.54;
            other.normOfgrads = abs(omega*cos(omega*x(1))); other.stepSizes = [];
            progress.runs(2) = other; progress.numStarts = 2;
            file = s.saveResume(progress);
            current = s.run(struct('start_point','resume','resume_file',file,'resume_runs','best'));
            testCase.verifyEqual(current.resumedFrom.runs, 1);
            testCase.verifyEqual(current.runs.f, sin(omega*0.1), 'AbsTol', 1e-12);
            testCase.verifyEqual(current.runs.xs(1, end), 2.1, 'AbsTol', 1e-12);
        end

        function incompatibleResumeIsRejected(testCase, incompatibleChange)
            s = testCase.Sandbox; previous = s.run(); file = s.saveResume(previous);
            override = struct('start_point','resume','resume_file',file);
            switch incompatibleChange
                case 'mu'
                    override.mu = 0.1;
                case 'modelData'
                    s.Model.z{1} = 99;
                    s.setObjective(s.Model.testObjective); % persist altered data at the same filename
                case 'objectiveCode'
                    fid = fopen(fullfile(s.Root,'model','kalmanObj.m'), 'a');
                    assert(fid >= 0);
                    fprintf(fid, '\n%% changed objective revision\n'); fclose(fid);
            end
            testCase.verifyError(@() s.run(override), 'kalmanrates:ResumeMismatch');
            override.resume_allow_unverified = 1;
            testCase.verifyError(@() s.run(override), 'kalmanrates:ResumeMismatch');
        end

        function historicalReevaluationDoesNotRewriteObservations(testCase)
            s = testCase.Sandbox; omega = 2*pi-0.1;
            configurePeriodicRun(s, omega); s.run(); previous = s.progress();
            % Saved observations can differ slightly from a later evaluation.
            % They remain immutable; the returned optimum gets a fresh f/g pair.
            previous.runs.fvals = previous.runs.fvals+[1e-6;2e-6];
            previous.runs.normOfgrads = previous.runs.normOfgrads+[3e-6;4e-6];
            file = s.saveResume(previous);
            current = s.run(struct('start_point','resume','resume_file',file));
            testCase.verifyEqual(current.runs.fvals(1:2), previous.runs.fvals);
            testCase.verifyEqual(current.runs.normOfgrads(1:2), previous.runs.normOfgrads);
            testCase.verifyEqual(current.runs.xs(:,1:2), previous.runs.xs);
            testCase.verifyEqual(current.xOpt(1), 0.1, 'AbsTol', 1e-12);
            testCase.verifyEqual(current.runs.f, sin(omega*0.1), 'AbsTol', 1e-12);
            testCase.verifyEqual(current.runs.g, [omega*cos(omega*0.1);zeros(4,1)], 'AbsTol', 1e-12);
        end

        function unverifiedLegacyResumeRequiresExplicitOptIn(testCase, resumeFileType)
            s = testCase.Sandbox; s.configure(struct('numStarts',1));
            previous = s.run(); legacy = previous;
            if strcmp(resumeFileType,'progress'), legacy = s.progress(); end
            legacy = rmfield(legacy,'resumeContext'); file = s.saveResume(legacy);
            override = struct('start_point','resume','resume_file',file);
            testCase.verifyError(@() s.run(override), 'kalmanrates:ResumeUnverified');
            override.resume_allow_unverified = 1;
            current = testCase.verifyWarning(@() s.run(override), 'kalmanrates:ResumeUnverified');
            verifyAppendedPath(testCase, current, previous);
        end

        function resumeAllowsChangedIterationBudget(testCase)
            s = testCase.Sandbox; s.configure(struct('numStarts',1));
            previous = s.run(); file = s.saveResume(previous);
            current = s.run(struct('start_point','resume','resume_file',file,'maxIter',2));
            testCase.verifyEqual(current.runs.x, previous.runs.x+[2;0;0;0;0], 'AbsTol', 1e-12);
            testCase.verifyEqual(current.runs.xs(:,1:2), previous.runs.xs);
            testCase.verifyEqual(numel(current.runs.fvals), 4);
        end
    end
end

function x = starts(saved)
    x = cat(2, saved.runs.xInit);
end

function [f, g] = restrictedObjective(x, base, radius, invalidPart)
    f = x(1); g = [1; zeros(numel(x)-1, 1)];
    if norm(x-base, Inf) > radius
        if strcmp(invalidPart, 'objective'), f = NaN; else, g(1) = Inf; end
    end
end

function configureDecliningRun(s)
    s.setBasePoint([0.1; 0.2; 0.3; -0.4; 0.5; 7]);
    s.setObjective(@(x) deal(sin(3*x(1)), [3*cos(3*x(1)); zeros(numel(x)-1, 1)]));
    s.configure(struct('numStarts', 1));
end

function configurePeriodicRun(s, omega)
    s.setBasePoint([0.1;0.2;0.3;-0.4;0.5;7]);
    s.setObjective(@(x) deal(sin(omega*x(1)), ...
        [omega*cos(omega*x(1)); zeros(numel(x)-1,1)]));
    s.configure(struct('numStarts',1));
end

function file = resumeFile(s, previous, kind)
    if strcmp(kind, 'progress'), previous = s.progress(); end
    file = s.saveResume(previous);
end

function verifyAppendedPath(testCase, current, previous)
    n = size(previous.runs.xs, 2);
    testCase.verifySize(current.runs.xs, [5 n+1]);
    testCase.verifyEqual(current.runs.xs(:,1:n), previous.runs.xs);
    testCase.verifyEqual(current.runs.fvals(1:n), previous.runs.fvals);
    testCase.verifyEqual(numel(current.runs.stepSizes), n);
end
