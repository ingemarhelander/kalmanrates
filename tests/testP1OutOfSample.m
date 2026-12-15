classdef testP1OutOfSample < matlab.unittest.TestCase
    % Req 49: independent conditional-likelihood and persistence oracles.
    methods (TestMethodSetup)
        function paths(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'model')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers')));
        end
    end
    methods (Test)
        function conditionalLikelihoodIncludesGapButScoresOnlyHoldout(t)
            root = fileparts(fileparts(mfilename('fullpath')));
            temp = t.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            copyfile(fullfile(root,'tests','fixtures','p1','kalmanObj.m'),temp.Folder);
            t.applyFixture(matlab.unittest.fixtures.PathFixture(temp.Folder));
            K = modelFixture(); original = K;
            times = datenum(2020,1,1)+(0:5)';
            p = struct('insampleStart',times(1),'insampleEnd',times(2), ...
                'outOfSampleStart',times(5),'outOfSampleEnd',times(6));
            r = evaluateOutOfSample(K,times,2,1,p);
            % Test filter state starts at zero and accumulates z. Per-day
            % contribution is x*z + sum(previous z), with a mu penalty.
            % Days 3,4 warm the state, but their scores must be subtracted.
            contributions = 2*(1:6) + [0 cumsum(1:5)];
            t.verifyEqual(r.logLik,sum(contributions(5:6)));
            t.verifyEqual(r.perDay,sum(contributions(5:6))/2);
            t.verifyEqual(r.perObs,sum(contributions(5:6))/sum(K.nz(5:6)));
            t.verifyEqual(r.optimizeLogLik,sum(contributions(1:2)));
            t.verifyEqual(r.optimizePerObs,sum(contributions(1:2))/sum(K.nz(1:2)));
            t.verifyEqual(r.nDays,2);
            t.verifyEqual(K,original);
        end
        function everyRunPersistsOriginalStartAndBestPointAfterResume(t)
            s = OptimizerSandbox(t);
            root = fileparts(fileparts(mfilename('fullpath')));
            copyfile(fullfile(root,'model','evaluateOutOfSample.m'),fullfile(s.Root,'model'));
            % Retain the sandbox objective for optimization; OOS bookkeeping
            % is tested here, conditional likelihood separately above.
            s.configure(struct('insample_end','2020-01-02', ...
                'out_of_sample_start','2020-01-03','numStarts',2));
            input = fullfile(s.Root,'data','kalmanModel_2020-01-01_2020-01-03_end.mat');
            model = load(input);
            model.KI.insampleEnd = datenum(2020,1,2);
            model.KI.pcaCutoff = datenum(2020,1,3);
            save(fullfile(s.Root,'data','kalmanModel_2020-01-01_2020-01-02_end.mat'),'-struct','model');
            first = s.run();
            verifyRuns(t,first);
            file = s.saveResume(first);
            resumed = s.run(struct('start_point','resume','resume_file',file));
            verifyRuns(t,resumed);
            for k = 1:numel(first.runs)
                t.verifyEqual(resumed.history.outOfSampleRuns(k).start, ...
                    first.history.outOfSampleRuns(k).start);
            end
        end
    end
end

function verifyRuns(t,saved)
    r = saved.history.outOfSampleRuns;
    t.verifyNumElements(r,numel(saved.runs));
    for k = 1:numel(r)
        t.verifyEqual(r(k).start.optimizeLogLik,saved.runs(k).xInit(1));
        t.verifyEqual(r(k).final.optimizeLogLik,saved.runs(k).x(1));
        t.verifyEqual(r(k).final.nDays,1);
    end
    t.verifyEqual(saved.history.outOfSample,r(saved.history.bestRunIndex).final);
end

function K = modelFixture()
    K = struct('nt',6,'nz',(1:6)');
    fields = {'x','w','z','v','F','Iz','Cw','Cx','Cv','nuv','A','B','D','G', ...
        'atAll','oAll','oTAll','oIndAll','tcAll','datesStepRelAll'};
    for k = 1:numel(fields), K.(fields{k}) = num2cell((1:6)'); end
end
