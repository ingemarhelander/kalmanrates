classdef OptimizerSandbox < handle
    % Run byte-for-byte copies of production scripts in disposable storage.
    % Only kalmanObj and the input config/model are test fixtures. The real
    % loader, period selection, optimizer, line search and persistence run.
    properties
        Root
        Model
        Config
    end

    methods
        function obj = OptimizerSandbox(testCase)
            source = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            obj.Root = fullfile(temporary.Folder, 'project');
            folders = {'', 'scripts', 'scripts/functions', 'scripts/line_search', ...
                'model', 'data', 'data/raw', 'mex', 'measurement', 'tests', 'AI_Implementations'};
            for k = 1:numel(folders), mkdir(fullfile(obj.Root, folders{k})); end
            files = {'setupPaths.m', 'dataPath.m', 'scripts/kalmanOptimizeMain.m', ...
                'scripts/kalmanOptimizeSweep.m', 'scripts/plots.m', ...
                'model/readConfig.m', 'model/experimentPeriods.m', ...
                'model/loadKalmanModel.m', 'model/subsetKalmanModel.m', 'model/selectDays.m', ...
                'model/optimizerResumeContext.m'};
            for k = 1:numel(files)
                copyfile(fullfile(source, files{k}), fullfile(obj.Root, files{k}));
            end
            for folder = {'scripts/functions', 'scripts/line_search'}
                copyfile(fullfile(source, folder{1}, '*.m'), fullfile(obj.Root, folder{1}));
            end
            copyfile(fullfile(source, 'tests', 'fixtures', 'optimizer', 'kalmanObj.m'), ...
                fullfile(obj.Root, 'model', 'kalmanObj.m'));
            oldPath = path; oldRng = rng;
            oldVisibility = get(groot, 'defaultFigureVisible');
            oldFigures = findall(groot, 'Type', 'figure');
            testCase.addTeardown(@() restoreState(oldPath, oldRng, oldVisibility, oldFigures));
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(obj.Root));
            run(fullfile(obj.Root, 'setupPaths.m'));
            set(groot, 'defaultFigureVisible', 'off');
            obj.Config = struct('noisy_size', 2, 'maxIter', 1, 'mu', 0, ...
                'searchDirection', 'SD', 'numStarts', 4, 'seed', 17, ...
                'startPerturbation', 0.4, 'insample_start', '2020-01-01', ...
                'insample_end', '2020-01-03', 'start_point', 'init', ...
                'lineSearch', 'polynomial', 'ls_maxEvals', 1, 'ext_enable', 0, ...
                'plot_live', 0, 'w_xi', 1, 'wbar_xi', 1, 'fixed_or_exact', 1);
            obj.Model = struct('thetaF', 0.4, 'Sigmav', 0.2, 'Sigmaw', 0.3, ...
                'ax', -0.4, 'Sigma0', 0.5, 'Ef', 7, 'nt', 3, 'nu', 1, 'ns', 0);
            timeFields = {'x','w','z','v','F','Iz','Cw','Cx','Cv','nuv', ...
                'A','B','D','G','atAll','oAll','oTAll','oIndAll','tcAll','datesStepRelAll'};
            for k = 1:numel(timeFields)
                obj.Model.(timeFields{k}) = repmat({1}, 3, 1);
            end
            obj.Model.nz = ones(3, 1);
            obj.Model.testObjective = @(x) deal(x(1), [1; zeros(numel(x)-1, 1)]);
            obj.writeConfig(); obj.writeModel();
            assert(strcmp(which('dataPath'), fullfile(obj.Root, 'dataPath.m')));
            assert(strcmp(which('kalmanObj'), fullfile(obj.Root, 'model', 'kalmanObj.m')));
        end

        function configure(obj, values)
            names = fieldnames(values);
            for k = 1:numel(names), obj.Config.(names{k}) = values.(names{k}); end
            obj.writeConfig();
        end

        function setObjective(obj, objective)
            obj.Model.testObjective = objective;
            obj.writeModel();
        end

        function setBasePoint(obj, x)
            names = {'thetaF','Sigmav','Sigmaw','ax','Sigma0','Ef'};
            for k = 1:numel(names), obj.Model.(names{k}) = x(k); end
            obj.writeModel();
        end

        function x = basePoint(obj)
            K = obj.Model;
            x = [K.thetaF; K.Sigmav; K.Sigmaw; K.ax; K.Sigma0];
        end

        function [saved, transcript] = run(obj, override)
            if nargin < 2, override = struct(); end
            script = fullfile(obj.Root, 'scripts', 'kalmanOptimizeMain.m');
            runner = @() runMain(script, override); %#ok<NASGU>
            transcript = evalc('runner();');
            saved = load(fullfile(obj.Root, 'data', 'kalmanOptimizeResult.mat'));
        end

        function [comparison, saved] = sweep(obj, parameter, values)
            assert(strcmp(which('kalmanOptimizeSweep'), ...
                fullfile(obj.Root, 'scripts', 'kalmanOptimizeSweep.m')));
            runner = @() kalmanOptimizeSweep(parameter, values); %#ok<NASGU>
            [~, comparison] = evalc('runner()');
            saved = load(fullfile(obj.Root, 'data', 'kalmanOptimizeResult.mat'));
        end

        function file = saveResume(obj, saved)
            file = fullfile(obj.Root, 'data', 'resume_input.mat');
            save(file, '-struct', 'saved');
        end

        function progress = progress(obj)
            progress = load(fullfile(obj.Root, 'data', 'kalmanOptimizeProgress.mat'));
        end
    end

    methods (Access = private)
        function writeConfig(obj)
            file = fullfile(obj.Root, 'scripts', 'kalmanOptimizeMain.config');
            fid = fopen(file, 'w');
            assert(fid >= 0, 'Cannot create sandbox config.');
            cleanup = onCleanup(@() fclose(fid));
            names = fieldnames(obj.Config);
            for k = 1:numel(names)
                value = obj.Config.(names{k});
                if isnumeric(value), value = num2str(value, 17); end
                fprintf(fid, '%s %s\n', names{k}, value);
            end
        end

        function writeModel(obj)
            K = obj.Model;
            KI = struct('times', datenum(2020,1,1)+(0:2)', 'ricAll', {{'synthetic'}}, ...
                'insampleStart', datenum(2020,1,1), 'insampleEnd', datenum(2020,1,3), ...
                'pcaCutoff', datenum(2020,1,4));
            save(fullfile(obj.Root, 'data', ...
                'kalmanModel_2020-01-01_2020-01-03_end.mat'), 'K', 'KI');
        end
    end
end

function runMain(script, override)
    kalmanOptimizeMainConfigOverride = override; %#ok<NASGU>
    run(script);
end

function restoreState(oldPath, oldRng, oldVisibility, oldFigures)
    delete(setdiff(findall(groot, 'Type', 'figure'), oldFigures));
    set(groot, 'defaultFigureVisible', oldVisibility);
    path(oldPath); rng(oldRng);
end
