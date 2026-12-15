classdef testKalmanOptimizeAppModelBuild < matlab.unittest.TestCase
    % Real app/build/optimizer flow. Only data construction and dialog choice
    % are deterministic fixtures; no market data or MEX is needed here.
    properties
        Sandbox
    end
    methods (TestMethodSetup)
        function prepare(t)
            root=fileparts(fileparts(mfilename('fullpath')));
            t.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers')));
            t.Sandbox=OptimizerSandbox(t);
            t.Sandbox.configure(struct('numStarts',1));
            for file={'scripts/kalmanOptimizeApp.m','scripts/buildKalmanModel.m', ...
                    'model/evaluateOutOfSample.m'}
                copyfile(fullfile(root,file{1}),fullfile(t.Sandbox.Root,file{1}));
            end
            data=fullfile(t.Sandbox.Root,'data');
            copyfile(fullfile(data,'kalmanModel_2020-01-01_2020-01-03_end.mat'), ...
                fullfile(data,'build-template.mat'));
            writeText(fullfile(t.Sandbox.Root,'scripts','runReducedIrCurvesInit.m'),sprintf([ ...
                'save(dataPath(''build-started.mat''),''buildPeriods'');\n' ...
                'outOfSampleStartDate=buildPeriods.insampleEnd+1;\n']));
            writeText(fullfile(t.Sandbox.Root,'scripts','runReducedIrCurvesCls.m'),sprintf([ ...
                'template=load(dataPath(''build-template.mat''));\n' ...
                'K=template.K;KI=template.KI;\n']));
            writeText(fullfile(t.Sandbox.Root,'model','uiconfirm.m'),sprintf([ ...
                'function answer=uiconfirm(varargin)\n' ...
                'folder=fileparts(mfilename(''fullpath''));\n' ...
                'choice=load(fullfile(folder,''dialog-choice.mat''));\n' ...
                'prompt=varargin{2};save(fullfile(folder,''dialog-prompt.mat''),''prompt'');\n' ...
                'answer=choice.value;\nend\n']));
            setChoice(t,'Bygg modell och kör');
            rehash;
        end
    end
    methods (Test)
        function missingModelBuildsWithUiPeriodsAndPreservesConfig(t)
            original=fileread(configPath(t));f=openApp();
            setDate(f,665,380,'2020-01-02');
            setDate(f,220,320,'2020-01-03');setDate(f,665,320,'2020-01-03');
            expected=fullfile(t.Sandbox.Root,'data','kalmanModel_2020-01-01_2020-01-02_2020-01-03.mat');
            t.assertFalse(isfile(expected));pressRun(f);
            t.verifyTrue(isfile(expected));
            built=load(expected);saved=load(resultPath(t));
            t.verifyEqual(built.KI.insampleEnd,datenum(2020,1,2));
            t.verifyEqual(built.KI.pcaCutoff,datenum(2020,1,3));
            t.verifyEqual(saved.periods.modelFile,'kalmanModel_2020-01-01_2020-01-02_2020-01-03.mat');
            t.verifyEqual(saved.history.outOfSample.nDays,1);
            t.verifyTrue(contains(status(f).Text,'Körningen är klar'));
            prompt=load(fullfile(t.Sandbox.Root,'model','dialog-prompt.mat'));
            t.verifySubstring(prompt.prompt,'In-sample: 2020-01-01 till 2020-01-02');
            t.verifySubstring(prompt.prompt,'Out-of-sample: 2020-01-03 till 2020-01-03');
            t.verifyEqual(fileread(configPath(t)),original);
            t.verifyEqual(string(runButton(f).Enable),"on");
        end
        function cancelDoesNotBuildOrOptimize(t)
            original=fileread(configPath(t));setChoice(t,'Avbryt');
            f=openApp();setDate(f,665,380,'2020-01-02');pressRun(f);
            t.verifyFalse(isfile(dataPath('build-started.mat')));
            t.verifyFalse(isfile(resultPath(t)));
            t.verifyTrue(contains(status(f).Text,'avbröts'));
            t.verifyEqual(string(runButton(f).Enable),"on");
            t.verifyEqual(fileread(configPath(t)),original);
        end
        function existingModelNeedsNoBuildOrDialog(t)
            setChoice(t,'Avbryt');f=openApp();pressRun(f);
            t.verifyTrue(isfile(resultPath(t)));
            t.verifyFalse(isfile(dataPath('build-started.mat')));
            t.verifyFalse(isfile(fullfile(t.Sandbox.Root,'model','dialog-prompt.mat')));
            t.verifyTrue(contains(status(f).Text,'Körningen är klar'));
            t.verifyEqual(string(runButton(f).Enable),"on");
        end
        function invalidDatesFailBeforeBuild(t)
            original=fileread(configPath(t));f=openApp();f.Visible='on';
            setDate(f,665,380,'2020-02-31');pressRun(f);
            t.verifyFalse(isfile(dataPath('build-started.mat')));
            t.verifyFalse(isfile(resultPath(t)));
            t.verifyFalse(isfile(fullfile(t.Sandbox.Root,'model','dialog-prompt.mat')));
            t.verifyTrue(contains(status(f).Text,'Körningen misslyckades'));
            t.verifyEqual(string(runButton(f).Enable),"on");
            t.verifyEqual(fileread(configPath(t)),original);
        end
        function buildFailureRestoresButtonAndPreservesConfig(t)
            writeText(fullfile(t.Sandbox.Root,'scripts','runReducedIrCurvesInit.m'), ...
                'error(''appBuild:DataFailure'',''Synthetic data construction failure.'');');
            original=fileread(configPath(t));f=openApp();f.Visible='on';
            setDate(f,665,380,'2020-01-02');pressRun(f);
            t.verifyTrue(contains(status(f).Text,'Synthetic data construction failure'));
            t.verifyEqual(string(runButton(f).Enable),"on");
            t.verifyFalse(isfile(resultPath(t)));
            t.verifyFalse(isfile(dataPath('kalmanModel_2020-01-01_2020-01-02_end.mat')));
            t.verifyEqual(fileread(configPath(t)),original);
        end
        function missingResumeModelIsNotRebuilt(t)
            t.Sandbox.configure(struct('start_point','resume'));
            original=fileread(configPath(t));f=openApp();f.Visible='on';
            setDate(f,665,380,'2020-01-02');pressRun(f);
            t.verifyTrue(contains(status(f).Text,'ursprungliga modellen'));
            t.verifyFalse(isfile(dataPath('build-started.mat')));
            t.verifyFalse(isfile(fullfile(t.Sandbox.Root,'model','dialog-prompt.mat')));
            t.verifyFalse(isfile(resultPath(t)));
            t.verifyEqual(string(runButton(f).Enable),"on");
            t.verifyEqual(fileread(configPath(t)),original);
        end
        function changingOnlyOosStartReusesExistingModel(t)
            t.Sandbox.configure(struct('insample_end','2020-01-01', ...
                'out_of_sample_start','2020-01-02','out_of_sample_end','2020-01-03'));
            model=load(dataPath('build-template.mat'));
            model.KI.insampleEnd=datenum(2020,1,1);model.KI.pcaCutoff=datenum(2020,1,2);
            save(dataPath('kalmanModel_2020-01-01_2020-01-01_2020-01-03.mat'),'-struct','model');
            setChoice(t,'Avbryt');f=openApp();setDate(f,220,320,'2020-01-03');pressRun(f);
            saved=load(resultPath(t));
            t.verifyEqual(saved.history.outOfSample.nDays,1);
            t.verifyFalse(isfile(dataPath('build-started.mat')));
            t.verifyFalse(isfile(fullfile(t.Sandbox.Root,'model','dialog-prompt.mat')));
            t.verifyTrue(contains(status(f).Text,'Körningen är klar'));
        end
        function builderWithoutOverrideKeepsConfigPeriods(t)
            original=fileread(configPath(t));
            build(fullfile(t.Sandbox.Root,'scripts','buildKalmanModel.m'));
            started=load(dataPath('build-started.mat'));
            t.verifyEqual(started.buildPeriods.insampleEnd,datenum(2020,1,3));
            t.verifyEqual(fileread(configPath(t)),original);
        end
        function builderRejectsInvalidOverrideBeforeDataConstruction(t)
            t.verifyError(@() build(fullfile(t.Sandbox.Root,'scripts','buildKalmanModel.m'),42), ...
                'kalmanrates:InvalidBuildConfigOverride');
            t.verifyFalse(isfile(dataPath('build-started.mat')));
        end
    end
end
function f=openApp()
    clear kalmanOptimizeApp uiconfirm
    kalmanOptimizeApp;
    f=findall(groot,'Type','figure','Name','Kalmanoptimering');assert(isscalar(f));
    f.Visible='off';drawnow;
end
function setDate(f,x,y,value)
    all=findall(f);
    field=all(arrayfun(@(h) isa(h,'matlab.ui.control.EditField') && ...
        h.Position(1)==x && h.Position(2)==y,all));
    assert(isscalar(field));field.Value=value;
end
function b=runButton(f)
    b=findall(f,'Text','Kör optimering','-property','ButtonPushedFcn');assert(isscalar(b));
end
function pressRun(f)
    b=runButton(f);feval(b.ButtonPushedFcn,b,[]);drawnow;
end
function label=status(f)
    all=findall(f);
    label=all(arrayfun(@(h) isa(h,'matlab.ui.control.Label') && h.Parent==f,all));
    assert(isscalar(label));
end
function setChoice(t,value)
    save(fullfile(t.Sandbox.Root,'model','dialog-choice.mat'),'value');
end
function file=configPath(t)
    file=fullfile(t.Sandbox.Root,'scripts','kalmanOptimizeMain.config');
end
function file=resultPath(t)
    file=fullfile(t.Sandbox.Root,'data','kalmanOptimizeResult.mat');
end
function writeText(file,text)
    fid=fopen(file,'w');assert(fid>=0);cleanup=onCleanup(@() fclose(fid));fprintf(fid,'%s',text);
end
function build(script,override)
    if nargin>1,kalmanBuildModelConfigOverride=override;end %#ok<NASGU>
    run(script);
end
