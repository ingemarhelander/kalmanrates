function [targeted, allResults] = checkP1Acceptance(outputDir)
% Run the P1 acceptance package and the complete discoverable suite.
% Known requirement violations remain failures. Never filter them out.
% Usage from the repository root: setupPaths; checkP1Acceptance;
    root = fileparts(fileparts(mfilename('fullpath')));
    if nargin < 1
        outputDir = fullfile(tempdir,'kalmanrates-p1-results');
    end
    if ~isfolder(outputDir), mkdir(outputDir); end
    oldFolder = pwd; oldPath = path; oldModules = getenv('PSModulePath');
    restore = onCleanup(@() restoreEnvironment(oldFolder,oldPath,oldModules));
    cd(root); setupPaths;
    % A PowerShell 7 host can omit the Windows PowerShell module directory
    % required by optimizerResumeContext's native Get-FileHash command.
    if ispc
        moduleDir = fullfile(getenv('SystemRoot'),'System32','WindowsPowerShell','v1.0','Modules');
        setenv('PSModulePath',[moduleDir pathsep oldModules]);
    end
    fprintf('MATLAB %s (%s)\n',version,computer);
    targeted = runtests({'tests/testP1PolynomialContracts.m', ...
        'tests/testP1OutOfSample.m','tests/testP1ParallelFailures.m', ...
        'tests/testP1OptimizerStopping.m','tests/testP1LineSearchStopping.m', ...
        'tests/testP1AiSearchComparison.m','tests/testP1PcaHoldoutIsolation.m', ...
        'tests/testP1DenoiseSubspace.m','tests/testP1DenoiseNoiseEquations.m', ...
        'tests/testP1AiDenoiseComparison.m'});
    allResults = runtests('tests');
    aiResults = runtests('AI_Tests');
    writetable(table(targeted),fullfile(outputDir,'targeted.csv'));
    writetable(table(allResults),fullfile(outputDir,'full.csv'));
    writetable(table(aiResults),fullfile(outputDir,'ai-reference.csv'));
    disp(table(targeted)); disp(table(allResults));
    disp(table(aiResults));
    assertSuccess(allResults);
    assertSuccess(aiResults);
end

function restoreEnvironment(folder,oldPath,modules)
    cd(folder); path(oldPath); setenv('PSModulePath',modules);
end
