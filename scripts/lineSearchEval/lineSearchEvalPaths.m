function cleanup = lineSearchEvalPaths()
% lineSearchEvalPaths - Sökvägar för utvärderingen av linjesökningen (#97).
%
% Lägger stubs/ (räknande kalmanObj och valid_line_search_point) först på
% sökvägen, så att de skuggar model/kalmanObj.m och
% scripts/line_search/valid_line_search_point.m. Sökvägen återställs när
% det returnerade objektet försvinner, även vid fel:
%
%   cleanup = lineSearchEvalPaths();   % ... kör utvärderingen ...
%   clear cleanup                      % (eller låt funktionen ta slut)

    oldPath = path;
    evalDir = fileparts(mfilename('fullpath'));
    root = fileparts(fileparts(evalDir));
    addpath(fullfile(root, 'model'));                  % readConfig
    addpath(fullfile(root, 'scripts', 'functions'));   % sökriktningar, denoise
    addpath(fullfile(root, 'scripts', 'line_search'));
    addpath(evalDir);
    addpath(fullfile(evalDir, 'stubs'));               % sist = först på sökvägen
    cleanup = onCleanup(@() path(oldPath));
end
