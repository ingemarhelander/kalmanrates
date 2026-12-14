% runLineSearchExperiment.m
% Kör kalmanOptimizeMain en gång per kombination av linjesökning och
% sökriktning, med samma inställningar i övrigt, och sparar varje
% linjesökning i data/lineSearchLog_<tid>_<metod>_run01.mat
% (ls_saveSearches 1). Figurerna görs sedan med plotLineSearchResults.m.
%
% Allt annat tas från kalmanOptimizeMain.config (modell, period,
% startpunkt, ls_- och ext_-raderna). Config-filen ändras inte;
% skillnaderna sätts med kalmanOptimizeMainConfigOverride.
%
% OBS: varje körning skriver över data/kalmanOptimizeResult.mat (en kopia
% med tidsstämpel sparas också, som vanligt).

% {linjesökning, sökriktning}. SD + backtracking är handledarens
% ursprungliga metod (kalmanOptimizeSD.m) och används som baslinje.
lsExpCases = {
    'polynomial',   'default'
    'backtracking', 'default'
    'derivative',   'default'
    'backtracking', 'SD'
    };
lsExpMaxIter = 30;          % iterationer per körning

for lsExpIdx = 1:size(lsExpCases, 1)
    kalmanOptimizeMainConfigOverride = struct( ...
        'lineSearch', lsExpCases{lsExpIdx, 1}, ...
        'searchDirection', lsExpCases{lsExpIdx, 2}, ...
        'maxIter', lsExpMaxIter, ...
        'numStarts', 1, ...
        'plot_live', 0, ...
        'ls_saveSearches', 1);
    fprintf('\n===== Linjesökning: %s, sökriktning: %s =====\n', ...
        lsExpCases{lsExpIdx, 1}, lsExpCases{lsExpIdx, 2});
    kalmanOptimizeMain
    close all
end
clear kalmanOptimizeMainConfigOverride
