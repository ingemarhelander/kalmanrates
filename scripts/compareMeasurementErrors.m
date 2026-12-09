%% compareMeasurementErrors.m
% Jämför mätfelen v efter en Kalmanfiltrering med prisfelen z i
% förfiltreringen av kurvorna (data/EUR100.mat), i baspunkter.
%
%   v(t) = z(t) - g(x(t|t)) - c(t|t)
%
% där z är de observerade OIS/EONIA-noteringarna, x(t|t) de filtrerade
% tillstånden och c kontraktsfaktorerna. Det är samma v som Kalmanfiltret
% räknar med (se den avstängda koden "Compute implied v from xUpdate" i
% clsKalmanIr.logLikelihoodEps) och samma v som kalmanPrefilterPca
% (branchen pre-filtration-again) sätter till noll för att få brusfria priser.
%
% v räknas för två parameteruppsättningar:
%   1. modellens egna parametrar, som buildKalmanModel sparar
%      (runReducedIrCurvesCls: Sigmav = 10). Det är de parametrar som
%      kalmanPrefilterPca använder i första filtreringen.
%   2. de optimerade parametrarna xOpt i data/<resultFile>.
%
% Valfritt: sätt resultFile innan skriptet körs. Bilden sparas i fig/.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
if ~exist('resultFile', 'var')
    resultFile = 'kalmanOptimizeResult.mat';
end
R = load(dataPath(resultFile));
[K, times, ricAll, KI] = loadKalmanModel(R.modelFile);
fprintf('Modell %s: %d dagar, %s till %s, %d kontrakt\n', R.modelFile, K.nt, ...
        datestr(times(1), 'yyyy-mm-dd'), datestr(times(end), 'yyyy-mm-dd'), K.nu);

% Modellens egna parametrar, i samma ordning som storeParamVec
xModel = [K.thetaF(:); K.Sigmav(:); K.Sigmaw(:); K.ax(:); K.Sigma0(:); K.Ef(:)];
sets = {'modellens parametrar (används i förfiltreringen)', xModel; ...
        'optimerade parametrar (xOpt)', R.xOpt(:)};

V = cell(1, 2);  E = cell(1, 2);
for s = 1:2
    [V{s}, E{s}] = filtered_errors(K, KI, sets{s, 2});
    sv = sqrt(sets{s, 2}(K.nx + (1:K.nu)))*1e4;
    a = abs(V{s}(:)); a = a(~isnan(a));
    b = abs(E{s}(:)); b = b(~isnan(b));
    fprintf('\n%s\n', sets{s, 1});
    fprintf('  sqrt(Sigmav): median %.3g bps (min %.3g, max %.3g)\n', median(sv), min(sv), max(sv));
    fprintf('  v efter filtrering: median |v| %.2f, 95%% %.2f, 99%% %.2f, max %.2f bps\n', ...
            median(a), prctile(a, 95), prctile(a, 99), max(a));
    fprintf('  prognosfel en dag fram: median %.2f, 95%% %.2f, max %.2f bps\n', ...
            median(b), prctile(b, 95), max(b));
end

% Prisfelen z i förfiltreringen av kurvorna, samma dagar och kontrakt
C = load(dataPath('EUR100.mat'), 'times', 'zH', 'ricAll');
[okDay, row] = ismember(floor(times), floor(C.times));
[okRic, col] = ismember(ricAll, C.ricAll);
Z = nan(K.nt, K.nu);
Z(okDay, okRic) = C.zH(row(okDay), col(okRic))*1e4;
Z(isnan(V{2}) | Z == 0) = NaN;
a = abs(Z(:)); a = a(~isnan(a));
fprintf('\nz i EUR100.mat, samma dagar och kontrakt: median %.2f, 95%% %.2f, max %.2f bps\n', ...
        median(a), prctile(a, 95), max(a));

%% Figur
t = datetime(times, 'ConvertFrom', 'datenum');
fig = figure('Position', [100 100 1200 900], 'Color', 'w');
if exist('theme', 'file'), theme(fig, 'light'); end
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact');
title(tl, sprintf('Mätfel per kontrakt och dag, %s', strrep(R.modelFile, '_', '\_')));
panels = {Z, 'z i förfiltreringen av kurvorna (EUR100.mat)'; ...
          V{1}, 'v efter filtrering, modellens parametrar (som i kalmanPrefilterPca)'; ...
          V{2}, 'v efter filtrering, optimerade parametrar'};
oos = [];
if isfield(R.periods, 'outOfSampleStart') && ~isempty(R.periods.outOfSampleStart)
    oos = datetime([R.periods.outOfSampleStart R.periods.outOfSampleEnd], 'ConvertFrom', 'datenum');
end
for p = 1:3
    ax = nexttile(tl); hold(ax, 'on');
    M = panels{p, 1};
    a = abs(M(:)); a = a(~isnan(a));
    lim = max(10, min(1e4, ceil(prctile(a, 99.5)/5)*5));
    if ~isempty(oos)
        patch(ax, [oos(1) oos(2) oos(2) oos(1)], [-lim -lim lim lim], [1 0.85 0.6], ...
              'FaceAlpha', 0.4, 'EdgeColor', 'none');
    end
    plot(ax, t, M, '.', 'MarkerSize', 5);
    yline(ax, [-4 4], ':', 'Color', [0.1 0.4 0.8]);
    if lim >= 50, yline(ax, [-50 50], '--', 'Color', [0.2 0.2 0.2]); end
    ylim(ax, [-lim lim]); grid(ax, 'on'); box(ax, 'on'); ylabel(ax, 'bps');
    title(ax, sprintf('%s: median |.| %.2f, 95%% %.2f, max %.1f bps', panels{p, 2}, ...
          median(a), prctile(a, 95), max(a)), 'FontWeight', 'normal');
end
xlabel(tl, 'En färg per kontrakt (EONIA och OIS). Prickat: ±4 bps. Streckat: ±50 bps. Skuggat: out-of-sample.');

figDir = fullfile(fileparts(mfilename('fullpath')), '..', 'fig');
if ~exist(figDir, 'dir'), mkdir(figDir); end
outFile = fullfile(figDir, 'measurementErrors.png');
exportgraphics(fig, outFile, 'Resolution', 150);
fprintf('Sparad: %s\n', outFile);

function [V, Eps] = filtered_errors(K, KI, x)
% v efter uppdatering och prognosfelet en dag fram, dag x kontrakt, i bps.
    K.storeParamVec(x);
    [~, KR] = K.logLikelihoodEps();
    V = nan(K.nt, K.nu);  Eps = nan(K.nt, K.nu);
    for t = 1:K.nt
        o = [-K.EfInt(K.oTAll{t}, :) zeros(size(K.oTAll{t}, 1), K.nc)];
        for i = 1:K.nc
            o(:, K.np+i) = -max(K.oTAll{t} - (K.datesStepRelAll{t}(i) + 1), 0)/365;
        end
        xu = KR.xUpdate{t};
        g = taylorInstrPC(K.pl, K.atAll{t}, o, K.oIndAll{t}, K.tcAll{t}, xu(1:K.ns));
        v = K.z{t} - g - K.Iz{t}*xu(K.ns+1:end);
        V(t, KI.indInstrAll{t}) = v*1e4;
        Eps(t, KI.indInstrAll{t}) = KR.eps{t}*1e4;
    end
end
