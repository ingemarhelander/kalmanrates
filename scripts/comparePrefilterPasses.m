%% comparePrefilterPasses.m
% Mätfelen i förfiltreringen med Kalmanfiltret (kalmanPrefilterPca i
% branchen pre-filtration-again), i baspunkter, för EONIA och OIS:
%
%   v1    = z - zhat1          första filtreringen, originalpriserna z
%   brus  = zDenoised - zhat1  det x^u som kalmanPrefilterPca tar bort
%   v2    = zDenoised - zhat2  andra filtreringen, ny PCA, nya priser
%   total = z - zhat2 = v1 - brus + v2
%
% zhat = g(x(t|t)) + c(t|t), modellens pris efter uppdatering. "total" är
% skillnaden mellan de riktiga, ostädade priserna och priserna från den
% förfiltrerade modellen, det Jörgen bad om (möte 7/12 och 9/12).
%
% Kräver båda modellfilerna från buildKalmanModel med pre_filtration true:
%   data/kalmanModel_<perioder>.mat             (första filtreringen)
%   data/kalmanModel_<perioder>_prefiltered.mat (andra filtreringen)
% Båda filtreras med data_start_point på in-sample-dagarna, samma
% startpunkt som kalmanPrefilterPca och kalmanOptimizeMain (start_point
% data). Sätt prefilterRoot (projektmapp med data/) och modelFile innan
% skriptet körs för att välja andra filer.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
if ~exist('prefilterRoot', 'var')
    prefilterRoot = fullfile(fileparts(mfilename('fullpath')), '..');
end
if ~exist('modelFile', 'var')
    modelFile = 'kalmanModel_2005-08-15_2006-08-15_2007-03-01.mat';
end
[~, base] = fileparts(modelFile);
S1 = load(fullfile(prefilterRoot, 'data', modelFile), 'K', 'KI');
S2 = load(fullfile(prefilterRoot, 'data', [base '_prefiltered.mat']), 'K', 'KI');
K1 = S1.K;  K2 = S2.K;  KI = S1.KI;
optimizeIdx = selectDays(KI.times, KI.insampleStart, KI.insampleEnd);
K1 = data_start_point(K1, optimizeIdx);
K2 = data_start_point(K2, optimizeIdx);
if K1.nt ~= K2.nt || K1.nu ~= K2.nu || ~isequal(S1.KI.ricAll, S2.KI.ricAll)
    error('kalmanrates:ModelAlignment', 'The two models do not have the same days and contracts.');
end
times = KI.times(:);  ricAll = KI.ricAll;
fprintf('%s: %d dagar, %s till %s, %d kontrakt\n', modelFile, K1.nt, ...
        datestr(times(1), 'yyyy-mm-dd'), datestr(times(end), 'yyyy-mm-dd'), K1.nu);

zOrig = to_matrix(K1.z, KI, K1);
zDen  = to_matrix(K2.z, S2.KI, K2);
zhat1 = filtered_prices(K1, KI);
zhat2 = filtered_prices(K2, S2.KI);

M = struct();
M.v1    = (zOrig - zhat1)*1e4;
M.noise = (zDen  - zhat1)*1e4;
M.v2    = (zDen  - zhat2)*1e4;
M.total = (zOrig - zhat2)*1e4;
names = {'v1', 'v1: första filtreringen (z - zhat1)'; ...
         'noise', 'borttaget x^u (zDenoised - zhat1)'; ...
         'v2', 'v2: andra filtreringen (zDenoised - zhat2)'; ...
         'total', 'totalt: riktiga priser - förfiltrerade modellen (z - zhat2)'};
fprintf('\n%-62s %8s %8s %8s %9s\n', '', 'median', '95%', '99%', 'max');
for i = 1:size(names, 1)
    a = abs(M.(names{i, 1})(:)); a = a(~isnan(a));
    fprintf('%-62s %8.2f %8.2f %8.2f %9.1f\n', names{i, 2}, median(a), prctile(a, 95), prctile(a, 99), max(a));
end
fprintf('\nsqrt(Sigmav) i första modellen: %.3g bps, i andra: %.3g bps\n', ...
        1e4*sqrt(median(K1.Sigmav)), 1e4*sqrt(median(K2.Sigmav)));

% PCA före och efter
fprintf('Ef: första modellen %s, andra %s. Vinkel mellan komponenterna (grader):', ...
        mat2str(size(K1.Ef)), mat2str(size(K2.Ef)));
n = min(size(K1.Ef, 1), size(K2.Ef, 1));
for j = 1:min(size(K1.Ef, 2), size(K2.Ef, 2))
    a1 = K1.Ef(1:n, j); a2 = K2.Ef(1:n, j);
    fprintf(' %.0f', acosd(min(1, abs(a1'*a2)/(norm(a1)*norm(a2)))));
end
fprintf('\n');

% Per kontrakt, totalt fel
fprintf('\n%-12s %8s %8s %8s\n', 'kontrakt', 'med|v1|', 'med|v2|', 'med|tot|');
for j = 1:K1.nu
    fprintf('%-12s %8.2f %8.2f %8.2f\n', ricAll{j}, median(abs(M.v1(:, j)), 'omitnan'), ...
            median(abs(M.v2(:, j)), 'omitnan'), median(abs(M.total(:, j)), 'omitnan'));
end

%% Figur
t = datetime(times, 'ConvertFrom', 'datenum');
fig = figure('Position', [100 100 1200 1100], 'Color', 'w');
if exist('theme', 'file'), theme(fig, 'light'); end
tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact');
title(tl, sprintf('Förfiltrering med Kalmanfiltret (pre-filtration-again), %s', strrep(modelFile, '_', '\_')));
for p = 1:4
    ax = nexttile(tl); hold(ax, 'on');
    D = M.(names{p, 1});
    a = abs(D(:)); a = a(~isnan(a));
    lim = max(10, ceil(prctile(a, 99.5)/5)*5);
    plot(ax, t, D, '.', 'MarkerSize', 5);
    yline(ax, [-4 4], ':', 'Color', [0.1 0.4 0.8]);
    if lim >= 50, yline(ax, [-50 50], '--', 'Color', [0.2 0.2 0.2]); end
    ylim(ax, [-lim lim]); grid(ax, 'on'); box(ax, 'on'); ylabel(ax, 'bps');
    title(ax, sprintf('%s: median %.2f, 95%% %.2f, max %.1f bps', names{p, 2}, ...
          median(a), prctile(a, 95), max(a)), 'FontWeight', 'normal');
end
xlabel(tl, 'En färg per kontrakt (EONIA och OIS). Prickat: ±4 bps. Streckat: ±50 bps.');
figDir = fullfile(fileparts(mfilename('fullpath')), '..', 'fig');
if ~exist(figDir, 'dir'), mkdir(figDir); end
outFile = fullfile(figDir, 'prefilterPasses.png');
exportgraphics(fig, outFile, 'Resolution', 150);
fprintf('Sparad: %s\n', outFile);

function Z = to_matrix(zc, KI, K)
    Z = nan(K.nt, K.nu);
    for t = 1:K.nt
        Z(t, KI.indInstrAll{t}) = zc{t};
    end
end

function Zhat = filtered_prices(K, KI)
% g(x(t|t)) + c(t|t) med modellens sparade parametrar, dag x kontrakt.
    [~, KR] = K.logLikelihoodEps();
    Zhat = nan(K.nt, K.nu);
    for t = 1:K.nt
        o = [-K.EfInt(K.oTAll{t}, :) zeros(size(K.oTAll{t}, 1), K.nc)];
        for i = 1:K.nc
            o(:, K.np+i) = -max(K.oTAll{t} - (K.datesStepRelAll{t}(i) + 1), 0)/365;
        end
        xu = KR.xUpdate{t};
        g = taylorInstrPC(K.pl, K.atAll{t}, o, K.oIndAll{t}, K.tcAll{t}, xu(1:K.ns));
        Zhat(t, KI.indInstrAll{t}) = g + K.Iz{t}*xu(K.ns+1:end);
    end
end
