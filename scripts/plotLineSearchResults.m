% plotLineSearchResults.m
% Figurer och tabeller för linjesökningen (rapportens avsnitt 5.2), från
% loggarna data/lineSearchLog_*.mat. Kör först runLineSearchExperiment.m
% (eller kalmanOptimizeMain med ls_saveSearches 1).
%
% Figurer (sparas som PNG och PDF i docs/figures/line_search/):
%   1. ls_example_<n>   En linjesökning: punkterna (förvalda, polynomets
%                       max, utökningen), det slutliga ML-polynomet och
%                       uppmätta lutningar mot polynomets derivata.
%   2. ls_per_search    Per linjesökning i polynomial-körningen: antal
%                       Kalman-körningar uppdelat på fas, första och valt
%                       steg, ökningen i F och varför sökningen stoppade.
%   3. ls_degree        Gradvalet: vald grad mot antal punkter m, slutlig
%                       grad per sökning, och skattat brus sigmaF mot
%                       ökningen i F.
%   4. ls_degree_noise  Simulering utan Kalman: andelen gradval som höjs
%                       av rent brus, med och utan korrektionen m - q - 2.
%   5. ls_comparison    Alla körningar: F mot antal Kalman-körningar och
%                       mot tid.
% En sammanfattande tabell skrivs i kommandofönstret.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
addpath(fullfile(fileparts(mfilename('fullpath')), 'line_search'));

exampleSearches = [];   % sökningsnummer i polynomial-loggen för figur 1; tom: första CG och första denoise
nNoiseTrials = 1000;    % försök per m i figur 4 (0: hoppa över figuren)
saveFigures = true;

projectRoot = fileparts(fileparts(mfilename('fullpath')));
figDir = fullfile(projectRoot, 'docs', 'figures', 'line_search');
if saveFigures && ~isfolder(figDir)
    mkdir(figDir);
end
set(groot, 'defaultAxesFontSize', 9, 'defaultLineLineWidth', 1);
pole = 1/0.99;          % alpha där första variansen blir noll

%% Ladda den senaste loggen för varje kombination av metod och sökriktning
files = dir(dataPath('lineSearchLog_*.mat'));
if isempty(files)
    error('kalmanrates:NoLineSearchLog', ...
          'Ingen data/lineSearchLog_*.mat. Kör runLineSearchExperiment först.');
end
[~, order] = sort([files.datenum], 'descend');
files = files(order);
logs = {};  keys = {};
for i = 1:numel(files)
    L = load(fullfile(files(i).folder, files(i).name));
    if isempty(L.searches), continue; end
    key = sprintf('%s|%s', lower(L.lineSearch), upper(L.searchDirection));
    if any(strcmp(keys, key)), continue; end      % äldre logg för samma fall
    L.name = case_name(L.lineSearch, L.searchDirection);
    L.fileName = files(i).name;
    logs{end+1} = L; %#ok<SAGROW>
    keys{end+1} = key; %#ok<SAGROW>
end
fprintf('Loggar:\n');
for i = 1:numel(logs)
    fprintf('  %-32s %s (%d linjesökningar)\n', logs{i}.name, logs{i}.fileName, numel(logs{i}.searches));
end
iPoly = find(startsWith(keys, 'polynomial|'), 1);
if isempty(iPoly)
    error('kalmanrates:NoPolynomialLog', 'Ingen logg med lineSearch polynomial.');
end
P = logs{iPoly}.searches;
kinds = {P.kind};

%% Figur 1: exempel på linjesökningar
if isempty(exampleSearches)
    exampleSearches = [find(strcmp(kinds, 'CG'), 1), find(strcmp(kinds, 'denoise'), 1)];
end
for n = exampleSearches(:)'
    plot_example(P(n), n, pole);
    save_fig(gcf, figDir, sprintf('ls_example_%d', n), saveFigures);
end

%% Figur 2: per linjesökning (polynomial)
N = numel(P);
nInit = min(4, [P.nBase]);
nModel = [P.nBase] - nInit;
nExt = [P.nEvals] - [P.nBase];
alpha1 = arrayfun(@(s) first_step(s), P);
dF = [P.fNew] - [P.f0];
reasons = cellfun(@reason_label, {P.reason}, 'UniformOutput', false);

fig = figure('Name', 'Linjesökning per sökning', 'Units', 'centimeters', 'Position', [2 2 17 18]);
tl = tiledlayout(fig, 4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl);
b = bar(ax, 1:N, [nInit; nModel; nExt]', 'stacked', 'BarWidth', 0.8);
b(1).FaceColor = [0.65 0.65 0.65];  b(2).FaceColor = [0 0.45 0.74];  b(3).FaceColor = [0.93 0.69 0.13];
ylabel(ax, 'Evaluations');
legend(ax, {'Initial points', 'Maxima of the polynomial', 'Extension'}, 'Location', 'northoutside', 'Orientation', 'horizontal');
mark_kinds(ax, kinds);
title(ax, '(a) Kalman evaluations per line search');

ax = nexttile(tl);
semilogy(ax, 1:N, alpha1, 'o', 'Color', [0.5 0.5 0.5]); hold(ax, 'on');
semilogy(ax, 1:N, [P.alpha], 'o', 'MarkerFaceColor', [0 0.45 0.74], 'Color', [0 0.45 0.74]);
yline(ax, 1, ':');
ylabel(ax, '\alpha');
legend(ax, {'First step \alpha^{(1)}', 'Returned step'}, 'Location', 'southeast');
mark_kinds(ax, kinds);
title(ax, '(b) First and returned step length');

ax = nexttile(tl);
pos = dF > 0;
semilogy(ax, find(pos), dF(pos), 'o', 'MarkerFaceColor', [0.47 0.67 0.19], 'Color', [0.47 0.67 0.19]); hold(ax, 'on');
semilogy(ax, find(~pos), -dF(~pos), 'v', 'MarkerFaceColor', [0.85 0.33 0.1], 'Color', [0.85 0.33 0.1]);
ylabel(ax, '|F(\alpha) - F(0)|');
legend(ax, {'Increase', 'Decrease'}, 'Location', 'northeast');
mark_kinds(ax, kinds);
title(ax, '(c) Change in the objective at the returned point');

ax = nexttile(tl);
labels = unique(reasons, 'stable');
idx = cellfun(@(r) find(strcmp(labels, r)), reasons);
plot(ax, 1:N, idx, 's', 'MarkerFaceColor', [0.3 0.3 0.3], 'Color', [0.3 0.3 0.3]);
set(ax, 'YTick', 1:numel(labels), 'YTickLabel', labels);
ylim(ax, [0.5 numel(labels) + 0.5]);
xlabel(ax, 'Line search number');
mark_kinds(ax, kinds);
title(ax, '(d) Stopping criterion');
linkaxes(findobj(fig, 'Type', 'axes'), 'x');
xlim(ax, [0.5 N + 0.5]);
save_fig(fig, figDir, 'ls_per_search', saveFigures);

%% Figur 3: gradval och brus
fig = figure('Name', 'Gradval', 'Units', 'centimeters', 'Position', [2 2 17 13]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
mAll = [];  qAll = [];
for i = 1:N
    if isempty(P(i).fit), continue; end
    mLast = numel(P(i).fit.rF);
    k = numel(P(i).qFits);
    mAll = [mAll, mLast - (k - 1:-1:0)]; %#ok<AGROW>
    qAll = [qAll, P(i).qFits]; %#ok<AGROW>
end
ax = nexttile(tl, [1 2]);
[pairs, ~, ic] = unique([mAll(:) qAll(:)], 'rows');
counts = accumarray(ic, 1);
scatter(ax, pairs(:, 1), pairs(:, 2), 12 + 6*counts, [0 0.45 0.74], 'filled', 'MarkerFaceAlpha', 0.6); hold(ax, 'on');
mGrid = 3:max(mAll);
plot(ax, mGrid, max(2, min(15, mGrid - 2)), 'k--');
xlabel(ax, 'Number of points m');  ylabel(ax, 'Selected degree q');
legend(ax, {'Fits (size = count)', 'q_{max} = max(2, min(15, m - 2))'}, 'Location', 'northwest');
title(ax, '(a) Selected degree in every fit');

ax = nexttile(tl);
qFinal = arrayfun(@(s) final_degree(s), P);
qFinal = qFinal(~isnan(qFinal));
histogram(ax, qFinal, 'BinMethod', 'integers', 'FaceColor', [0 0.45 0.74]);
xlabel(ax, 'Degree of the final fit');  ylabel(ax, 'Line searches');
title(ax, '(b) Final degree per line search');

ax = nexttile(tl);
sigmaF = arrayfun(@(s) final_sigma(s), P);
ok = ~isnan(sigmaF);
semilogy(ax, find(ok), sigmaF(ok), 'o', 'MarkerFaceColor', [0.85 0.33 0.1], 'Color', [0.85 0.33 0.1]); hold(ax, 'on');
semilogy(ax, 1:N, abs(dF), '.', 'Color', [0.47 0.67 0.19], 'MarkerSize', 10);
xlabel(ax, 'Line search number');
legend(ax, {'\sigma_f (final fit)', '|F(\alpha) - F(0)|'}, 'Location', 'northeast');
title(ax, '(c) Estimated noise and change in F');
save_fig(fig, figDir, 'ls_degree', saveFigures);

%% Figur 4: gradval på rent brus (simulering)
if nNoiseTrials > 0
    rng(1);
    mList = 5:25;
    rateUsed = zeros(size(mList));  rateFirst = rateUsed;  rateFirstM = rateUsed;
    for j = 1:numel(mList)
        m = mList(j);
        a = linspace(0, 1, m)';
        raised = false(nNoiseTrials, 1);  first = raised;  firstM = raised;
        for r = 1:nNoiseTrials
            F = 1 + 3*a - 5*a.^2 + 0.05*randn(m, 1);
            S = 3 - 10*a + 0.5*randn(m, 1);
            [q, ~, info] = select_poly_degree(a, F, S);
            raised(r) = q > 2;
            if ~isempty(info.LR)
                first(r) = info.LR(1) > info.crit;
                firstM(r) = info.LR(1) * m/(m - 4) > info.crit;   % faktorn m i stället för m - q - 2 (q = 2)
            end
        end
        rateUsed(j) = mean(raised);  rateFirst(j) = mean(first);  rateFirstM(j) = mean(firstM);
    end
    fig = figure('Name', 'Gradval på brus', 'Units', 'centimeters', 'Position', [2 2 12 8]);
    ax = axes(fig);
    plot(ax, mList, 100*rateFirstM, 's-', mList, 100*rateFirst, 'o-', mList, 100*rateUsed, '^-'); hold(ax, 'on');
    yline(ax, 5, 'k:');
    xlabel(ax, 'Number of points m');  ylabel(ax, 'Degree raised (%)');
    legend(ax, {'q = 2 \rightarrow 3, factor m (35)', 'q = 2 \rightarrow 3, factor m - q - 2 (43)', ...
                'Whole selection (with q \rightarrow q + 2)', '5 % level'}, 'Location', 'northeast');
    title(ax, sprintf('True degree 2, %d noisy samples per m', nNoiseTrials));
    save_fig(fig, figDir, 'ls_degree_noise', saveFigures);
    fprintf('\nGradval på rent brus (andel höjda, %%):\n   m  faktor m  m-q-2  hela valet\n');
    fprintf('  %2d  %7.1f  %6.1f  %9.1f\n', [mList; 100*rateFirstM; 100*rateFirst; 100*rateUsed]);
end

%% Figur 5: jämförelse mellan körningarna
fig = figure('Name', 'Jämförelse', 'Units', 'centimeters', 'Position', [2 2 17 8]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
axE = nexttile(tl); hold(axE, 'on');
axT = nexttile(tl); hold(axT, 'on');
fprintf('\n%-34s %10s %10s %8s %9s %9s %9s\n', 'Körning', 'F start', 'F slut', 'Iter', 'Kalman', 'Tid (s)', 'Evals/LS');
for i = 1:numel(logs)
    S = logs{i}.searches;
    [nCum, tCum, fBest] = trajectory(S);
    plot(axE, nCum, fBest, '-', 'DisplayName', logs{i}.name);
    plot(axT, tCum, fBest, '-', 'DisplayName', logs{i}.name);
    fprintf('%-34s %10.1f %10.1f %8d %9d %9.0f %9.1f\n', logs{i}.name, S(1).f0, fBest(end), ...
            max([S.iter]), nCum(end), tCum(end), mean([S.nEvals]));
end
xlabel(axE, 'Kalman evaluations');  ylabel(axE, 'Best objective F');
xlabel(axT, 'Time in line searches (s)');
set([axE axT], 'XScale', 'log');
legend(axE, 'Location', 'southeast');
title(axE, '(a) Against evaluations');  title(axT, '(b) Against time');
grid(axE, 'on');  grid(axT, 'on');
save_fig(fig, figDir, 'ls_comparison', saveFigures);

% Stoppskäl i polynomial-körningen
fprintf('\nStoppskäl (%s):\n', logs{iPoly}.name);
for k = 1:numel(labels)
    fprintf('  %-34s %3d\n', labels{k}, sum(strcmp(reasons, labels{k})));
end

%% ------------------------------ Funktioner ------------------------------

function name = case_name(lineSearch, direction)
    if strcmpi(direction, 'SD')
        d = 'SA';
    else
        d = 'CG + de-noising';
    end
    name = sprintf('%s, %s', d, lower(lineSearch));
end

function a = first_step(s)
    a = NaN;
    if numel(s.A) >= 2, a = s.A(2); end
end

function q = final_degree(s)
    q = NaN;
    if ~isempty(s.fit), q = numel(s.fit.y) - 1; end
end

function sf = final_sigma(s)
    sf = NaN;
    if ~isempty(s.fit), sf = s.fit.sigmaF; end
end

function label = reason_label(r)
    if startsWith(r, 'lutningen')
        label = 'Small slope, c_2';
    elseif startsWith(r, 'polynomets max')
        label = 'Max at evaluated point';
    elseif startsWith(r, 'maxEvals')
        label = 'Max evaluations';
    elseif startsWith(r, 'numel(alphas)')
        label = 'Simple search (CG, full B)';
    elseif isempty(r)
        label = 'None';
    else
        label = 'Other';
    end
end

function mark_kinds(ax, kinds)
% Bakgrund för sökningar där punkterna bara går till denoise (CG-simple)
% och för denoise-sökningarna.
    yl = ylim(ax);
    hold(ax, 'on');
    for i = 1:numel(kinds)
        if strcmp(kinds{i}, 'denoise')
            c = [0.92 0.97 0.92];
        elseif strcmp(kinds{i}, 'CG-simple')
            c = [0.95 0.95 0.95];
        else
            continue
        end
        h = patch(ax, i + [-0.5 0.5 0.5 -0.5], yl([1 1 2 2]), c, 'EdgeColor', 'none', ...
                  'HandleVisibility', 'off');
        uistack(h, 'bottom');
    end
    ylim(ax, yl);
    set(ax, 'Layer', 'top');
end

function [nCum, tCum, fBest] = trajectory(S)
% Kumulativt antal Kalman-körningar och tid, och bästa F efter varje
% linjesökning. Steget i CG-simple tas inte, så dess F räknas inte.
    n = numel(S);
    nCum = cumsum([S.nEvals]);
    tCum = cumsum([S.seconds]);
    fBest = zeros(1, n);
    best = S(1).f0;
    for i = 1:n
        if ~strcmp(S(i).kind, 'CG-simple')
            best = max(best, S(i).fNew);
        end
        fBest(i) = best;
    end
    nCum = [0 nCum];  tCum = [0 tCum];  fBest = [S(1).f0 fBest];
    tCum(1) = min(tCum(2:end))/10;       % log-skala: inte noll
    nCum(1) = 0.5;
end

function plot_example(s, n, pole)
% Punkter, slutligt polynom och lutningar för en linjesökning.
    fig = figure('Name', sprintf('Linjesökning %d', n), 'Units', 'centimeters', 'Position', [2 2 17 13]);
    tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    A = s.A;  F = s.F - s.f0;  S = s.S;
    nInit = min(4, s.nBase);
    iInit = 2:1 + nInit;
    iModel = 2 + nInit:1 + s.nBase;
    iExt = 2 + s.nBase:numel(A);
    [~, iChosen] = min(abs(A - s.alpha));

    aGrid = linspace(0, max(A), 600)';
    havePoly = ~isempty(s.fit);
    if havePoly
        [p, dp] = eval_poly_fit(s.fit, aGrid/s.fitAlphaMax);
        p = p - s.f0;
        dp = dp/s.fitAlphaMax;
    end

    ax = nexttile(tl); hold(ax, 'on');
    if havePoly
        plot(ax, aGrid, p, '-', 'Color', [0 0.45 0.74], 'DisplayName', ...
             sprintf('ML polynomial, q = %d', numel(s.fit.y) - 1));
    end
    span = 0.015*max(A);
    for i = 1:numel(A)          % uppmätta lutningar som korta tangenter
        plot(ax, A(i) + [-span span], F(i) + S(i)*[-span span], '-', 'Color', [0.6 0.6 0.6], ...
             'HandleVisibility', 'off');
    end
    plot(ax, A(1), F(1), 'kd', 'MarkerFaceColor', 'k', 'DisplayName', 'Current point');
    plot(ax, A(iInit), F(iInit), 's', 'Color', [0.4 0.4 0.4], 'MarkerFaceColor', [0.8 0.8 0.8], ...
         'DisplayName', 'Initial points');
    plot(ax, A(iModel), F(iModel), 'o', 'Color', [0 0.45 0.74], 'MarkerFaceColor', [0 0.45 0.74], ...
         'DisplayName', 'Maxima of the polynomial');
    if ~isempty(iExt)
        plot(ax, A(iExt), F(iExt), '^', 'Color', [0.93 0.69 0.13], 'MarkerFaceColor', [0.93 0.69 0.13], ...
             'DisplayName', 'Extension');
    end
    plot(ax, A(iChosen), F(iChosen), 'p', 'Color', [0.85 0.33 0.1], 'MarkerSize', 14, ...
         'LineWidth', 1.5, 'DisplayName', 'Returned point');
    if max(A) > 0.9
        xline(ax, pole, 'k:', 'HandleVisibility', 'off');
    end
    ylabel(ax, 'F(\alpha) - F(0)');
    legend(ax, 'Location', 'best');
    title(ax, sprintf('(a) Line search %d (iteration %d, %s): %d evaluations, F(\\alpha) - F(0) = %+.4g', ...
          n, s.iter, s.kind, s.nEvals, s.fNew - s.f0));
    yl = [min(F(1:1 + s.nBase)), max(F)];
    pad = 0.1*max(diff(yl), 1);
    ylim(ax, [yl(1) - pad, yl(2) + pad]);
    grid(ax, 'on');

    ax2 = nexttile(tl); hold(ax2, 'on');
    if havePoly
        plot(ax2, aGrid, dp, '-', 'Color', [0 0.45 0.74], 'DisplayName', 'Derivative of the polynomial');
    end
    plot(ax2, A, S, 'o', 'Color', [0.3 0.3 0.3], 'DisplayName', 'Measured slope g^T d');
    yline(ax2, 0, 'k-', 'HandleVisibility', 'off');
    yline(ax2, 0.05*abs(s.S0)*[-1 1], 'k:', 'HandleVisibility', 'off');
    xlabel(ax2, '\alpha');  ylabel(ax2, 'dF/d\alpha');
    sl = [min(S(1:1 + s.nBase)), max(S(1:1 + s.nBase))];
    pad = 0.2*max(diff(sl), abs(s.S0)*0.1);
    ylim(ax2, [sl(1) - pad, sl(2) + pad]);
    legend(ax2, 'Location', 'best');
    title(ax2, '(b) Slope along the line (dotted: \pm c_2 |g^T d| at \alpha = 0)');
    grid(ax2, 'on');
    linkaxes([ax ax2], 'x');
    xlim(ax, [0, max(A)*1.02]);
end

function save_fig(fig, figDir, name, doSave)
    if ~doSave, return; end
    exportgraphics(fig, fullfile(figDir, [name '.png']), 'Resolution', 300);
    exportgraphics(fig, fullfile(figDir, [name '.pdf']), 'ContentType', 'vector');
    fprintf('Sparade %s.png/.pdf\n', fullfile(figDir, name));
end
