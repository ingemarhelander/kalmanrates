%% plotPrefilterErrors.m
% Prisfelen z i förfiltreringen (data/EUR100.mat, skapad av
% runTenorMultiIrCurves.m), i baspunkter per dag och kontrakt.
%
% Förfiltreringen skattar en forwardkurva per dag och tillåter att varje
% notering flyttas med z. Övre panelen visar kontrakten som Kalmanmodellen
% använder (€STR/EONIA och OIS), nedre panelen de övriga (Euribor, FRA, IRS)
% som bara används i förfiltreringen. Linjerna vid ±50 bps motsvarar felen
% som syns efter Kalmanfiltreringen.
%
% Valfritt: sätt periodShade = [start slut] (datenum) innan skriptet körs för
% att markera en period, t.ex. out-of-sample. Bilden sparas i fig/.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
if ~exist('periodShade', 'var')
    periodShade = [datenum(2008,8,16) datenum(2009,8,16)];
end

S = load(dataPath('EUR100.mat'), 'times', 'zH', 'ricAll', 'assetTypeAll', 'pl');
z = S.zH*1e4;                                   % bps
z(~isfinite(z) | z == 0) = NaN;                 % 0 = ingen notering den dagen
t = datetime(S.times, 'ConvertFrom', 'datenum');

isOIS  = S.assetTypeAll(:)' == S.pl.atOISG;
isON   = strcmp(S.ricAll, 'EONIA=');
inKalman = isOIS | isON;

groups = {inKalman, ~inKalman};
titles = {'Kontrakt i Kalmanmodellen (EONIA och OIS)', ...
          'Övriga kontrakt i förfiltreringen (Euribor, FRA, IRS)'};

fig = figure('Position', [100 100 1200 800], 'Color', 'w');
if exist('theme', 'file')
    theme(fig, 'light');      % R2025a+ kan annars ge mörkt tema
end
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
title(tl, sprintf('Prisfel z i förfiltreringen (EUR100.mat), %s till %s', ...
      datestr(S.times(1), 'yyyy-mm-dd'), datestr(S.times(end), 'yyyy-mm-dd')));
yl = [-75 75];
for g = 1:2
    ax = nexttile(tl);
    hold(ax, 'on');
    if ~isempty(periodShade)
        ps = datetime(periodShade, 'ConvertFrom', 'datenum');
        patch(ax, [ps(1) ps(2) ps(2) ps(1)], [yl(1) yl(1) yl(2) yl(2)], ...
              [1 0.85 0.6], 'FaceAlpha', 0.4, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    cols = find(groups{g});
    zg = z(:, cols);
    for j = 1:numel(cols)
        plot(ax, t, zg(:, j), '.', 'MarkerSize', 3, 'Color', [0.55 0.55 0.55], ...
             'HandleVisibility', 'off');
    end
    % Största felet per dag, med tecken
    [~, im] = max(abs(zg), [], 2, 'omitnan');
    zMax = zg(sub2ind(size(zg), (1:size(zg,1))', im));
    big = abs(zMax) > 10;
    plot(ax, t(big), zMax(big), '.', 'MarkerSize', 6, 'Color', [0.85 0.2 0.1]);
    yline(ax, [-50 50], '--', 'Color', [0.2 0.2 0.2], 'HandleVisibility', 'off');
    yline(ax, [-4 4], ':', 'Color', [0.1 0.4 0.8], 'HandleVisibility', 'off');
    ylim(ax, yl); grid(ax, 'on'); box(ax, 'on');
    ylabel(ax, 'z (bps)');
    a = abs(zg(:)); a = a(~isnan(a));
    title(ax, sprintf('%s: median |z| %.2f, 95%% %.2f, 99%% %.2f, max %.1f bps', ...
          titles{g}, median(a), prctile(a, 95), prctile(a, 99), max(a)), ...
          'FontWeight', 'normal');
    legend(ax, {'största |z| per dag, där > 10 bps'}, 'Location', 'southwest');
end
xlabel(tl, 'Grått: alla kontrakt. Streckat: ±50 bps. Prickat: ±4 bps. Skuggat: out-of-sample.');

if ~exist(fullfile(fileparts(mfilename('fullpath')), '..', 'fig'), 'dir')
    mkdir(fullfile(fileparts(mfilename('fullpath')), '..', 'fig'));
end
outFile = fullfile(fileparts(mfilename('fullpath')), '..', 'fig', 'prefilterErrors.png');
exportgraphics(fig, outFile, 'Resolution', 150);
fprintf('Sparad: %s\n', outFile);
