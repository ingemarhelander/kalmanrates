function figs = plotLineSearchEvaluation(summary, outDir)
% plotLineSearchEvaluation - Figurer ur utvärderingen (#97).
%
% 1. Linjenivå: kostnad (medel-evals per sökning) mot kvalitet (medel av
%    andel möjlig ökning) per inställning. Upp till vänster är bäst.
% 2. Linjenivå: median av andel möjlig ökning per problem och inställning
%    (värmekarta, siffror där den är under 0.9).
% 3. Optimering: medelantal kalmanObj-körningar mot median av andel av
%    bästa uppnådda ökningen, en panel per riktning (SD, CG).
%
% bas är blå, backtracking orange, övriga grå. Alla punkter har namn.
%
% In:   summary  från summarizeLineSearchEvaluation
%       outDir   (valfri) mapp att spara PNG i ('' = spara inte)
% Ut:   figs     figurhandtag

    if nargin < 2, outDir = ''; end
    figs = gobjects(0);
    colors = struct('bas', [42 120 214]/255, 'back', [235 104 52]/255, ...
                    'other', [0.62 0.62 0.60], 'text', [0.32 0.32 0.31]);
    names = {};

    if ~isempty(summary.line)
        T = summary.line;
        figs(end+1) = new_figure('Linjesökning: kostnad mot kvalitet', [100 100 1000 650]);
        ax = axes(figs(end));
        scatter_settings(ax, T.evalsMean, T.gainMean, T.setting, colors);
        xlabel(ax, 'kalmanObj-körningar per linjesökning (medel)');
        ylabel(ax, 'Andel av möjlig ökning (medel, 1 = bästa möjliga)');
        title(ax, 'Linjesökning på testproblemen: kostnad mot kvalitet (upp till vänster är bäst)');
        names{end+1} = 'linje_kostnad_kvalitet';

        G = summary.lineByProblem;
        figs(end+1) = new_figure('Linjesökning per problem', [120 80 1300 650]);
        ax = axes(figs(end));
        V = G.Variables;
        imagesc(ax, V);
        cmap = interp1([0 1], [255 255 255; 42 120 214]/255, linspace(0, 1, 256));
        colormap(ax, cmap);
        clim(ax, [0 1]);
        cb = colorbar(ax);
        cb.Label.String = 'Median andel av möjlig ökning (under 0 visas som 0)';
        set(ax, 'XTick', 1:width(G), 'XTickLabel', G.Properties.VariableDescriptions, ...
                'XTickLabelRotation', 60, 'YTick', 1:height(G), ...
                'YTickLabel', G.Properties.RowNames, 'TickLabelInterpreter', 'none', ...
                'TickLength', [0 0], 'FontSize', 8);
        [i, j] = find(V < 0.9);
        for k = 1:numel(i)
            v = V(i(k), j(k));
            textColor = colors.text;
            if v > 0.6, textColor = [1 1 1]; end           % mörk cell
            text(ax, j(k), i(k), sprintf('%.2f', v), 'HorizontalAlignment', 'center', ...
                 'FontSize', 7, 'Color', textColor);
        end
        title(ax, 'Median andel av möjlig ökning per testproblem (siffror där den är under 0.9)');
        names{end+1} = 'linje_per_problem';
    end

    if ~isempty(summary.opt)
        T = summary.opt;
        dirs = unique(T.direction, 'stable');
        figs(end+1) = new_figure('Optimering: kostnad mot slutvärde', [140 60 1400 600]);
        tl = tiledlayout(figs(end), 1, numel(dirs), 'TileSpacing', 'compact');
        for k = 1:numel(dirs)
            ax = nexttile(tl);
            r = T(T.direction == dirs(k), :);
            scatter_settings(ax, r.evalsMean, r.reachedMedian, r.setting, colors);
            xlabel(ax, 'kalmanObj-körningar per optimering (medel)');
            ylabel(ax, 'Andel av bästa uppnådda ökningen (median)');
            title(ax, dirs(k));
        end
        title(tl, 'Hela optimeringen på testproblemen (upp till vänster är bäst)');
        names{end+1} = 'optimering';
    end

    if ~isempty(outDir)
        for k = 1:numel(figs)
            exportgraphics(figs(k), fullfile(outDir, [names{k} '.png']), 'Resolution', 150);
        end
    end
end

function f = new_figure(name, position)
    f = figure('Name', name, 'Color', 'w', 'Position', position);
    try
        theme(f, 'light');           % R2025a+: annars blir axlarna mörka
    catch
    end
end

function scatter_settings(ax, x, y, names, colors)
    hold(ax, 'on');
    isBas = names == "bas";
    isBack = names == "backtracking";
    other = ~isBas & ~isBack;
    scatter(ax, x(other), y(other), 40, colors.other, 'filled');
    scatter(ax, x(isBas), y(isBas), 70, colors.bas, 'filled', ...
            'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
    scatter(ax, x(isBack), y(isBack), 70, colors.back, 'filled', ...
            'MarkerEdgeColor', 'w', 'LineWidth', 1.5);
    for k = 1:numel(x)
        if ~isfinite(x(k)) || ~isfinite(y(k)), continue; end
        weight = 'normal';
        if isBas(k) || isBack(k), weight = 'bold'; end
        text(ax, x(k), y(k), "  " + names(k), 'FontSize', 8, 'Color', colors.text, ...
             'FontWeight', weight, 'Interpreter', 'none', 'VerticalAlignment', 'middle');
    end
    grid(ax, 'on');
    ax.GridColor = [0.85 0.85 0.85];
    ax.GridAlpha = 1;
    ax.Box = 'off';
    ax.Color = 'w';
    ax.XColor = colors.text;
    ax.YColor = colors.text;
    hold(ax, 'off');
end
