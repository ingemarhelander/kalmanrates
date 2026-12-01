function plot_iteration(history, evals, fNew, gNew, alpha, label, ...
                                 extendedEvals, extendedFit, h)
% plot_iteration_combined - En flik per iteration med den slutgiltiga
% ML-skattningen, datapunkterna och den valda steglängden.
%
% Ersätter förgående plot_iteration och plot_polynomial_extension till en
% och samma plot-funktion. Använder samma fönster (Tag 'kalmanLineSearchLive')
% och samma pausknapp som tidigare.
%
% Layout (4 rader x 6 kolumner):
%   Rad 1:   F, ||g|| (log) och steglängd alpha mot iteration.
%   Rad 2-3: vänster: F-F0 mot alpha, höger: dF/dalpha mot alpha.
%            Bara det slutgiltiga polynomet ritas: det utökade om
%            extendedFit finns, annars det sista anpassade polynomet i
%            evals. Svarta punkter = observationer från den vanliga
%            sökningen (med tangentstreck om de finns). Den vertikala röda linjen är den
%            valda steglängden alpha.
%   Rad 4:   gradval (poäng per grad) för de senaste anpassningarna, samt
%            en inforuta med grad, antal punkter och stopporsak.
%
% Med backtracking (line_search) finns inga polynom; då ritas bara rad 1.
% Kräver MATLAB R2020b eller senare (tiledlayout i flikar, xline).
%
% In:   history        från kalmanOptimizeMain (efter att stepSizes uppdaterats)
%       evals          utdata från line_search_main
%       fNew, gNew     funktionsvärde och gradient efter steget
%       alpha          den steglängd som faktiskt valdes/togs
%       label          (valfri) text i flikens namn, t.ex. 'CG' eller 'denoise'
%       extendedEvals  (valfri, [] om ingen utvidgning gjordes)
%       extendedFit    (valfri, [] om ingen utvidgning gjordes)
%       h              (valfri) används inte längre; finns kvar så att
%                      gamla anrop med h som argument fortfarande fungerar

    if nargin < 6 || isempty(label), suffix = ''; else, suffix = [' ' label]; end
    if nargin < 7, extendedEvals = []; end
    if nargin < 8, extendedFit = []; end
    if nargin < 9 || isempty(h), h = 1e-3; end %#ok<NASGU>

    maxFits = 4;                          % antal gradval i rad 4
    maxTabs = 100;                        % högsta antal sparade flikar
    nCol    = 6;
    cAlpha  = 1/0.99;                     % polen, samma som i kalmanOptimizeMain

    if ~isfield(evals, 'fit'),    evals.fit = {};    end
    if ~isfield(evals, 'reason'), evals.reason = ''; end

    hasExt = isstruct(extendedEvals) && ~isempty(extendedFit) && ...
             isfield(extendedEvals, 'A') && isfield(extendedEvals, 'F') && ...
             isfield(extendedEvals, 'fitAlphaMax') && ~isempty(extendedEvals.fitAlphaMax);

    iter = numel(history.fvals);
    [fig, tabs] = get_figure();
    tab = uitab(tabs, 'Title', sprintf('Iter %d%s', iter, suffix));
    while numel(tabs.Children) > maxTabs
        delete(tabs.Children(1));
    end
    tl = tiledlayout(tab, 4, nCol, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('Iteration %d%s: %s', iter, suffix, evals.reason), 'Interpreter', 'none');

    % ---- Rad 1: optimeringens förlopp ----
    nexttile(tl, 1, [1 2]);
    plot(0:iter, [history.fvals(:); fNew], '-o'); grid on
    title('F'); xlabel('iteration (0 = start)');

    nexttile(tl, 3, [1 2]);
    semilogy(0:iter, [history.normOfgrads(:); norm(gNew)], '-o'); grid on
    title('||g||'); xlabel('iteration (0 = start)');

    nexttile(tl, 5, [1 2]);
    semilogy(1:numel(history.stepSizes), history.stepSizes, '-o'); grid on
    title('steglängd \alpha'); xlabel('iteration');

    nFit = numel(evals.fit);
    if nFit == 0
        nexttile(tl, 7, [3 nCol]);
        text(0.5, 0.5, 'Ingen polynomanpassning gjordes i den här sökningen', ...
             'HorizontalAlignment', 'center');
        axis off
        finish(tabs, tab, fig);
        return
    end

    % ---- Välj slutgiltigt polynom och datapunkter ----
    F0 = evals.F(1);
    if hasExt
        E        = extendedEvals;          % källa för punkter och gradval
        finalFit = extendedFit;
        scale    = E.fitAlphaMax{end};
        Apts     = E.A(:);
        Fpts     = E.F(:) - F0;
        isNew    = true(size(Apts));       % nya = inte med i ursprungliga evals.A
        for k = 1:numel(Apts)
            isNew(k) = ~any(abs(evals.A(:) - Apts(k)) < 1e-10);
        end
    else
        E        = evals;
        finalFit = evals.fit{end};
        scale    = evals.fitAlphaMax{end};
        Apts     = evals.A(:);
        Fpts     = evals.F(:) - F0;
        isNew    = false(size(Apts));
    end

    % Tangenter (dF/dt) finns bara om fit-fälten följer med i E
    hasTan = isfield(E, 'fitAlpha') && isfield(E, 'fitF') && isfield(E, 'fitSlope') && ...
             numel(E.fitSlope) >= 1 && ~isempty(E.fitSlope{end}) && ...
             numel(E.fitAlpha{end}) == numel(E.fitSlope{end});
    if hasTan
        aT = E.fitAlpha{end}(:)*scale;
        FT = E.fitF{end}(:) - F0;
        ST = E.fitSlope{end}(:);
    end

    % ---- Alpha-rutnät: tätt nära polen ----
    aEnd = max([Apts; scale; alpha]);
    if aEnd < cAlpha
        sEnd  = -log(1 - aEnd/cAlpha);
        aGrid = cAlpha*(1 - exp(-linspace(0, sEnd, 800)'));
    else
        aGrid = linspace(0, aEnd, 800)';
    end
    tGrid = aGrid/scale;
    fCurve = poly_value(finalFit, tGrid) - F0;
    dCurve = poly_slope(finalFit, tGrid)/scale;

    % ---- Rad 2-3, vänster: F-F0 mot alpha ----
    nexttile(tl, 7, [2 3]); hold on; grid on
    hCurve = plot(aGrid, fCurve, '-', 'LineWidth', 2.5, 'Color', [0 0.447 0.741]);
    if hasTan
        w = 0.03;
        for i = 1:numel(aT)
            plot(aT(i) + w*scale*[-1 1], FT(i) + ST(i)*w*[-1 1], 'k-');
        end
    end
    hOld = plot(Apts(~isNew), Fpts(~isNew), 'ko', 'MarkerFaceColor', 'k');
    handles = [hCurve; hOld];
    names   = {sprintf('ML-polynom (grad %d)', numel(finalFit.y) - 1); 'observationer'};
    if any(isNew)
        hNew = plot(Apts(isNew), Fpts(isNew), 'o', 'Color', [0 0.6 0], ...
                    'MarkerFaceColor', [0 0.6 0]);
        handles(end+1) = hNew; names{end+1} = 'nya punkter (utvidgning)';
    end
    yMark = interp1(aGrid, fCurve, min(alpha, aGrid(end)), 'linear', 'extrap');
    hA = xline(alpha, 'r-', sprintf('\\alpha = %.4g', alpha), 'LineWidth', 1.5);
    plot(alpha, yMark, 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
    handles(end+1) = hA; names{end+1} = 'vald steglängd';
    title('Slutgiltigt ML-polynom och datapunkter');
    xlabel('\alpha'); ylabel('F - F_0');
    legend(handles, names, 'Location', 'best');

    % ---- Rad 2-3, höger: dF/dalpha mot alpha ----
    nexttile(tl, 10, [2 3]); hold on; grid on
    plot(aGrid, dCurve, '-', 'LineWidth', 2.5, 'Color', [0 0.447 0.741]);
    if hasTan
        plot(aT, ST/scale, 'ko', 'MarkerFaceColor', 'k');
    end
    yline(0, ':');
    xline(alpha, 'r-', 'LineWidth', 1.5);
    plot(alpha, interp1(aGrid, dCurve, min(alpha, aGrid(end)), 'linear', 'extrap'), ...
         'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 8);
    title('Polynomets derivata och observerade lutningar');
    xlabel('\alpha'); ylabel('dF/d\alpha');

    % ---- Rad 4: gradval (senaste maxFits anpassningarna) + info ----
    canShowDegrees = isfield(E, 'fit') && isfield(E, 'fitInfo') && isfield(E, 'fitAlpha');
    if canShowDegrees
        nE  = numel(E.fit);
        idx = max(1, nE - maxFits + 1):nE;
        for c = 1:numel(idx)
            k = idx(c);
            nexttile(tl, 3*nCol + c);
            plot_degree_choice(E.fit{k}, E.fitInfo{k}, k, numel(E.fitAlpha{k}));
            if c == 1, ylabel('poäng'); end
        end
    end

    nexttile(tl, 3*nCol + 5, [1 2]); axis off
    info = {sprintf('Vald grad: %d', numel(finalFit.y) - 1)
            sprintf('Valt alpha: %.6g', alpha)
            sprintf('Antal punkter: %d', numel(Apts))};
    if hasExt
        if isfield(extendedEvals, 'extensionEvaluations')
            nNewEval = extendedEvals.extensionEvaluations;
        else
            nNewEval = nnz(isNew);
        end
        info{end+1} = sprintf('Nya Kalman-utvärderingar: %d', nNewEval);
        if isfield(extendedEvals, 'extensionReason')
            info{end+1} = 'Stopporsak (utvidgning):';
            info{end+1} = extendedEvals.extensionReason;
        end
    else
        info{end+1} = 'Ingen utvidgning';
    end
    text(0.02, 0.98, info, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
         'Interpreter', 'none', 'FontSize', 8);

    finish(tabs, tab, fig);
end

function finish(tabs, tab, fig)
    tabs.SelectedTab = tab;                   % visa den nya fliken
    drawnow;
    wait_if_paused(fig);
end

function plot_degree_choice(fit, info, k, m)
% Rita gradvalet för en anpassning: poäng per grad, vald grad markerad.
    hold on; grid on
    qSel = numel(fit.y) - 1;                  % vald grad
    ttl = sprintf('anp. %d: \\sigma_F=%.2g, \\sigma_G=%.2g', k, fit.sigmaF, fit.sigmaG);

    if ~isstruct(info) || ~isfield(info, 'degree')
        text(0.5, 0.5, sprintf('grad %d (m = %d): ingen gradinfo', qSel, m), ...
             'HorizontalAlignment', 'center');
        axis([0 1 0 1]);
        title(ttl, 'FontSize', 8);
        return
    end

    degrees = info.degree(:);
    if isfield(info, 'scores') && any(isfinite(info.scores))
        vals = info.scores(:);                % score-metoden: lägre är bättre
        isScore = true;
    else
        vals = double(info.accepted(:));      % threshold-metoden: 1 = godkänd
        isScore = false;
    end
    vals(~isfinite(vals)) = 0;

    b = bar(degrees, vals);
    b.FaceColor = 'flat';
    b.CData = repmat([0.6 0.6 0.6], numel(degrees), 1);
    sel = find(degrees == qSel, 1);
    if ~isempty(sel)
        b.CData(sel, :) = [0.85 0.33 0.10];   % vald grad
    end
    xticks(degrees);
    xlabel(sprintf('grad (m = %d)', m), 'FontSize', 8);
    if ~isScore, ylim([0 1.2]); end
    title(ttl, 'FontSize', 8);
end

function [fig, tabs] = get_figure()
% Hittar fönstret eller skapar det (med pausknapp) första gången.
    fig = findobj('Type', 'figure', 'Tag', 'kalmanLineSearchLive');
    if ~isempty(fig)
        fig = fig(1);
        tabs = findobj(fig, 'Type', 'uitabgroup');
        if ~isempty(tabs)
            tabs = tabs(1);
            return
        end
        delete(fig);
    end
    fig = figure('Tag', 'kalmanLineSearchLive', 'Name', 'Linjesökning (live)', ...
                 'NumberTitle', 'off', 'Units', 'normalized', ...
                 'Position', [0.05 0.05 0.9 0.85]);
    tabs = uitabgroup(fig, 'Units', 'normalized', 'Position', [0 0.05 1 0.95]);
    uicontrol(fig, 'Style', 'togglebutton', 'String', 'Pausa', ...
              'Units', 'pixels', 'Position', [10 10 90 28], ...
              'Tag', 'pauseButton', 'Callback', @toggle_label);
end

function toggle_label(src, ~)
    if src.Value
        src.String = 'Fortsätt';
    else
        src.String = 'Pausa';
    end
end

function wait_if_paused(fig)
    btn = findobj(fig, 'Tag', 'pauseButton');
    while ~isempty(btn) && isgraphics(btn) && btn.Value
        pause(0.1);
    end
end