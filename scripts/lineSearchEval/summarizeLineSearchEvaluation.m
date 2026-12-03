function summary = summarizeLineSearchEvaluation(lineResults, optResults)
% summarizeLineSearchEvaluation - Tabeller ur utvärderingen (#97).
%
% In:   lineResults  från runLineSearchBenchmark ([] = hoppa över)
%       optResults   från runOptimizationBenchmark ([] = hoppa över)
% Ut:   summary.line       en rad per inställning (linjenivå):
%         gainMean, gainMedian  andel av möjlig ökning (1 = bästa möjliga)
%         gainP10               10:e percentilen (de sämre fallen)
%         fracBelow90           andel sökningar med gain < 0.9
%         evalsMean, evalsMedian, evalsMax   kalmanObj-körningar per sökning
%         fracAlphaZero, fracImproved, fracWorse, fracAtOne, fracBeyondOne
%         errors, timeMean
%       summary.lineByProblem  median-gain per problem (rader) och
%                              inställning (kolumner)
%       summary.lineEvalsByProblem  medel-evals, samma form
%       summary.opt        en rad per inställning och riktning:
%         reachedMedian, reachedMean  (F_slut - F_start)/(F_bäst - F_start):
%                               andel av bästa uppnådda ökningen för samma
%                               instans (alla inställningar), 1 = bäst.
%                               Jämförbar mellan problem med olika skala.
%         fGapMedian, fGapMean  avstånd till bästa slutvärdet (0 = bäst)
%         evalsTo99Median       körningar tills 99 % av bästa ökningen nåtts
%                               (NaN räknas som oändligt i medianen)
%         reached99             andel körningar som nådde dit
%         evalsMean, evalsExtraExtMean, iterationsMean, gNormMedian,
%         fracAlphaZero, fracAtOne, fracBeyondOne, fracWorse, errors, timeMean

    summary = struct('line', [], 'lineByProblem', [], 'lineEvalsByProblem', [], 'opt', []);
    if ~isempty(lineResults)
        summary.line = line_table(lineResults);
        [summary.lineByProblem, summary.lineEvalsByProblem] = by_problem(lineResults);
    end
    if ~isempty(optResults)
        summary.opt = opt_table(optResults);
    end
end

function T = line_table(R)
    settings = unique_stable(R.setting);
    n = numel(settings);
    T = table(settings, 'VariableNames', {'setting'});
    cols = {'gainMean', 'gainMedian', 'gainP10', 'fracBelow90', 'evalsMean', 'evalsMedian', ...
            'evalsMax', 'fracAlphaZero', 'fracImproved', 'fracWorse', 'fracAtOne', ...
            'fracBeyondOne', 'errors', 'timeMean'};
    for c = 1:numel(cols), T.(cols{c}) = nan(n, 1); end
    for s = 1:n
        r = R(R.setting == settings(s), :);
        gain = r.gain;  gain(~isfinite(gain)) = -1;    % fel räknas som -1
        T.gainMean(s) = mean(gain);
        T.gainMedian(s) = median(gain);
        T.gainP10(s) = prctile(gain, 10);
        T.fracBelow90(s) = mean(gain < 0.9);
        T.evalsMean(s) = mean(r.evals);
        T.evalsMedian(s) = median(r.evals);
        T.evalsMax(s) = max(r.evals);
        T.fracAlphaZero(s) = mean(r.alphaZero);
        T.fracImproved(s) = mean(r.improved);
        T.fracWorse(s) = mean(r.worse);
        T.fracAtOne(s) = mean(r.atOne);
        T.fracBeyondOne(s) = mean(r.beyondOne);
        T.errors(s) = sum(r.error ~= "");
        T.timeMean(s) = mean(r.time);
    end
end

function [G, E] = by_problem(R)
    settings = unique_stable(R.setting);
    problems = unique_stable(R.problem);
    gain = nan(numel(problems), numel(settings));
    evals = nan(size(gain));
    for p = 1:numel(problems)
        for s = 1:numel(settings)
            r = R(R.problem == problems(p) & R.setting == settings(s), :);
            g = r.gain;  g(~isfinite(g)) = -1;
            gain(p, s) = median(g);
            evals(p, s) = mean(r.evals);
        end
    end
    names = matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(cellstr(settings)));
    G = array2table(gain, 'RowNames', cellstr(problems), 'VariableNames', names);
    G.Properties.VariableDescriptions = cellstr(settings);
    E = array2table(evals, 'RowNames', cellstr(problems), 'VariableNames', names);
    E.Properties.VariableDescriptions = cellstr(settings);
end

function T = opt_table(R)
    % Bästa uppnådda F per instans och riktning (över alla inställningar och
    % alla iterationer), och körningar tills 99 % av den ökningen nåtts
    key = R.problem + "|" + R.direction + "|" + string(R.noise) + "|" + string(R.seed);
    [~, ~, idx] = unique(key);
    best = -Inf(max(idx), 1);
    for i = 1:height(R)
        tr = R.trace{i};
        if ~isempty(tr)
            best(idx(i)) = max(best(idx(i)), max(tr(:, 2)));
        end
    end
    evalsTo99 = nan(height(R), 1);
    reachedFrac = nan(height(R), 1);
    for i = 1:height(R)
        tr = R.trace{i};
        if isempty(tr), continue; end
        f0 = tr(1, 2);
        target = f0 + 0.99*(best(idx(i)) - f0);
        k = find(tr(:, 2) >= target, 1);
        if ~isempty(k), evalsTo99(i) = tr(k, 1); end
        reachedFrac(i) = (R.fFinal(i) - f0)/(best(idx(i)) - f0);
    end
    reachedFrac(~isfinite(reachedFrac)) = 0;

    combos = unique_stable(R.setting + " | " + R.direction);
    n = numel(combos);
    parts = split(combos, " | ");
    if n == 1, parts = parts(:)'; end
    T = table(parts(:, 1), parts(:, 2), 'VariableNames', {'setting', 'direction'});
    cols = {'reachedMedian', 'reachedMean', 'fGapMedian', 'fGapMean', 'evalsTo99Median', 'reached99', 'evalsMean', ...
            'evalsExtraExtMean', 'iterationsMean', 'gNormMedian', 'fracAlphaZero', ...
            'fracAtOne', 'fracBeyondOne', 'fracWorse', 'errors', 'timeMean'};
    for c = 1:numel(cols), T.(cols{c}) = nan(n, 1); end
    for s = 1:n
        m = R.setting == T.setting(s) & R.direction == T.direction(s);
        r = R(m, :);
        e = evalsTo99(m);
        T.reachedMedian(s) = median(reachedFrac(m));
        T.reachedMean(s) = mean(reachedFrac(m));
        T.fGapMedian(s) = median(r.fGap);
        T.fGapMean(s) = mean(r.fGap);
        e(isnan(e)) = Inf;
        T.evalsTo99Median(s) = median(e);
        T.reached99(s) = mean(isfinite(e));
        T.evalsMean(s) = mean(r.evals);
        T.evalsExtraExtMean(s) = mean(r.evalsExtraExt);
        T.iterationsMean(s) = mean(r.iterations);
        T.gNormMedian(s) = median(r.gNorm);
        T.fracAlphaZero(s) = mean(r.fracAlphaZero, 'omitnan');
        T.fracAtOne(s) = mean(r.fracAtOne, 'omitnan');
        T.fracBeyondOne(s) = mean(r.fracBeyondOne, 'omitnan');
        T.fracWorse(s) = mean(r.fracWorse, 'omitnan');
        T.errors(s) = sum(r.error ~= "");
        T.timeMean(s) = mean(r.time);
    end
end

function u = unique_stable(v)
    u = unique(v, 'stable');
    u = u(:);
end
