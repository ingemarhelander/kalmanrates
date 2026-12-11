% outOfSampleProgress.m
% Out-of-sample-utvärdering av en körning som inte är klar: avbruten med
% Ctrl+C, kraschad, eller fortfarande igång (i en annan MATLAB).
%
% kalmanOptimizeMain sparar data/kalmanOptimizeProgress.mat efter varje
% iteration. Skriptet läser den och utvärderar, för varje startpunkt, out-of-
% sample i startpunkten och i den bästa punkten hittills (högsta f), med
% evaluateOutOfSample, precis som kalmanOptimizeMain gör efter en hel körning.
%
% Resultatet skrivs ut och sparas i
% data/kalmanOptimizeProgressOOS_<yyyy-mm-dd_HHMMSS>.mat.
%
% Annan fil (t.ex. ett sparat resultat): sätt oosFile innan anropet, som
% filnamn i data/ eller hel sökväg,
%   oosFile = 'kalmanOptimizeResult_2026-12-11_101500.mat'; outOfSampleProgress
%
% OBS minnet: utvärderingen kör Kalmanfiltret på hela perioden (som ett
% kalmanObj-anrop). Körs den medan optimeringen pågår behövs minne för båda.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));

% Egen variabel oosFile (inte progressFile, som plots.m lämnar kvar i
% workspace med hela sökvägen).
if ~exist('oosFile', 'var') || isempty(oosFile)
    oosFile = 'kalmanOptimizeProgress.mat';
end
if isfile(oosFile)
    srcFile = oosFile;            % hel sökväg (eller relativ till pwd)
else
    srcFile = dataPath(oosFile);  % filnamn i data/
end
clear oosFile
P = load(srcFile);

if isempty(P.periods.outOfSampleStart)
    error('kalmanrates:NoOutOfSample', ...
          'Körningen har ingen out-of-sample-period (out_of_sample_start saknades i configen).');
end
fprintf('Fil: %s\n', srcFile);
if isfield(P, 'startedAt') && isfield(P, 'finished')
    fprintf('Startad %s, senast uppdaterad %s, klar: %d\n', P.startedAt, P.updatedAt, P.finished);
end

% Hela modellen med startparametrarna (samma som data.K i kalmanOptimizeMain)
[K, times] = loadKalmanModel(P.modelFile);
nTheta = numel(K.thetaF); nV = numel(K.Sigmav); nW = numel(K.Sigmaw);
nAx = numel(K.ax); nS0 = numel(K.Sigma0);
xb = P.xBase;
o = 0;
K.thetaF = xb(o+(1:nTheta)); o = o + nTheta;
K.Sigmav = xb(o+(1:nV));     o = o + nV;
K.Sigmaw = xb(o+(1:nW));     o = o + nW;
K.ax     = xb(o+(1:nAx));    o = o + nAx;
K.Sigma0 = xb(o+(1:nS0));    o = o + nS0;
K.Ef(:)  = xb(o+1:end);

runs = P.runs;
oos = struct('run', {}, 'iterations', {}, 'bestIter', {}, 'f', {}, 'done', {}, ...
             'x', {}, 'start', {}, 'best', {});
for k = 1:numel(runs)
    r = runs(k);
    if isempty(r.fvals) || isempty(r.xs)
        fprintf('Run %d: inga iterationer än, hoppas över.\n', k);
        continue;
    end
    fvals = r.fvals(:);
    fvals(~isfinite(fvals)) = -Inf;
    [fBest, iBest] = max(fvals);
    xBest = r.xs(:, iBest);
    fprintf('Run %d: %d iterationer, bästa f = %.8g i iteration %d. Utvärderar...\n', ...
            k, numel(fvals), fBest, iBest);
    e.run = k;
    e.iterations = numel(fvals);
    e.bestIter = iBest;
    e.f = fBest;
    e.done = isfield(r, 'done') && r.done;
    e.x = xBest;
    e.start = evaluateOutOfSample(K, times, r.xInit, P.varInd, P.periods);
    e.best = evaluateOutOfSample(K, times, xBest, P.varInd, P.periods);
    oos(end+1) = e; %#ok<SAGROW>
end
if isempty(oos)
    error('kalmanrates:NoIterations', 'Ingen körning har någon sparad iteration.');
end

[~, iTop] = max([oos.f]);
fprintf('\nOut-of-sample %s till %s (%d dagar), log likelihood per dag:\n', ...
        datestr(oos(1).best.outOfSampleStart, 'yyyy-mm-dd'), ...
        datestr(oos(1).best.outOfSampleEnd, 'yyyy-mm-dd'), oos(1).best.nDays);
fprintf('  %4s %6s %6s %12s %12s %12s %12s %12s %12s\n', 'Run', 'Iter', 'Bästa', ...
        'IS start', 'IS bästa', 'IS diff', 'OOS start', 'OOS bästa', 'OOS diff');
for j = 1:numel(oos)
    s = oos(j).start; b = oos(j).best;
    mark = ' '; if j == iTop, mark = '*'; end
    fprintf('%s %4d %6d %6d %12.4f %12.4f %12.4f %12.4f %12.4f %12.4f%s\n', mark, ...
            oos(j).run, oos(j).iterations, oos(j).bestIter, ...
            s.optimizePerDay, b.optimizePerDay, b.optimizePerDay - s.optimizePerDay, ...
            s.perDay, b.perDay, b.perDay - s.perDay, ternary_done(oos(j).done));
end
fprintf('  (* bästa f; IS = optimeringsperioden, OOS = out-of-sample; Bästa = iterationen som utvärderats)\n');

result.oos = oos;
result.bestRun = oos(iTop).run;
result.periods = P.periods;
result.modelFile = P.modelFile;
result.varInd = P.varInd;
result.xBase = P.xBase;
result.sourceFile = srcFile;
result.evaluatedAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
outFile = dataPath(sprintf('kalmanOptimizeProgressOOS_%s.mat', datestr(now, 'yyyy-mm-dd_HHMMSS')));
save(outFile, '-struct', 'result');
fprintf('Sparat i %s\n', outFile);

function s = ternary_done(done)
    if done, s = '  (klar)'; else, s = '  (ej klar)'; end
end
