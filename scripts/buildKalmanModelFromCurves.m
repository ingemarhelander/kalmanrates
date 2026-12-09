function [K, KI, P] = buildKalmanModelFromCurves(curveDataFile, modelFile, buildPeriods, curvePrefiltered)
% Build and save a Kalman model using the supplied forward-curve data file.

if nargin < 4
  curvePrefiltered = false;
end

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
modelCurveDataFile = curveDataFile;
runReducedIrCurvesInit;
runReducedIrCurvesCls;

KI.insampleStart = buildPeriods.insampleStart;
KI.insampleEnd = buildPeriods.insampleEnd;
KI.pcaCutoff = outOfSampleStartDate;
KI.buildEnd = buildPeriods.buildEnd;
KI.curvePrefiltered = curvePrefiltered;
KI.curveDataFile = curveDataFile;

P = struct('cb', cb, 'cbEffectiveDates', cbEffectiveDates, 'nSteps', nSteps, ...
           'flgTick', flgTick, 'fH', fH, 'curveIndices', curveIndices, ...
           'curveTimes', curveTimes, 'firstDates', firstDates, ...
           'lastDatesPCA', lastDatesPCA, 'nIn', nIn, 'nH', nH, ...
           'Ef', Ef, 'ef', ef, 'totalVariance', sum(diag(C)));

modelPath = dataPath(modelFile);
save(modelPath, 'K', 'KI', 'P', '-v7.3');
fprintf('Saved %s: %d days, %s to %s, PCA on days before %s\n', modelPath, K.nt, ...
        datestr(floor(KI.times(1)), 'yyyy-mm-dd'), datestr(floor(KI.times(end)), 'yyyy-mm-dd'), ...
        datestr(KI.pcaCutoff, 'yyyy-mm-dd'));
end
