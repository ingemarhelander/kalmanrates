run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));

scriptDir = fileparts(mfilename('fullpath'));
config = readConfig(fullfile(scriptDir, 'kalmanOptimizeMain.config'));
periods = experimentPeriods(config);
if ~periods.hasInsample
  error('kalmanrates:InvalidPeriods', ...
        'Set insample_start and insample_end in kalmanOptimizeMain.config.');
end

source = load(dataPath(periods.modelFile), 'K', 'KI');
K = source.K;
KI = source.KI;

inSampleIdx = selectDays(KI.times, KI.insampleStart, KI.insampleEnd);
if isempty(inSampleIdx)
  error('kalmanrates:NoInsampleDays', 'No model days fall inside the in-sample period.');
end
K = prefilterStartPoint(K, inSampleIdx, periods.startPoint);

curveDataFile = 'EUR100.mat';
if isfield(KI, 'curveDataFile') && ~isempty(KI.curveDataFile)
  curveDataFile = char(string(KI.curveDataFile));
elseif isfield(config, 'curve_data_file')
  curveDataFile = char(string(config.curve_data_file));
end
if ~isfile(dataPath(curveDataFile))
  error('kalmanrates:MissingCurveData', ...
        'Curve data file does not exist under data/: %s', curveDataFile);
end

periods.curveDataFile = curveDataFile;
if isfield(config, 'market_data_file')
  periods.marketDataFile = char(string(config.market_data_file));
end

maxIterations = 30;
[K, fit] = fitKalmanPrefilterParameters(K, inSampleIdx, config.mu, maxIterations);
fprintf('In-sample parameter fit: %.8g -> %.8g (exit flag %d, %d iterations)\n', ...
        fit.initialObjective, fit.finalObjective, fit.exitflag, fit.iterations);
if fit.exitflag <= 0
  error('kalmanrates:PrefilterFitNotConverged', ...
        ['The preliminary fit did not converge within %d iterations. ' ...
         'No filtered curves or model were written.'], maxIterations);
end
[~, filtered] = K.logLikelihoodEps();

filteredCurves = zeros(numel(inSampleIdx), size(K.Ef, 1));
for i = 1:numel(inSampleIdx)
  t = inSampleIdx(i);
  stepStarts = K.datesStepRelAll{t}(1:K.nc) + 1;
  if any(stepStarts < 1 | stepStarts > size(K.Ef, 1))
    error('kalmanrates:InvalidPolicyDates', ...
          'Policy-step dates fall outside the curve horizon.');
  end
  stepLoadings = zeros(size(K.Ef, 1), K.nc);
  for j = 1:K.nc
    stepLoadings(stepStarts(j):end, j) = 1;
  end
  filteredCurves(i, :) = ([K.Ef stepLoadings] * ...
      filtered.xUpdate{t}(1:K.ns))';
end

[curveFolder, curveName, curveExtension] = fileparts(curveDataFile);
filteredCurveDataFile = fullfile(curveFolder, ...
    [curveName '_kalmanPrefiltered' curveExtension]);
rawCurves = load(dataPath(curveDataFile), ...
    'times', 'fH', 'piH', 'firstDates', 'lastDates');
[matched, curveRows] = ismember(floor(KI.times(inSampleIdx)), floor(rawCurves.times));
if ~all(matched)
  error('kalmanrates:CurveDateAlignment', ...
        'Could not match every in-sample model day to a row in %s.', curveDataFile);
end
targetWidth = max([size(rawCurves.fH, 2), size(rawCurves.piH, 2), ...
                   size(filteredCurves, 2)]);
if size(rawCurves.fH, 2) < targetWidth
  rawCurves.fH(:, end+1:targetWidth) = repmat(rawCurves.fH(:, end), ...
      1, targetWidth - size(rawCurves.fH, 2));
end
if size(rawCurves.piH, 2) < targetWidth
  rawCurves.piH(:, end+1:targetWidth) = repmat(rawCurves.piH(:, end), ...
      1, targetWidth - size(rawCurves.piH, 2));
end
rawCurves.fH(curveRows, 1:size(filteredCurves, 2)) = ...
    filteredCurves;

times = rawCurves.times;
fH = rawCurves.fH;
piH = rawCurves.piH;
firstDates = rawCurves.firstDates;
lastDates = rawCurves.lastDates;
save(dataPath(filteredCurveDataFile), ...
    'times', 'fH', 'piH', 'firstDates', 'lastDates', '-v7.3');

outputFile = prefilteredModelFile(periods.modelFile);
buildKalmanModelFromCurves(filteredCurveDataFile, outputFile, periods, true);
