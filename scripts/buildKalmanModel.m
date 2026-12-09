% buildKalmanModel.m
% Builds the Kalman model for the periods in kalmanOptimizeMain.config so
% that the out-of-sample evaluation is out of sample also for the model
% itself: PCA (Ef, ef) and start parameters use only the in-sample days,
% while the model holds every day from insample_start to out_of_sample_end
% (or the last day of the data) so that kalmanOptimizeMain can filter
% through the out-of-sample period.
%
% Saves K and KI in data/kalmanModel_<insample_start>_<insample_end>_<out_of_sample_end or end>.mat.
% Run it once per choice of in-sample and out_of_sample_end, then run
% kalmanOptimizeMain.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));

config = readConfig(fullfile(fileparts(mfilename('fullpath')), 'kalmanOptimizeMain.config'));
buildPeriods = experimentPeriods(config);
marketDataFile = 'EUR';
if isfield(config, 'market_data_file')
  marketDataFile = char(string(config.market_data_file));
end
if isempty(marketDataFile) || ~isfile(dataPath([marketDataFile '.mat']))
  error('kalmanrates:MissingMarketData', ...
        'Market data file does not exist under data/: %s.mat', marketDataFile);
end
curveDataFile = 'EUR100.mat';
if isfield(config, 'curve_data_file')
  curveDataFile = char(string(config.curve_data_file));
end
if isempty(curveDataFile) || ~isfile(dataPath(curveDataFile))
  error('kalmanrates:MissingCurveData', ...
        'Curve data file does not exist under data/: %s', curveDataFile);
end
buildPeriods.marketDataFile = marketDataFile;
buildPeriods.curveDataFile = curveDataFile;
preFiltration = isfield(config, 'pre_filtration') && config.pre_filtration;

% runReducedIrCurvesInit uses buildPeriods to choose the days and the PCA cutoff.
runReducedIrCurvesInit;
runReducedIrCurvesCls;

KI.insampleStart = buildPeriods.insampleStart;
KI.insampleEnd = buildPeriods.insampleEnd;
KI.pcaCutoff = outOfSampleStartDate;
KI.buildEnd = buildPeriods.buildEnd;
KI.marketDataFile = marketDataFile;
KI.curveDataFile = curveDataFile;

modelPath = dataPath(buildPeriods.modelFile);
save(modelPath, 'K', 'KI', '-v7.3');
fprintf('Saved %s: %d days, %s to %s, PCA on days before %s\n', modelPath, K.nt, ...
        datestr(floor(KI.times(1)), 'yyyy-mm-dd'), datestr(floor(KI.times(end)), 'yyyy-mm-dd'), ...
        datestr(KI.pcaCutoff, 'yyyy-mm-dd'));

if (preFiltration == 1)
  prefilterInSampleIdx = selectDays(KI.times, KI.insampleStart, KI.insampleEnd);
  if isempty(prefilterInSampleIdx)
    error('kalmanrates:NoInsampleDays', ...
          'No model days fall inside the in-sample period for prefiltering.');
  end
  K = prefilterStartPoint(K, prefilterInSampleIdx, buildPeriods.startPoint);
  prefilterResult = kalmanPrefilterPca(K, KI.times); % z = z + 1/100 * sigmaV

  curveData = load(dataPath(curveDataFile), ...
      'times', 'fH', 'piH', 'firstDates', 'lastDates');
  [dateFound, curveRows] = ismember(floor(prefilterResult.times), floor(curveData.times));
  if ~all(dateFound)
    missingDate = prefilterResult.times(find(~dateFound, 1));
    error('kalmanrates:DateAlignment', ...
          'Curve data file %s has no curve for filtered date %s.', ...
          curveDataFile, datestr(floor(missingDate), 'yyyy-mm-dd'));
  end
  nFilteredTenors = size(prefilterResult.curves, 1);
  if nFilteredTenors > size(curveData.fH, 2)
    error('kalmanrates:ModelAlignment', ...
          'Filtered curve has %d tenors, but %s contains only %d.', ...
          nFilteredTenors, curveDataFile, size(curveData.fH, 2));
  end
  curveData.fH(curveRows, 1:nFilteredTenors) = prefilterResult.curves';

  [curveFolder, curveName, curveExtension] = fileparts(curveDataFile);
  filteredCurveDataFile = fullfile(curveFolder, ...
      [curveName '_prefiltered' curveExtension]);
  save(dataPath(filteredCurveDataFile), '-struct', 'curveData', '-v7.3');

  buildPeriods.curveDataFile = filteredCurveDataFile;
  runReducedIrCurvesInit;
  runReducedIrCurvesCls; % To redo the model with the new PCA

  K.z = prefilterResult.zDenoised;
  KI.insampleStart = buildPeriods.insampleStart;
  KI.insampleEnd = buildPeriods.insampleEnd;
  KI.pcaCutoff = outOfSampleStartDate;
  KI.buildEnd = buildPeriods.buildEnd;
  KI.preFiltration = true;
  KI.marketDataFile = marketDataFile;
  KI.curveDataFile = filteredCurveDataFile;

  [modelFolder, modelName, modelExtension] = fileparts(buildPeriods.modelFile);
  filteredModelFile = fullfile(modelFolder, ...
      [modelName '_prefiltered' modelExtension]);
  filteredModelPath = dataPath(filteredModelFile);
  save(filteredModelPath, 'K', 'KI', '-v7.3');
  fprintf('Saved pre-filtered model %s with PCA on denoised curves.\n', filteredModelPath);
end
