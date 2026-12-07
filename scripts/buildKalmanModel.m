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
preFiltration = isfield(config, 'pre_filtration') && config.pre_filtration;
if ~buildPeriods.hasInsample
  error('kalmanrates:InvalidPeriods', ...
        'Set insample_start and insample_end in kalmanOptimizeMain.config to build a model.');
end

% runReducedIrCurvesInit uses buildPeriods to choose the days and the PCA cutoff.
runReducedIrCurvesInit;
runReducedIrCurvesCls;

KI.insampleStart = buildPeriods.insampleStart;
KI.insampleEnd = buildPeriods.insampleEnd;
KI.pcaCutoff = outOfSampleStartDate;
KI.buildEnd = buildPeriods.buildEnd;

modelPath = dataPath(buildPeriods.modelFile);
save(modelPath, 'K', 'KI', '-v7.3');
fprintf('Saved %s: %d days, %s to %s, PCA on days before %s\n', modelPath, K.nt, ...
        datestr(floor(KI.times(1)), 'yyyy-mm-dd'), datestr(floor(KI.times(end)), 'yyyy-mm-dd'), ...
        datestr(KI.pcaCutoff, 'yyyy-mm-dd'));

if (preFiltration == 1)
  prefilterResult = kalmanPrefilterPca(K, KI.times);

  curveData = load(dataPath('EUR100.mat'), ...
      'times', 'fH', 'piH', 'firstDates', 'lastDates');
  [dateFound, curveRows] = ismember(floor(prefilterResult.times), floor(curveData.times));
  nFilteredTenors = size(prefilterResult.curves, 1);
  curveData.fH(curveRows, 1:nFilteredTenors) = prefilterResult.curves';

  filteredCurveDataFile = 'EUR100_prefiltered.mat';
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
  KI.curveDataFile = filteredCurveDataFile;

  [modelFolder, modelName, modelExtension] = fileparts(buildPeriods.modelFile);
  filteredModelFile = fullfile(modelFolder, ...
      [modelName '_prefiltered' modelExtension]);
  filteredModelPath = dataPath(filteredModelFile);
  save(filteredModelPath, 'K', 'KI', '-v7.3');
  fprintf('Saved pre-filtered model %s with PCA on denoised curves.\n', filteredModelPath);
end
