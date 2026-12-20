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

buildConfig = readConfig(fullfile(fileparts(mfilename('fullpath')), 'kalmanOptimizeMain.config'));
% The app supplies its selected periods without rewriting the config file.
if exist('kalmanBuildModelConfigOverride', 'var')
  if ~isstruct(kalmanBuildModelConfigOverride) || ~isscalar(kalmanBuildModelConfigOverride)
    error('kalmanrates:InvalidBuildConfigOverride', ...
          'kalmanBuildModelConfigOverride must be a scalar struct.');
  end
  buildFields = fieldnames(kalmanBuildModelConfigOverride);
  for buildIdx = 1:numel(buildFields)
    buildConfig.(buildFields{buildIdx}) = kalmanBuildModelConfigOverride.(buildFields{buildIdx});
  end
end
buildPeriods = experimentPeriods(buildConfig);
preFiltration = isfield(buildConfig, 'pre_filtration') && buildConfig.pre_filtration;
prefilterAddNoise = isfield(buildConfig, 'prefilter_add_noise') && buildConfig.prefilter_add_noise;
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

%% Pre-filtration (Alvas pre-filtration-again, 7e8d207)
% Filtrerar priserna, bygger nya kurvor och ny PCA från dem och sparar
% modellen med de filtrerade priserna som ..._prefiltered.mat.
if preFiltration
  % Samma startpunkt som kalmanOptimizeMain med start_point data.
  % Med prefilter_add_noise true används standardavvikelsen sqrt(Sigmav)/100;
  % det motsvarar att dela mätbrusets varians med 10000.
  optimizeIdx = selectDays(KI.times, buildPeriods.insampleStart, buildPeriods.insampleEnd);
  prefilterResult = kalmanPrefilterPca(K, KI.times, optimizeIdx, prefilterAddNoise);

  curveData = load(dataPath('EUR100.mat'), ...
      'times', 'fH', 'piH', 'firstDates', 'lastDates');
  [dateFound, curveRows] = ismember(floor(prefilterResult.times), floor(curveData.times));
  if ~all(dateFound)
    missingDate = prefilterResult.times(find(~dateFound, 1));
    error('kalmanrates:DateAlignment', ...
          'No EUR100 curve data found for filtered date %s.', ...
          datestr(floor(missingDate), 'yyyy-mm-dd'));
  end
  nFilteredTenors = size(prefilterResult.curves, 1);
  if nFilteredTenors > size(curveData.fH, 2)
    error('kalmanrates:ModelAlignment', ...
          'The filtered curve has %d tenors, but EUR100 contains only %d.', ...
          nFilteredTenors, size(curveData.fH, 2));
  end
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
  KI.prefilterParams = prefilterResult.params;
  KI.curveDataFile = filteredCurveDataFile;

  [modelFolder, modelName, modelExtension] = fileparts(buildPeriods.modelFile);
  filteredModelFile = fullfile(modelFolder, ...
      [modelName '_prefiltered' modelExtension]);
  filteredModelPath = dataPath(filteredModelFile);
  save(filteredModelPath, 'K', 'KI', '-v7.3');
  fprintf('Saved pre-filtered model %s with PCA on denoised curves.\n', filteredModelPath);
end
