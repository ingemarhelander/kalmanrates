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
prefilterParams = 'data';
if isfield(buildConfig, 'prefilter_params')
  prefilterParams = lower(strtrim(char(string(buildConfig.prefilter_params))));
end
if ~ismember(prefilterParams, {'data', 'optimized'})
  error('kalmanrates:InvalidPrefilterParams', ...
        'prefilter_params must be data or optimized, got "%s".', prefilterParams);
end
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
%
% prefilter_params optimized:
%   1. kör kalmanOptimizeMain på den vanliga modellen,
%   2. förfiltrerar med de optimerade parametrarna (i stället för
%      data_start_point) och sparar ..._prefilteredOpt.mat,
%   3. kör kalmanOptimizeMain igen på den förfiltrerade modellen.
% Resultaten sparas som data/optimized_<modellfil> för båda modellerna
% (kalmanOptimizeResult.mat innehåller den andra optimeringen).
if exist('kalmanBuildModelConfigOverride', 'var')
  buildOverride = kalmanBuildModelConfigOverride;
else
  buildOverride = struct();
end
if preFiltration
  % Med prefilter_add_noise true används standardavvikelsen sqrt(Sigmav)/100;
  % det motsvarar att dela mätbrusets varians med 10000.
  optimizeIdx = selectDays(KI.times, buildPeriods.insampleStart, buildPeriods.insampleEnd);
  if strcmp(prefilterParams, 'optimized')
    outputSuffix = '_prefilteredOpt';
    fprintf('\nprefilter_params optimized, step 1 of 3: optimizing %s\n', buildPeriods.modelFile);
    xOpt = optimizeModelFile(buildPeriods.modelFile, buildOverride, false);
    fprintf('\nprefilter_params optimized, step 2 of 3: pre-filtering with the optimized parameters\n');
  else
    % Samma startpunkt som kalmanOptimizeMain med start_point data.
    outputSuffix = '_prefiltered';
    xOpt = [];
  end
  prefilterResult = kalmanPrefilterPca(K, KI.times, optimizeIdx, prefilterAddNoise, xOpt);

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

  filteredCurveDataFile = ['EUR100' outputSuffix '.mat'];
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
  KI.prefilterParamsSource = prefilterParams;
  KI.curveDataFile = filteredCurveDataFile;

  [modelFolder, modelName, modelExtension] = fileparts(buildPeriods.modelFile);
  filteredModelFile = fullfile(modelFolder, ...
      [modelName outputSuffix modelExtension]);
  filteredModelPath = dataPath(filteredModelFile);
  save(filteredModelPath, 'K', 'KI', '-v7.3');
  fprintf('Saved pre-filtered model %s with PCA on denoised curves.\n', filteredModelPath);

  if strcmp(prefilterParams, 'optimized')
    fprintf('\nprefilter_params optimized, step 3 of 3: optimizing %s\n', filteredModelFile);
    optimizeModelFile(filteredModelFile, buildOverride, true);
  end
end

function xOpt = optimizeModelFile(modelFile, kalmanOptimizeMainConfigOverride, prefiltered)
% Kör hela kalmanOptimizeMain på modelFile och returnerar xOpt (hela
% parametervektorn). Egen funktion, så att optimeringens variabler inte
% skriver över buildKalmanModels. Övriga inställningar tas från configen
% (och appens override). Den förfiltrerade modellen har en ny PCA (Ef), så
% start_point saved och resume, som hör till den vanliga modellen, ersätts
% där med data.
  kalmanOptimizeMainConfigOverride.model_file = modelFile;
  if prefiltered
    config = readConfig(fullfile(fileparts(mfilename('fullpath')), 'kalmanOptimizeMain.config'));
    fields = fieldnames(kalmanOptimizeMainConfigOverride);
    for k = 1:numel(fields)
      config.(fields{k}) = kalmanOptimizeMainConfigOverride.(fields{k});
    end
    startPoint = 'init';
    if isfield(config, 'start_point')
      startPoint = lower(strtrim(char(string(config.start_point))));
    end
    if ~ismember(startPoint, {'init', 'data'})
      fprintf('start_point %s does not fit the pre-filtered model; using data.\n', startPoint);
      kalmanOptimizeMainConfigOverride.start_point = 'data';
    end
  end
  run(fullfile(fileparts(mfilename('fullpath')), 'kalmanOptimizeMain.m'));
  resultFile = dataPath('kalmanOptimizeResult.mat');
  result = load(resultFile, 'xOpt', 'modelFile');
  if ~strcmp(result.modelFile, modelFile)
    error('kalmanrates:ModelAlignment', 'The optimization used %s, expected %s.', ...
          result.modelFile, modelFile);
  end
  xOpt = result.xOpt;
  copyfile(resultFile, dataPath(['optimized_' modelFile]));
  fprintf('Saved the optimization of %s as %s\n', modelFile, dataPath(['optimized_' modelFile]));
end
