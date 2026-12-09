function K = prefilterStartPoint(K, optimizeIdx, startPoint)
% Apply the configured parameter start point before curve prefiltering.

switch lower(strtrim(char(string(startPoint))))
  case 'init'
    fprintf('Prefilter start point: model defaults\n');
  case 'data'
    K = dataStartPoint(K, optimizeIdx);
  case 'saved'
    saved = load(dataPath('kalmanXoptAll.mat'), 'xOptAll');
    parameters = saved.xOptAll(:, 1);
    expectedCount = numel(K.thetaF) + numel(K.Sigmav) + numel(K.Sigmaw) + ...
        numel(K.ax) + numel(K.Sigma0) + numel(K.Ef);
    if numel(parameters) ~= expectedCount
      error('kalmanrates:ModelAlignment', ...
            'kalmanXoptAll.mat has %d parameters but this model needs %d.', ...
            numel(parameters), expectedCount);
    end
    pcaLoadings = K.Ef;
    K.storeParamVec(parameters);
    K.Ef = pcaLoadings;
  otherwise
    error('kalmanrates:UnsupportedPrefilterStartPoint', ...
          'Prefiltering does not support start_point %s.', char(string(startPoint)));
end
end
