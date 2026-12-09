function fileName = prefilteredModelFile(modelFile)
% prefilteredModelFile - Name of the model rebuilt from Kalman-filtered curves.

if nargin < 1 || isempty(modelFile)
  modelFile = 'kalmanDebug.mat';
end
[~, name, extension] = fileparts(modelFile);
fileName = [name '_prefiltered' extension];
end
