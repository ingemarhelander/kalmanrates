function [K, fit] = fitKalmanPrefilterParameters(K, optimizeIdx, mu, maxIterations)
% Fit parameters using only the in-sample days before the forward pass.

if nargin < 4 || isempty(maxIterations)
  maxIterations = 30;
end
if ~isscalar(maxIterations) || ~isfinite(maxIterations) || ...
    maxIterations < 1 || maxIterations ~= fix(maxIterations)
  error('kalmanrates:InvalidPrefilterFitIterations', ...
        'The preliminary-fit iteration limit must be a positive integer.');
end

thetaFInd = 1:numel(K.thetaF);
SigmavInd = numel(thetaFInd) + (1:numel(K.Sigmav));
SigmawInd = SigmavInd(end) + (1:numel(K.Sigmaw));
axInd = SigmawInd(end) + (1:numel(K.ax));
Sigma0Ind = axInd(end) + (1:numel(K.Sigma0));
varInd = [thetaFInd SigmavInd SigmawInd axInd Sigma0Ind];

quoted = false(1, K.nu);
for t = optimizeIdx
  quoted = quoted | full(any(K.Iz{t}, 1));
end
unquoted = find(~quoted);
if ~isempty(unquoted)
  state = K.ns + unquoted;
  varInd = setdiff(varInd, [thetaFInd(state) SigmavInd(unquoted) ...
                            SigmawInd(state) axInd(state) Sigma0Ind(state)], 'stable');
end
if isempty(varInd)
  error('kalmanrates:NoPrefilterFitParameters', ...
        'No parameters are identifiable from the selected in-sample days.');
end

initialParameters = [K.thetaF; K.Sigmav; K.Sigmaw; K.ax; K.Sigma0];
lowerBounds = [-inf(size(K.thetaF)); zeros(size(K.Sigmav)); ...
               zeros(size(K.Sigmaw)); -inf(size(K.ax)); zeros(size(K.Sigma0))];
initialPoint = initialParameters(varInd);
lowerBounds = lowerBounds(varInd);
if any(~isfinite(initialPoint)) || any(initialPoint <= lowerBounds)
  error('kalmanrates:InvalidPrefilterFitStart', ...
        'The preliminary fit requires finite starting values above their lower bounds.');
end

KS = subsetKalmanModel(K, optimizeIdx);
options = optimset('MaxIter', maxIterations, ...
                   'MaxFunEvals', max(200, 20 * maxIterations), ...
                   'Display', 'off', 'TolX', 1e-10, 'TolFun', 1e-7, ...
                   'Algorithm', 'interior-point', 'GradObj', 'on');
[fittedParameters, objective, exitflag, output] = fmincon( ...
    @(x) kalmanObjMin(x, KS, mu, varInd), initialPoint, ...
    [], [], [], [], lowerBounds, [], [], options);

if any(~isfinite(fittedParameters)) || ~isfinite(objective)
  error('kalmanrates:InvalidPrefilterFit', ...
        'The preliminary Kalman fit returned non-finite parameters or objective.');
end

initialParameters(varInd) = fittedParameters;
K.thetaF = initialParameters(thetaFInd);
K.Sigmav = initialParameters(SigmavInd);
K.Sigmaw = initialParameters(SigmawInd);
K.ax = initialParameters(axInd);
K.Sigma0 = initialParameters(Sigma0Ind);

fit = struct('initialObjective', kalmanObjMin(initialPoint, KS, mu, varInd), ...
             'finalObjective', objective, ...
             'exitflag', exitflag, ...
             'iterations', output.iterations);
end
