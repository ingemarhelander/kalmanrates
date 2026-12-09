function K = dataStartPoint(K, optimizeIdx)
% dataStartPoint - Initialize Kalman parameters from in-sample data scale.
%
% Sigmaw for PCA factors is the variance of daily PCA-score changes.
% Observation and other state variances use 0.1 times the median daily
% quote-change variance. PCA state means start at the first in-sample score.

Ko = subsetKalmanModel(K, optimizeIdx);
np = K.np;  nc = K.nc;  nu = K.nu;  ns = np + nc;

scores = cell2mat(cellfun(@(x) x(1:np).', Ko.x(:), 'UniformOutput', false));
pcaVar = var(diff(scores), 0, 1).';

quotes = nan(numel(Ko.z), nu);
for t = 1:numel(Ko.z)
  [row, col] = find(Ko.Iz{t});
  quotes(t, col) = Ko.z{t}(row);
end
quoteVar = var(diff(quotes), 0, 1, 'omitnan');
scale = 0.1 * median(quoteVar(isfinite(quoteVar) & quoteVar > 0));
if ~(isfinite(scale) && scale > 0)
  error('kalmanrates:DataStartPoint', ...
        'The quotes on the optimization days give no daily changes to scale the start point by.');
end
bad = ~(isfinite(pcaVar) & pcaVar > 0);
if any(bad)
  warning('kalmanrates:DataStartPoint', ...
          'PCA factor(s) %s have no daily variance; they start at the noise scale.', mat2str(find(bad)'));
  pcaVar(bad) = scale;
end

K.Sigmav(:) = scale;
K.Sigmaw(1:np) = pcaVar;
K.Sigmaw(np + (1:nc)) = scale;
K.Sigmaw(ns + (1:nu)) = scale;

K.ax(:) = 0;
K.ax(1:np) = Ko.x{1}(1:np);
K.Sigma0(1:np) = 10 * pcaVar;
K.Sigma0(np + (1:nc)) = 10 * scale;
K.Sigma0(ns + (1:nu)) = 10 * scale;

fprintf(['Start point: from the data (%d days). Sigmav and Sigmaw of steps ' ...
         'and contracts %.3g (std %.3g), Sigmaw of the PCA factors %s, ' ...
         'ax of the PCA factors %s (first day''s curve), Sigma0 = 10 * Sigmaw\n'], ...
        numel(optimizeIdx), scale, sqrt(scale), mat2str(pcaVar.', 3), ...
        mat2str(K.ax(1:np).', 3));
end
