function K = data_start_point(K, optimizeIdx)
% start_point data: start values set by the scale of the data on the
% optimization days, so they do not depend on the unit of the quotes.
%   Sigmaw, PCA factors: variance of the daily change of the factor scores
%                        (the scores are K.x{t}(1:np), the curve on Ef)
%   Sigmav, and Sigmaw of the cut/hike steps and the contracts:
%                        0.1 * median over contracts of the variance of
%                        the daily change of the quote
%   ax:     PCA factors = scores of the first optimization day, others 0
%   Sigma0: 10 * the Sigmaw above
% thetaF (1) and Ef are kept from the model. See docs/startpunkter.md. Tested on
% the 2005-2006, 2005-2008 and 2016-2018 models: f at the start went from
% about -50000 (init) to 50000-180000, and was better than
% kalmanXoptAll.mat (which seems to be fitted on quotes in percent).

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

    % Initial state: the PCA factors start at the market curve of the first
    % optimization day (the filter starts on that day, also in the
    % out-of-sample evaluation); the steps and the contract factors are
    % deviations and start at 0. Sigma0 is about three days of movement
    % (10 daily variances), so the level stays in the curve instead of
    % moving into the contract factors, which ax = 0 with Sigma0 = 1 let it
    % do (about 2 percentage points, 2005-2006 model).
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
