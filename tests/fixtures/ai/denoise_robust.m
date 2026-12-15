function d_prime = denoise_robust(x, f, g, B, evalHist, noisy_size, K, mu, varInd, xLbd, config, weights)
% DENOISE_ROBUST estimates a local ascent direction with Huber regression.

    x = x(:);
    g = g(:);
    B = orth(B);
    if isempty(B)
        d_prime = zeros(size(x));
        return;
    end

    X = [];
    F = [];
    G = [];
    for k = 1:numel(evalHist)
        X = [X, evalHist{k}.X];
        F = [F, evalHist{k}.F];
        G = [G, evalHist{k}.G];
    end

    currentMatches = all(X == x, 1) & (F == f) & all(G == g, 1);
    X(:, currentMatches) = [];
    F(currentMatches) = [];
    G(:, currentMatches) = [];
    X = [X, x];
    F = [F, f];
    G = [G, g];

    Z = B' * (X - x);
    Gsmall = B' * G;
    basisDimension = size(B, 2);
    quadraticCount = basisDimension * (basisDimension + 1) / 2;
    parameterCount = quadraticCount + basisDimension + 1;
    sampleCount = size(X, 2);

    design = zeros(sampleCount * (basisDimension + 1), parameterCount);
    observations = zeros(sampleCount * (basisDimension + 1), 1);
    rowScale = zeros(size(observations));
    functionScale = robust_scale(F);
    gradientScales = zeros(basisDimension, 1);
    for j = 1:basisDimension
        gradientScales(j) = robust_scale(Gsmall(j, :));
    end

    for i = 1:sampleCount
        rows = (i - 1) * (basisDimension + 1) + (1:basisDimension + 1);
        [valueFeatures, gradientFeatures] = quadratic_features(Z(:, i));
        design(rows(1), :) = valueFeatures;
        observations(rows(1)) = F(i);
        rowScale(rows(1)) = functionScale;

        design(rows(2:end), :) = gradientFeatures;
        observations(rows(2:end)) = Gsmall(:, i);
        for j = 1:basisDimension
            rowScale(rows(j + 1)) = gradientScales(j);
        end
    end

    distanceWeightScale = 1;
    if isfield(config, 'denoise_distance_weight_scale')
        distanceWeightScale = config.denoise_distance_weight_scale;
    end
    if ~isscalar(distanceWeightScale) || ~isfinite(distanceWeightScale) || distanceWeightScale <= 0
        error('denoise_robust:InvalidDistanceWeightScale', ...
            'The distance weight scale must be a positive finite scalar.');
    end

    distances = sqrt(sum((X - x).^2, 1));
    meanDistance = mean(distances);
    if meanDistance == 0
        distanceWeights = ones(1, sampleCount);
    else
        scaledDistances = distances ./ meanDistance ./ distanceWeightScale;
        distanceWeights = exp(-0.5 * scaledDistances.^2);
    end

    standardizedDesign = design ./ rowScale;
    standardizedObservations = observations ./ rowScale;
    baseWeights = repelem(distanceWeights(:), basisDimension + 1);
    baseFactors = sqrt(baseWeights);

    weightedDesign = standardizedDesign .* baseFactors;
    weightedObservations = standardizedObservations .* baseFactors;
    if rank(weightedDesign) < parameterCount
        d_prime = zeros(size(x));
        return;
    end
    coefficients = weightedDesign \ weightedObservations;

    for iteration = 1:25
        residuals = standardizedDesign * coefficients - standardizedObservations;
        absoluteResiduals = abs(residuals);
        robustWeights = ones(size(residuals));
        outliers = absoluteResiduals > 1.345;
        robustWeights(outliers) = 1.345 ./ absoluteResiduals(outliers);

        rowFactors = sqrt(baseWeights .* robustWeights);
        weightedDesign = standardizedDesign .* rowFactors;
        weightedObservations = standardizedObservations .* rowFactors;
        updatedCoefficients = weightedDesign \ weightedObservations;
        if norm(updatedCoefficients - coefficients) <= ...
                1e-8 * max(1, norm(coefficients))
            coefficients = updatedCoefficients;
            break;
        end
        coefficients = updatedCoefficients;
    end

    gradientIndices = quadraticCount + (1:basisDimension);
    d_prime = B * coefficients(gradientIndices);
    if any(~isfinite(d_prime))
        error('denoise_robust:NonFiniteDirection', ...
            'The robust quadratic fit produced a non-finite direction.');
    end

    directionNorm = norm(d_prime);
    if directionNorm == 0
        return;
    end
    d_prime = d_prime / directionNorm;

    minCos = 1e-7;
    if isfield(config, 'denoise_min_cos_angle')
        minCos = config.denoise_min_cos_angle;
    end
    if any(g)
        gHat = g / norm(g);
        if gHat' * d_prime < minCos
            perpendicularPart = d_prime - (gHat' * d_prime) * gHat;
            if norm(perpendicularPart) > 0
                d_prime = minCos * gHat + ...
                    sqrt(1 - minCos^2) * perpendicularPart / norm(perpendicularPart);
            else
                d_prime = gHat;
            end
        end
    end

    alphaLbd = ones(size(x)) * inf;
    hitsBound = (d_prime < 0) & (xLbd(:) ~= -inf);
    alphaLbd(hitsBound) = ...
        -(x(hitsBound) - xLbd(hitsBound)) ./ d_prime(hitsBound);
    alphaLbdMin = min(alphaLbd);
    if alphaLbdMin < 1
        d_prime = d_prime * alphaLbdMin * 0.99;
    end
end


function [valueFeatures, gradientFeatures] = quadratic_features(z)
    n = numel(z);
    quadraticCount = n * (n + 1) / 2;
    parameterCount = quadraticCount + n + 1;
    valueFeatures = zeros(1, parameterCount);
    gradientFeatures = zeros(n, parameterCount);

    index = 0;
    for row = 1:n
        for column = row:n
            index = index + 1;
            if row == column
                valueFeatures(index) = 0.5 * z(row)^2;
                gradientFeatures(row, index) = z(row);
            else
                valueFeatures(index) = z(row) * z(column);
                gradientFeatures(row, index) = z(column);
                gradientFeatures(column, index) = z(row);
            end
        end
    end

    linearIndices = quadraticCount + (1:n);
    valueFeatures(linearIndices) = z';
    gradientFeatures(:, linearIndices) = eye(n);
    valueFeatures(end) = 1;
end


function scale = robust_scale(values)
    values = values(:);
    scale = 1.4826 * median(abs(values - median(values)));
    scale = max(scale, 1e-8 * max(1, max(abs(values))));
end
