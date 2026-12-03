function problems = optimizationProblems()
% optimizationProblems - Syntetiska optimeringsproblem för utvärderingen (#97).
%
% Hela optimeringen (SD eller CG + denoise, som kalmanOptimizeMain) körs på
% dem. De liknar Kalman-målfunktionen där det spelar roll för
% linjesökningen: log-likelihood för Gaussiska data, varianser med undre
% gräns 0 där F -> -Inf (polen), log-barriären mu*sum(log(varianser)) som
% i model/kalmanObj.m, och parametrar med mycket olika skala.
%
%   faktor_6x2            y_t = L f_t + e_t, 6 serier, 2 faktorer, 400 dagar.
%                         x = [s (faktorvarianser); v (brusvarianser); L(:)],
%                         20 parametrar.
%   faktor_10x2_nara_rand 10 serier, 1000 dagar, tre brusvarianser är 1e-4:
%                         optimum ligger nära variansgränsen, så steget
%                         vill ofta gå till alpha = 1 eller förbi (#73).
%                         32 parametrar.
%   variansskalor         20 oberoende varianser med sanna värden från 1e-6
%                         till 1, start i 1. Illa konditionerat som Kalman
%                         (‖g‖ ~ 1e8 nära optimum).
%
% Fält: name, description, n, x0, xLbd, fun ([F, G] utan brus), valid
% (alla varianser > 0), varIdx (index för varianserna).

    mu = 1e-2;     % som mu i kalmanOptimizeMain.config
    problems = [ ...
        factor_problem('faktor_6x2', ...
            'Faktormodell, 6 serier, 2 faktorer, 400 dagar.', 6, 2, 400, [], mu, 11), ...
        factor_problem('faktor_10x2_nara_rand', ...
            'Faktormodell, 10 serier, 1000 dagar, tre brusvarianser 1e-4 (optimum nära gränsen).', ...
            10, 2, 1000, [1e-4 1e-4 1e-4], mu, 12), ...
        variance_problem('variansskalor', ...
            '20 oberoende varianser, sanna värden 1e-6..1, start i 1 (illa konditionerat).', 20, 500, mu, 13)];
end

function prob = factor_problem(name, description, p, k, T, smallNoise, mu, seed)
    stream = RandStream('twister', 'Seed', seed);
    Ltrue = randn(stream, p, k);
    sTrue = [2; 1; ones(k - 2, 1)];  sTrue = sTrue(1:k);
    vTrue = 0.5 + rand(stream, p, 1);
    vTrue(1:numel(smallNoise)) = smallNoise(:);
    Y = randn(stream, T, k)*diag(sqrt(sTrue))*Ltrue' + randn(stream, T, p)*diag(sqrt(vTrue));
    C = (Y'*Y)/T;

    % Start: enhetsvarianser för faktorerna, halva sampelvariansen som brus
    % och små laddningar (som en grov startgissning, inte sanningen)
    x0 = [ones(k, 1); 0.5*diag(C); 0.3*randn(stream, p*k, 1)];
    varIdx = 1:(k + p);
    xLbd = [zeros(k + p, 1); -inf(p*k, 1)];

    prob = struct('name', name, 'description', description, 'n', numel(x0), ...
        'x0', x0, 'xLbd', xLbd, ...
        'fun', @(x) factor_loglik(x, C, T, p, k, mu), ...
        'valid', @(x) all(isfinite(x)) && all(x(varIdx) > 0), ...
        'varIdx', varIdx);
end

function [F, G] = factor_loglik(x, C, T, p, k, mu)
% F = -T/2 (log det Sigma + tr(Sigma^-1 C)) + mu*sum(log(varianser)),
% Sigma = L diag(s) L' + diag(v).
    s = x(1:k);  v = x(k+1:k+p);  L = reshape(x(k+p+1:end), p, k);
    if any(s <= 0) || any(v <= 0) || any(~isfinite(x))
        F = NaN;  G = NaN(size(x));
        return
    end
    Sigma = L*diag(s)*L' + diag(v);
    [R, flag] = chol(Sigma);
    if flag ~= 0
        F = NaN;  G = NaN(size(x));
        return
    end
    Si = R\(R'\eye(p));
    F = -T/2*(2*sum(log(diag(R))) + sum(sum(Si.*C))) + mu*(sum(log(s)) + sum(log(v)));
    M = Si*C*Si - Si;                       % dF/dSigma = T/2*M
    Gs = T/2*sum(L.*(M*L), 1)' + mu./s;
    Gv = T/2*diag(M) + mu./v;
    GL = T*(M*L)*diag(s);
    G = [Gs; Gv; GL(:)];
end

function prob = variance_problem(name, description, n, T, mu, seed)
    stream = RandStream('twister', 'Seed', seed);
    sTrue = logspace(-6, 0, n)';
    % Sampelvarianser runt de sanna (chi2 med T frihetsgrader)
    sHat = sTrue.*sum(randn(stream, T, n).^2, 1)'/T;
    x0 = ones(n, 1);
    prob = struct('name', name, 'description', description, 'n', n, ...
        'x0', x0, 'xLbd', zeros(n, 1), ...
        'fun', @(x) variance_loglik(x, sHat, T, mu), ...
        'valid', @(x) all(isfinite(x)) && all(x > 0), ...
        'varIdx', 1:n);
end

function [F, G] = variance_loglik(v, sHat, T, mu)
    if any(v <= 0) || any(~isfinite(v))
        F = NaN;  G = NaN(size(v));
        return
    end
    F = sum(-T/2*(log(v) + sHat./v)) + mu*sum(log(v));
    G = -T/2*(1./v - sHat./v.^2) + mu./v;
end
