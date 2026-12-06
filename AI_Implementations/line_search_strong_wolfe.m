function [alpha, xNew, fNew, gNew, evals] = line_search_strong_wolfe( ...
        x, f, g, d, K, mu, varInd, opts)
% line_search_strong_wolfe Maximize the objective along x + alpha*d.
%
% Uses strong-Wolfe conditions with a bracketed, safeguarded cubic zoom.
% alpha is bounded by alphaMax (at most 1). A non-ascent direction or an
% unsuccessful search returns the starting point and a failure status.
%
% opts fields:
%   c1, c2        Wolfe constants (defaults 1e-4 and 0.9)
%   alpha0        initial trial step ([] chooses a slope-based step)
%   alphaMin      minimum trial step (1e-10)
%   alphaMax      maximum feasible step (1)
%   maxEvals      maximum objective evaluations (25)
%   growthFactor  expansion factor before bracketing (2)
%   zoomGuard     minimum fraction of a zoom interval from either endpoint
%
% evals contains the start and every trial, including invalid trials.

    if nargin < 8 || isempty(opts)
        opts = struct();
    end
    opts = line_search_options(opts);

    x = x(:);
    g = g(:);
    d = d(:);
    if numel(x) ~= numel(g) || numel(x) ~= numel(d)
        error('line_search_strong_wolfe:dimensionMismatch', ...
            'x, g, and d must have the same number of elements.');
    end
    if ~isnumeric(x) || ~isnumeric(f) || ~isscalar(f) || ~isfinite(f) ...
            || ~isnumeric(g) || ~isnumeric(d) || any(~isfinite(x)) ...
            || any(~isfinite(g)) || any(~isfinite(d))
        error('line_search_strong_wolfe:invalidStart', ...
            'The starting point, objective, gradient, and direction must be finite.');
    end

    alpha = 0;
    xNew = x;
    fNew = f;
    gNew = g;
    evals = struct('X', x, 'F', f, 'G', g, 'A', 0, ...
                   'accepted', false, 'status', 'failed', 'reason', '');

    slope0 = g' * d;
    if ~isfinite(slope0) || slope0 <= 0
        evals.status = 'nonAscent';
        evals.reason = 'direction is not a finite ascent direction';
        return
    end

    if isempty(opts.alpha0)
        alphaTry = min(opts.alphaMax, max(opts.alphaMin, 100 / slope0));
    else
        alphaTry = min(opts.alphaMax, max(opts.alphaMin, opts.alpha0));
    end

    lo = struct('alpha', 0, 'f', f, 'g', g, ...
        'slope', slope0, 'valid', true);
    hi = [];
    while numel(evals.A) - 1 < opts.maxEvals
        [trial, evals] = evaluate_trial( ...
            x, d, alphaTry, K, mu, varInd, evals);
        armijo = trial.valid && ...
            trial.f >= f + opts.c1 * alphaTry * slope0;

        if armijo && abs(trial.slope) <= opts.c2 * slope0
            [alpha, xNew, fNew, gNew] = accepted_result(trial, x, d);
            evals = mark_accepted(evals, 'strongWolfe', ...
                'strong-Wolfe conditions satisfied');
            return
        end

        if ~trial.valid || ~armijo || trial.slope <= 0
            hi = trial;
            break
        end

        if alphaTry >= opts.alphaMax
            [alpha, xNew, fNew, gNew] = accepted_result(trial, x, d);
            evals = mark_accepted(evals, 'boundary', ...
                'feasible upper bound reached while objective was increasing');
            return
        end

        lo = trial;
        alphaNext = min(opts.alphaMax, opts.growthFactor * alphaTry);
        if alphaNext <= alphaTry
            break
        end
        alphaTry = alphaNext;
    end

    if isempty(hi)
        evals.reason = 'evaluation limit reached before a Wolfe bracket was found';
        return
    end

    while numel(evals.A) - 1 < opts.maxEvals
        width = hi.alpha - lo.alpha;
        if width <= max(opts.alphaMin, 16 * eps(max(abs([lo.alpha, hi.alpha]))))
            evals.reason = 'zoom interval became smaller than the step tolerance';
            return
        end

        alphaTry = cubic_trial(lo, hi, opts.zoomGuard);
        if any(abs(evals.A - alphaTry) <= 8 * eps(max(1, abs(alphaTry))))
            alphaTry = (lo.alpha + hi.alpha) / 2;
        end
        if alphaTry <= lo.alpha || alphaTry >= hi.alpha
            evals.reason = 'zoom could not produce a new interior trial step';
            return
        end

        [trial, evals] = evaluate_trial( ...
            x, d, alphaTry, K, mu, varInd, evals);
        armijo = trial.valid && ...
            trial.f >= f + opts.c1 * alphaTry * slope0;

        if armijo && abs(trial.slope) <= opts.c2 * slope0
            [alpha, xNew, fNew, gNew] = accepted_result(trial, x, d);
            evals = mark_accepted(evals, 'strongWolfe', ...
                'strong-Wolfe conditions satisfied in zoom');
            return
        end

        if ~trial.valid || ~armijo || trial.f <= lo.f || trial.slope <= 0
            hi = trial;
        else
            lo = trial;
        end
    end

    evals.reason = 'evaluation limit reached before the strong-Wolfe conditions were met';
end

function opts = line_search_options(opts)
    if ~isstruct(opts) || ~isscalar(opts)
        error('line_search_strong_wolfe:invalidOptions', ...
            'opts must be a scalar struct.');
    end
    defaults = struct('c1', 1e-4, 'c2', 0.9, 'alpha0', [], ...
        'alphaMin', 1e-10, 'alphaMax', 1, 'maxEvals', 25, ...
        'growthFactor', 2, 'zoomGuard', 0.1);
    unknown = setdiff(fieldnames(opts), fieldnames(defaults));
    if ~isempty(unknown)
        error('line_search_strong_wolfe:unknownOption', ...
            'Unknown option(s): %s', strjoin(unknown, ', '));
    end
    names = fieldnames(defaults);
    for k = 1:numel(names)
        if ~isfield(opts, names{k})
            opts.(names{k}) = defaults.(names{k});
        end
    end

    if ~(isnumeric(opts.c2) && isscalar(opts.c2) && isfinite(opts.c2) ...
            && opts.c2 < 1)
        error('line_search_strong_wolfe:invalidWolfeConstants', ...
            'c2 must be less than 1.');
    end
    if ~(isnumeric(opts.c1) && isscalar(opts.c1) && isfinite(opts.c1) ...
            && opts.c1 > 0 && opts.c1 < opts.c2)
        error('line_search_strong_wolfe:invalidWolfeConstants', ...
            'c1 must be positive and less than c2.');
    end
    if ~(isnumeric(opts.alphaMin) && isscalar(opts.alphaMin) ...
            && isfinite(opts.alphaMin) && opts.alphaMin > 0)
        error('line_search_strong_wolfe:invalidStepBounds', ...
            'alphaMin must be a positive finite scalar.');
    end
    if ~(isnumeric(opts.alphaMax) && isscalar(opts.alphaMax) ...
            && isfinite(opts.alphaMax) && opts.alphaMax >= opts.alphaMin ...
            && opts.alphaMax <= 1)
        error('line_search_strong_wolfe:invalidStepBounds', ...
            'alphaMax must be between alphaMin and 1.');
    end
    if ~isempty(opts.alpha0) && ~(isnumeric(opts.alpha0) ...
            && isscalar(opts.alpha0) && isfinite(opts.alpha0) ...
            && opts.alpha0 > 0)
        error('line_search_strong_wolfe:invalidInitialStep', ...
            'alpha0 must be empty or a positive finite scalar.');
    end
    if ~(isnumeric(opts.maxEvals) && isscalar(opts.maxEvals) ...
            && isfinite(opts.maxEvals) && opts.maxEvals >= 1 ...
            && opts.maxEvals == round(opts.maxEvals))
        error('line_search_strong_wolfe:invalidMaxEvals', ...
            'maxEvals must be a positive integer.');
    end
    if ~(isnumeric(opts.growthFactor) && isscalar(opts.growthFactor) ...
            && isfinite(opts.growthFactor) && opts.growthFactor > 1)
        error('line_search_strong_wolfe:invalidGrowthFactor', ...
            'growthFactor must be greater than 1.');
    end
    if ~(isnumeric(opts.zoomGuard) && isscalar(opts.zoomGuard) ...
            && isfinite(opts.zoomGuard) && opts.zoomGuard > 0 ...
            && opts.zoomGuard < 0.5)
        error('line_search_strong_wolfe:invalidZoomGuard', ...
            'zoomGuard must be between 0 and 0.5.');
    end
end

function [trial, evals] = evaluate_trial(x, d, alpha, K, mu, varInd, evals)
    xTrial = x + alpha * d;
    [fTrial, gTrial] = kalmanObj(xTrial, K, mu, varInd);
    if ~isnumeric(fTrial) || ~isscalar(fTrial)
        error('line_search_strong_wolfe:invalidObjective', ...
            'kalmanObj must return a numeric scalar objective.');
    end
    if ~isnumeric(gTrial) || ~isvector(gTrial)
        error('line_search_strong_wolfe:invalidGradient', ...
            'kalmanObj must return a numeric vector gradient.');
    end
    gTrial = gTrial(:);
    if numel(gTrial) ~= numel(x)
        error('line_search_strong_wolfe:gradientSizeMismatch', ...
            'kalmanObj returned a gradient with the wrong number of elements.');
    end
    slope = gTrial' * d;
    trial = struct('alpha', alpha, 'f', fTrial, 'g', gTrial, ...
        'slope', slope, 'valid', isscalar(fTrial) && isfinite(fTrial) ...
        && all(isfinite(gTrial)) && isfinite(slope));
    evals.X(:, end + 1) = xTrial;
    evals.F(end + 1) = fTrial;
    evals.G(:, end + 1) = gTrial;
    evals.A(end + 1) = alpha;
end

function alpha = cubic_trial(lo, hi, guard)
    width = hi.alpha - lo.alpha;
    alpha = (lo.alpha + hi.alpha) / 2;
    if ~lo.valid || ~hi.valid
        return
    end

    % Fit a cubic in normalized t in [0, 1], matching F and dF/dt at both ends.
    if ~isfield(lo, 'slope') || ~isfield(hi, 'slope')
        return
    end
    c = lo.slope * width;
    deltaF = hi.f - lo.f;
    aTerm = deltaF - c;
    bTerm = hi.slope * width - c;
    cubic = bTerm - 2 * aTerm;
    quadratic = 3 * aTerm - bTerm;
    discriminant = (2 * quadratic)^2 - 12 * cubic * c;
    candidates = [];
    if abs(cubic) <= eps(max(1, abs(quadratic)))
        if abs(quadratic) > eps
            candidates = -c / (2 * quadratic);
        end
    elseif discriminant >= 0 && isfinite(discriminant)
        root = sqrt(discriminant);
        candidates = [(-2 * quadratic + root) / (6 * cubic), ...
                      (-2 * quadratic - root) / (6 * cubic)];
    end
    candidates = candidates(candidates > 0 & candidates < 1 & isfinite(candidates));
    if isempty(candidates)
        return
    end
    isMaximum = 6 * cubic .* candidates + 2 * quadratic < 0;
    candidates = candidates(isMaximum);
    if isempty(candidates)
        return
    end
    t = candidates(1);
    alpha = lo.alpha + t * width;
    alpha = min(hi.alpha - guard * width, ...
        max(lo.alpha + guard * width, alpha));
end

function [alpha, xNew, fNew, gNew] = accepted_result(trial, x, d)
    alpha = trial.alpha;
    xNew = x + alpha * d;
    fNew = trial.f;
    gNew = trial.g;
end

function evals = mark_accepted(evals, status, reason)
    evals.accepted = true;
    evals.status = status;
    evals.reason = reason;
end
