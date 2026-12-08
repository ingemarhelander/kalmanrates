function [extendedFit, extendedEvals] = extend_polynomial_fit( ...
    x, d, K, mu, varInd, evals, opts)
% Utökning av linjesökningen mot variansgränsen (polen vid alpha = pole).
%
% Anropas av line_search_main efter varje sökning med polynom (om ext_enable
% inte är 0), även när den bästa punkten inte är den längst till höger.
% Punkterna ingår i det som returneras, så den bästa av dem kan bli det
% valda steget.
%
%   Start: startAlpha mäts alltid först (om den inte redan finns), oavsett
%          var linjesökningens bästa punkt ligger.
%   Steg:  jämnt i s = -log(1 - alpha/pole), tätare mot polen.
%   Stopp: när polynomets dF/dalpha <= -derivativeThreshold, när inget
%          steg återstår före alphaLimit, eller efter maxEvals punkter.
%
% Parallellt (opts.KPool satt, se kalmanOptimizeMain): stegen beror inte på
% mätningarna, bara stoppet gör det. När en punkt behövs planeras därför
% den och de följande (upp till batchSize, högst så många som maxEvals
% tillåter) med samma stegregel, och alla mäts på en gång i
% evaluate_points. Loopen nedan är oförändrad och hämtar värdena i tur och
% ordning, så resultatet blir detsamma som seriellt; punkter efter stoppet
% används inte. Saknas en punkt (t.ex. efter backtracking) planeras en ny
% omgång från den.

    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    opts = default_extension_opts(opts);

    if isempty(evals.fit)
        error('extend_polynomial_fit:NoFit', ...
              'evals.fit är tomt. Det finns inget polynom att utvidga.');
    end
    if exist('valid_line_search_point', 'file') ~= 2
        error('extend_polynomial_fit:MissingValidator', ...
              'valid_line_search_point.m kunde inte hittas på MATLAB-sökvägen.');
    end
    if ~isfield(evals, 'A') || ~isfield(evals, 'G')
        error('extend_polynomial_fit:MissingData', ...
              'evals måste innehålla fälten A och G.');
    end

    extendedEvals = evals;
    extendedFit = extendedEvals.fit{end};
    alphaMax = extendedEvals.fitAlphaMax{end};

    if ~(isscalar(alphaMax) && isfinite(alphaMax) && alphaMax > 0)
        error('extend_polynomial_fit:InvalidAlphaMax', ...
              'alphaMax måste vara ett ändligt positivt tal.');
    end

    alphaCurrent = 0;
    alphaStart = opts.startAlpha;

    % Radnummer för nya punkter, fortsätter linjesökningens numrering
    if ~isempty(opts.table)
        nextNr = opts.table.firstNr;
    else
        nextNr = NaN;
    end
    if ~isfield(extendedEvals, 'nr')
        extendedEvals.nr = NaN(size(extendedEvals.A));
    end

    % Återanvänd startpunkten om den redan finns. Annars mäts startAlpha
    % alltid först, även om linjesökningens bästa punkt ligger längre ut,
    % så att utökningens punkter hamnar på samma s-värden i varje iteration.
    existing = find(abs(extendedEvals.A - alphaStart) <= ...
                    opts.duplicateTol, 1);

    cache = struct('alpha', [], 'F', [], 'G', [], 'failed', []);   % parallellt mätta punkter

    if ~isempty(existing)
        alphaCurrent = extendedEvals.A(existing);
        say(opts, '  Extension: alpha = %.6f finns redan.\n', alphaCurrent);
    else
        [alphaTry, isValid] = find_valid_alpha( ...
            x, d, K, varInd, alphaCurrent, alphaStart, opts);

        if ~isValid
            extendedEvals.extensionReason = ...
                'Ingen giltig startpunkt kunde hittas vid alpha = 0.95.';
            say(opts, '  Extension stoppad: %s\n', extendedEvals.extensionReason);
            return
        end

        [fTry, gTry, cache] = evaluate_extension_point(x, d, K, mu, varInd, ...
            alphaTry, extendedEvals.A, 1 + opts.maxEvals, cache, opts);

        if ~(isfinite(fTry) && all(isfinite(gTry)))
            extendedEvals.extensionReason = ...
                'Kalman returnerade NaN/Inf vid startpunkten.';
            say(opts, '  Extension stoppad: %s\n', extendedEvals.extensionReason);
            return
        end

        extendedEvals = append_evaluation( ...
            extendedEvals, alphaTry, x + alphaTry*d, fTry, gTry, nextNr);
        nextNr = nextNr + 1;

        alphaCurrent = alphaTry;

        [extendedFit, extendedEvals] = refit_polynomial( ...
            extendedEvals, alphaMax, d);
        print_row(opts, extendedEvals, extendedFit, d);

        say(opts, '  Extension: startpunkt alpha = %.6f\n', alphaCurrent);
    end

    nNewEvals = 0;
    stopReason = '';

    while nNewEvals < opts.maxEvals

        % Polynomets lutning i senaste punkten (inte den uppmätta). Stopp
        % först när den når -derivativeThreshold, alltså i praktiken nära
        % polen: utökningen fortsätter förbi toppen, för stabilitet.
        tCurrent = alphaCurrent / alphaMax;
        derivative = poly_slope(extendedFit, tCurrent) / alphaMax;

        say(opts, '  Extension: alpha = %.6f, dF/dalpha = %+.6e\n', ...
            alphaCurrent, derivative);

        if derivative <= -opts.derivativeThreshold
            stopReason = sprintf( ...
                'dF/dalpha nådde -%.3e.', opts.derivativeThreshold);
            break
        end

        % Steg jämnt i s = -log(1 - alpha/c), så att punkterna blir tätare mot polen
        cAlpha = opts.pole;                               % pol i alpha-enheter
        sCur   = -log(1 - alphaCurrent/cAlpha);
        sNext  = sCur + opts.dS;                          % t.ex. dS = 0.5
        alphaTarget = min(cAlpha*(1 - exp(-sNext)), opts.alphaLimit);

        if alphaTarget <= alphaCurrent + opts.duplicateTol
            stopReason = 'Ingen ytterligare steglängd återstår före alphaLimit.';
            break
        end

        [alphaTry, isValid] = find_valid_alpha( ...
            x, d, K, varInd, alphaCurrent, alphaTarget, opts);

        if ~isValid
            stopReason = 'Ingen giltig punkt hittades över minStep.';
            break
        end

        existing = find(abs(extendedEvals.A - alphaTry) <= ...
                        opts.duplicateTol, 1);
        if ~isempty(existing)
            alphaCurrent = extendedEvals.A(existing);
            continue
        end

        [fTry, gTry, cache] = evaluate_extension_point(x, d, K, mu, varInd, ...
            alphaTry, extendedEvals.A, opts.maxEvals - nNewEvals, cache, opts);

        % Backtracking även om Kalman trots giltighetskontrollen ger NaN/Inf.
        if ~(isfinite(fTry) && all(isfinite(gTry)))
            delta = alphaTry - alphaCurrent;
            accepted = false;

            while delta/2 >= opts.minStep
                delta = delta/2;
                alphaBack = alphaCurrent + delta;

                if ~valid_line_search_point(x + alphaBack*d, K, varInd)
                    continue
                end

                [fBack, gBack] = kalmanObj( ...
                    x + alphaBack*d, K, mu, varInd);

                if isfinite(fBack) && all(isfinite(gBack))
                    alphaTry = alphaBack;
                    fTry = fBack;
                    gTry = gBack;
                    accepted = true;
                    break
                end
            end

            if ~accepted
                stopReason = 'Kalman gav NaN/Inf och backtracking misslyckades.';
                break
            end
        end

        extendedEvals = append_evaluation( ...
            extendedEvals, alphaTry, x + alphaTry*d, fTry, gTry, nextNr);
        nextNr = nextNr + 1;

        alphaCurrent = alphaTry;
        nNewEvals = nNewEvals + 1;

        [extendedFit, extendedEvals] = refit_polynomial( ...
            extendedEvals, alphaMax, d);
        print_row(opts, extendedEvals, extendedFit, d);

        say(opts, '  Extension: ny punkt alpha = %.6f, F = %.8f\n', ...
            alphaCurrent, fTry);
    end

    if isempty(stopReason)
        stopReason = sprintf('maxEvals = %d nåddes.', opts.maxEvals);
    end

    extendedEvals.extensionReason = stopReason;
    extendedEvals.extensionEvaluations = nNewEvals;

    say(opts, '  Extension avslutad efter %d nya utvärderingar: %s\n', ...
        nNewEvals, stopReason);
end


function [alphaTry, isValid] = find_valid_alpha( ...
    x, d, K, varInd, alphaCurrent, alphaTarget, opts)

    delta = alphaTarget - alphaCurrent;
    isValid = false;
    alphaTry = NaN;

    while delta >= opts.minStep
        candidate = alphaCurrent + delta;

        if valid_line_search_point(x + candidate*d, K, varInd)
            alphaTry = candidate;
            isValid = true;
            return
        end

        delta = delta/2;
    end
end


function [fTry, gTry, cache] = evaluate_extension_point(x, d, K, mu, varInd, ...
    alphaTry, knownA, nMax, cache, opts)
% kalmanObj i x + alphaTry*d. Seriellt (opts.KPool tomt): direkt. Parallellt:
% från cache om punkten redan är mätt, annars planeras alphaTry och upp
% till batchSize - 1 följande punkter (högst nMax) och mäts på en gång.
    if isempty(opts.KPool)
        [fTry, gTry] = kalmanObj(x + alphaTry*d, K, mu, varInd);
        return
    end
    i = find(cache.alpha == alphaTry, 1);
    if isempty(i)
        plan = plan_extension_alphas(x, d, K, varInd, alphaTry, knownA, ...
                                     min(nMax, opts.batchSize), opts);
        [F, G, failed] = evaluate_points(x, d, plan, mu, varInd, opts.KPool);
        cache = struct('alpha', plan, 'F', F, 'G', G, 'failed', failed);
        i = 1;
    end
    if cache.failed(i)
        % Fel på en worker: kör om här, så att felet syns som seriellt
        [fTry, gTry] = kalmanObj(x + alphaTry*d, K, mu, varInd);
        return
    end
    fTry = cache.F(i);
    gTry = cache.G(:, i);
end

function plan = plan_extension_alphas(x, d, K, varInd, alphaFirst, knownA, nMax, opts)
% De alpha som utökningsloopen kommer att mäta från alphaFirst, om varje
% mätning är giltig: samma stegregel, giltighetskontroll och dubblettkoll
% som i loopen. Högst nMax punkter, alphaFirst först.
    plan = alphaFirst;
    known = [knownA(:)', alphaFirst];
    alphaCurrent = alphaFirst;
    for guard = 1:4*max(nMax, 1)
        if numel(plan) >= nMax
            break
        end
        cAlpha = opts.pole;
        sCur   = -log(1 - alphaCurrent/cAlpha);
        sNext  = sCur + opts.dS;
        alphaTarget = min(cAlpha*(1 - exp(-sNext)), opts.alphaLimit);
        if alphaTarget <= alphaCurrent + opts.duplicateTol
            break
        end
        [alphaTry, isValid] = find_valid_alpha( ...
            x, d, K, varInd, alphaCurrent, alphaTarget, opts);
        if ~isValid
            break
        end
        existing = find(abs(known - alphaTry) <= opts.duplicateTol, 1);
        if ~isempty(existing)
            alphaCurrent = known(existing);
            continue
        end
        plan(end+1) = alphaTry; %#ok<AGROW>
        known(end+1) = alphaTry; %#ok<AGROW>
        alphaCurrent = alphaTry;
    end
end

function print_row(opts, evals, fit, d)
% Tabellrad för senaste punkten, i samma format som line_search_main.
    if isempty(opts.table) || ~opts.table.show
        return
    end
    note = '';
    if isfield(fit, 'illConditioned') && fit.illConditioned
        note = ' (polynomet dåligt bestämt)';
    elseif isfield(fit, 'converged') && ~fit.converged
        note = ' (polynomet ej konvergerat)';
    end
    q = evals.Q(end);
    qStr = '';
    if ~isnan(q)
        qStr = sprintf('%d', q);
    end
    fprintf('    %2d  %.3e  %+.3e  %+.3e  %4s  %-9s  %s\n', evals.nr(end), evals.A(end), ...
            evals.F(end) - opts.table.f0, evals.G(:, end)'*d, qStr, '', ['utökning', note]);
end

function evals = append_evaluation(evals, alpha, xNew, fNew, gNew, nr)

    evals.nr(end+1) = nr;
    evals.X(:, end+1) = xNew;
    evals.F(end+1) = fNew;
    evals.G(:, end+1) = gNew;
    evals.A(end+1) = alpha;
    evals.Q(end+1) = NaN;
    evals.AHat(end+1) = NaN;
end


function [fit, evals] = refit_polynomial(evals, alphaMax, d)

    t = evals.A(:) / alphaMax;
    F = evals.F(:);
    S = alphaMax * (evals.G' * d);

    [q, fit, info] = select_poly_degree(t, F, S, struct('pole', (1/0.99)/alphaMax));

    if isempty(q)
        % Reservväg: använd föregående fit om inget val gick att göra
        fit = evals.fit{end};
        q = evals.Q(find(~isnan(evals.Q), 1, 'last'));
        if isempty(q), q = NaN; end
    end

    evals.fit{end+1} = fit;
    evals.fitInfo{end+1} = info;
    evals.fitAlpha{end+1} = t;
    evals.fitF{end+1} = F;
    evals.fitSlope{end+1} = S;
    evals.fitAlphaMax{end+1} = alphaMax;

    evals.Q(end) = q;
end


function opts = default_extension_opts(opts)

    def = struct( ...
        'startAlpha', 0.95, ...
        'alphaLimit', 1.3, ...
        'negSlope', 0.4, ...
        'stepScale', 0.02, ...
        'slopeFloor', 1e-8, ...
        'minStep', 1e-9, ...
        'maxStep', 0.05, ...
        'derivativeThreshold', 1e6, ...
        'maxEvals', 50, ...
        'pole', 1/0.99, ...
        'verbose', false, ...
        'dS', 0.5, ...
        'duplicateTol', 1e-10, ...
        'KPool', [], ...         % parallel.pool.Constant(K): mät parallellt
        'batchSize', 1, ...      % punkter per parallell omgång (antal workers)
        'table', []);            % sätts av line_search_main: show, f0, firstNr

    unknown = setdiff(fieldnames(opts), fieldnames(def));
    if ~isempty(unknown)
        error('extend_polynomial_fit:UnknownOption', ...
              'Okänd inställning: %s', strjoin(unknown, ', '));
    end

    names = fieldnames(def);
    for k = 1:numel(names)
        if ~isfield(opts, names{k})
            opts.(names{k}) = def.(names{k});
        end
    end
end

function say(opts, varargin)
% Skriver bara ut om ext_verbose är på.
    if opts.verbose
        fprintf(varargin{:});
    end
end
