function [extendedFit, extendedEvals] = extend_polynomial_fit( ...
    x, d, K, mu, varInd, evals, opts)
% Utökning av linjesökningen mot variansgränsen (polen vid alpha = pole).
%
% Anropas av line_search_main bara när toppen ligger bortom linjesökningens
% punkter: den bästa punkten är den längst till höger och lutningen där är
% inte liten (se line_search_main). Punkterna ingår i det som returneras,
% så den bästa av dem kan bli det valda steget.
%
%   Start: från den bästa punkten om den ligger vid eller bortom startAlpha,
%          annars mäts startAlpha först.
%   Steg:  jämnt i s = -log(1 - alpha/pole), tätare mot polen.
%   Stopp: när den uppmätta lutningen i senaste punkten är <= 0 (maximum
%          passerat och inringat), när inget steg återstår före polen,
%          eller efter maxEvals punkter.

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

    % Bästa punkten från linjesökningen
    [~, jBest] = max(extendedEvals.F);
    alphaBest = extendedEvals.A(jBest);

    % Återanvänd startpunkten om den redan finns.
    existing = find(abs(extendedEvals.A - alphaStart) <= ...
                    opts.duplicateTol, 1);

    if alphaBest >= alphaStart
        % Bästa punkten ligger redan vid eller bortom startAlpha: fortsätt
        % därifrån mot polen i stället för att mäta startAlpha (som ligger
        % till vänster om den bästa punkten och inte kan vara bättre).
        alphaCurrent = alphaBest;
        say(opts, '  Extension: startar från bästa punkten alpha = %.6f\n', alphaCurrent);
    elseif ~isempty(existing)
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

        [fTry, gTry] = kalmanObj(x + alphaTry*d, K, mu, varInd);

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

        % Uppmätt lutning i senaste punkten. <= 0: maximum är passerat och
        % ligger mellan den här punkten och den förra.
        iCur = find(abs(extendedEvals.A - alphaCurrent) <= opts.duplicateTol, 1, 'last');
        slope = extendedEvals.G(:, iCur)'*d;

        say(opts, '  Extension: alpha = %.6f, dF/dalpha = %+.6e\n', ...
            alphaCurrent, slope);

        if slope <= 0
            stopReason = sprintf( ...
                'lutningen är %+.3e <= 0 vid alpha = %.4g, maximum passerat.', ...
                slope, alphaCurrent);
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

        [fTry, gTry] = kalmanObj(x + alphaTry*d, K, mu, varInd);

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
        'maxEvals', 50, ...
        'pole', 1/0.99, ...
        'verbose', false, ...
        'dS', 0.5, ...
        'duplicateTol', 1e-10, ...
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
