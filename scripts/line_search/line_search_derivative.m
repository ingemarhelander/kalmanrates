function [alpha, xNew, fNew, gNew, evals] = line_search_derivative(x, f, g, d, K, mu, varInd)
% line_search_derivative - Handledarens linjesökning med derivatan.
%
% Som line_search (handledarens backtracking), men steget bedöms efter
% derivatan längs d, dfNew = g(x + alpha*d)'*d, i stället för efter om F
% har ökat. Enligt handledaren är det den enklaste version han kört
% framgångsrikt: man studerar när derivatan bytt tecken.
%
% Derivatan är positiv i alpha = 0. Är den negativ i alpha har steget gått
% förbi toppen, och alpha halveras. När den åter är >= 0 ligger toppen
% mellan alpha och 2*alpha, och steget godtas. Är derivatan redan >= 0 i
% första steget godtas det direkt. Är F NaN/Inf halveras steget oavsett
% derivatan, som i line_search. Högst maxLsIter halveringar; därefter tas
% sista punkten, som i line_search.
%
% evals: alla utvärderade punkter, startpunkten först, en per kolumn
% (evals.X, evals.F, evals.G).

    maxLsIter = 50;
    evals.X = x;  evals.F = f;  evals.G = g;
    alpha = initial_step_length(g, d);
    xNew = x + alpha*d;
    [fNew, gNew] = kalmanObj(xNew, K, mu, varInd);
    evals.X(:, end+1) = xNew;  evals.F(1, end+1) = fNew;  evals.G(:, end+1) = gNew;
    lsIter = 1;
    while true
        dfNew = gNew'*d;
        print_line_search(lsIter, alpha, fNew, f, dfNew)
        if isfinite(fNew) && dfNew >= 0
            break;                   % derivatan har bytt tecken: klart
        end
        alpha = alpha/2;
        xNew = x + alpha*d;
        [fNew, gNew] = kalmanObj(xNew, K, mu, varInd);
        evals.X(:, end+1) = xNew;  evals.F(1, end+1) = fNew;  evals.G(:, end+1) = gNew;
        lsIter = lsIter + 1;
        if lsIter > maxLsIter
            break;
        end
    end
end

function alpha = initial_step_length(g, d)
% Steps are far too long in the beginning, so cap the step such that the
% predicted (linear) increase in the objective is at most objInc.

    objInc   = 1E2;
    alphaMin = 1E-5;

    alpha = 1;
    alphaObjInc = objInc/(g'*d);
    alpha = min(alpha, alphaObjInc);
    alpha = max(alpha, alphaMin);
end

function print_line_search(lsIter, alpha, fNew, f, dfNew)
    fprintf('LS iteration %2d: alpha = %12d, fvalNew-fval = %12f, dfNew = %12d\n', lsIter, alpha, fNew-f, dfNew);
    if isnan(fNew)
        fprintf('Warning: objective is NaN in line search\n');
    end
end
