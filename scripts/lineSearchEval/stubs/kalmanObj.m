function [f, g] = kalmanObj(x, K, ~, ~)
% kalmanObj - Räknande attrapp för utvärderingen av linjesökningen (#97).
%
% Läggs först på sökvägen av lineSearchEvalPaths och tas bort efteråt, så
% att den riktiga model/kalmanObj.m inte skuggas i resten av sessionen.
%
% K är en struct från lineSearchInstance eller optimizationInstance med
%   fun      [f, g] = K.fun(x), syntetisk målfunktion med brus
%   counter  EvalCounter, ökas med 1 per anrop
% Ett funktionshandtag K fungerar också (som tests/stubs/kalmanObj.m),
% men räknas inte.

    if isa(K, 'function_handle')
        [f, g] = K(x);
        return
    end
    K.counter.n = K.counter.n + 1;
    [f, g] = K.fun(x);
end
