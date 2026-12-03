classdef EvalCounter < handle
    % EvalCounter - Räknar kalmanObj-körningar i utvärderingen (#97).
    %
    % Ett handtagsobjekt, så att räknaren i K.counter delas av alla kopior
    % av K (line_search_main, extend_polynomial_fit och denoise får var sin
    % kopia av structen men samma räknare).
    properties
        n = 0
    end
    methods
        function reset(obj)
            obj.n = 0;
        end
    end
end
