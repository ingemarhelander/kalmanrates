function [f, g] = kalmanObj(x, K, ~, ~)
% kalmanObj - Attrapp som ersätter model/kalmanObj.m i tester och demos.
%
% K är ett funktionshandtag [f, g] = K(x), så att line_search_main kan köras
% på en påhittad målfunktion utan Kalmanfilter, data eller mex. K kan också
% vara en struct med handtaget i K.fn och modellens fält (thetaF, Sigmav,
% ...), för tester där valid_line_search_point behöver dem (utökningen).
% Läggs bara på sökvägen av de tester och demos som använder den.

    if isstruct(K)
        [f, g] = K.fn(x);
    else
        [f, g] = K(x);
    end
end
