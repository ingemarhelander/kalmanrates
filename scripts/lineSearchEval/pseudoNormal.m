function z = pseudoNormal(x, R, phase)
% pseudoNormal - Deterministiskt "brus": ungefär N(0,1), men en fast
% funktion av x.
%
% Kalman-målfunktionen är deterministisk: samma x ger samma F och g. Bruset
% i testproblemen måste bete sig likadant, annars kan line_search_main få
% olika värden i samma punkt (dMin-stoppet förutsätter att det inte går).
%
% In:   x      punkt (kolumnvektor)
%       R      m x numel(x) slumpmatris, ett brusvärde per rad
%       phase  m x 1 fas i [0, 2*pi)
% Ut:   z      m x 1, ungefär oberoende N(0,1) för punkter som skiljer sig
%              mer än ca 1e-11 (relativt) åt

    u = sin(1e7*(R*x(:)) + phase)*43758.5453;
    u = u - floor(u);                         % ungefär likformig i [0, 1)
    u = min(max(u, 1e-12), 1 - 1e-12);
    z = sqrt(2)*erfinv(2*u - 1);
end
