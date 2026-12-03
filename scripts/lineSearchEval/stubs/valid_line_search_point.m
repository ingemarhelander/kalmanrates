function ok = valid_line_search_point(x, K, ~)
% valid_line_search_point - Attrapp för utvärderingen (#97).
%
% Den riktiga funktionen (scripts/line_search) bygger parametervektorn ur
% Kalman-modellen. Här avgör testproblemet själv om punkten är giltig
% (alla varianser > 0), via K.valid. Kostar ingen kalmanObj-körning,
% precis som den riktiga.

    ok = K.valid(x);
end
