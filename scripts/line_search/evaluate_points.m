function [F, G, failed] = evaluate_points(x, d, alphas, mu, varInd, KPool)
% evaluate_points - kalmanObj i punkterna x + alphas(i)*d, parallellt.
%
% Punkterna beror inte på varandra, så de körs i en parfor. KPool är
% modellen K som parallel.pool.Constant (skapas en gång per körning i
% kalmanOptimizeMain), så att K inte skickas till workers vid varje anrop.
% Utan Parallel Computing Toolbox kör parfor som en vanlig loop; KPool kan
% då vara vilken struct som helst med fältet Value.
%
% Ett fel i kalmanObj (t.ex. i mex för en punkt som en seriell sökning
% aldrig hade mätt) avbryter inte de andra punkterna: punkten markeras i
% failed och F, G blir NaN. Den som använder en sådan punkt ska köra
% kalmanObj för den igen seriellt, så att felet syns som förut.
%
% In:   x, d     punkt och sökriktning
%       alphas   steglängder (radvektor)
%       mu, varInd  som till kalmanObj
%       KPool    parallel.pool.Constant(K), eller struct('Value', K)
% Ut:   F        1 x n funktionsvärden
%       G        numel(x) x n gradienter
%       failed   1 x n logisk, true där kalmanObj gav fel

    n = numel(alphas);
    F = nan(1, n);
    G = nan(numel(x), n);
    failed = false(1, n);
    parfor i = 1:n
        try
            [Fi, Gi] = kalmanObj(x + alphas(i)*d, KPool.Value, mu, varInd);
            F(i) = Fi;
            G(:, i) = Gi(:);
        catch
            failed(i) = true;
        end
    end
end
