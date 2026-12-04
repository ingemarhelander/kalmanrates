%% checkCurveLevel.m
% Hur mycket av kurserna som förklaras av kurvan (PCA-faktorer och CB-steg)
% och hur mycket kontraktsfaktorerna bär, för startparametrarna och de
% optimerade parametrarna i data/kalmanOptimizeResult.mat.
%
% Likelihooden (f) mäter bara prognosen av kurserna, alltså kurva plus
% kontraktsfaktor. Stora kontraktsfaktorer (tiotals bp eller mer) betyder att
% kurvan själv ligger fel även om f och prognosfelet ser bra ut. Se
% docs/startpunkter.md, avsnitt 2.6.
%
% Kör kalmanOptimizeMain först. Valfritt: sätt resultFile till en annan fil
% i data/ (t.ex. en kopia kalmanOptimizeResult_<tid>.mat) innan skriptet körs.

run(fullfile(fileparts(mfilename('fullpath')), '..', 'setupPaths.m'));
if ~exist('resultFile', 'var')
    resultFile = 'kalmanOptimizeResult.mat';
end
R = load(dataPath(resultFile));
[K, times] = loadKalmanModel(R.modelFile);
burnIn = 20;   % första dagarna räknas inte (filtret ställer in sig)

periodNames = {'optimering', 'out-of-sample'};
idxOpt = selectDays(times, R.periods.optimizeStart, R.periods.optimizeEnd);
if isempty(R.periods.outOfSampleStart)
    idxAll = idxOpt;
else
    idxOos = selectDays(times, R.periods.outOfSampleStart, R.periods.outOfSampleEnd);
    idxAll = idxOpt(1):idxOos(end);
end
isOos = ~ismember(idxAll(:), idxOpt);
KS = subsetKalmanModel(K, idxAll);

fprintf('\n%s (%s), modell %s\n', resultFile, R.savedAt, R.modelFile);
fprintf('Startpunkt: %s. Värden i bp (RMS), de första %d dagarna borträknade.\n', ...
        R.periods.startPoint, burnIn);
fprintf('%-12s %-14s %22s %16s\n', 'Parametrar', 'Period', 'Kontraktsfaktorer', 'Prognosfel');
sets = {'start', R.xStart; 'optimerade', R.xOpt};
for s = 1:2
    [cf, err, day] = curve_split(KS, sets{s, 2});
    keep = day > burnIn;
    for p = 1:2
        m = keep & (isOos(day) == (p == 2));
        if ~any(m), continue; end
        fprintf('%-12s %-14s %10.1f (max %6.1f) %16.2f\n', sets{s, 1}, periodNames{p}, ...
                1e4*sqrt(mean(cf(m).^2)), 1e4*max(abs(cf(m))), 1e4*sqrt(mean(err(m).^2)));
    end
end

function [cf, err, day] = curve_split(KS, pv)
% Kalmanfiltret som i filterDays. Per observation: kontraktsfaktorns del av
% kursen efter uppdatering (cf), prognosfelet en dag framåt (err) och dagen.
    np = KS.np;  nc = KS.nc;  nu = KS.nu;  nx = np + nc + nu;  ns = np + nc;
    thetaF = pv(1:nx);  Sv = pv(nx+(1:nu));  Sw = pv(nx+nu+(1:nx));
    a0 = pv(2*nx+nu+(1:nx));  S0 = pv(3*nx+nu+(1:nx));
    Ef = KS.Ef;  Ef(:) = pv(4*nx+nu+1:end);
    EfInt = [zeros(1, np); cumsum(Ef, 1)]/365;
    n = sum(KS.nz);  cf = zeros(n, 1);  err = zeros(n, 1);  day = zeros(n, 1);  k = 0;
    for t = 1:KS.nt
        F  = sparse(KS.A{t}*diag(thetaF)*KS.B{t});
        Cv = KS.G{t}*diag(Sv)*KS.G{t}';
        Cw = KS.D{t}*diag(Sw)*KS.D{t}';
        if t == 1
            xp = F*a0;  Pp = F*diag(S0)*F' + Cw;
        else
            xp = F*xu;  Pp = F*Pu*F' + Cw;
        end
        o = [-EfInt(KS.oTAll{t}, :) zeros(size(KS.oTAll{t}, 1), nc)];
        for i = 1:nc
            o(:, np+i) = -max(KS.oTAll{t} - (KS.datesStepRelAll{t}(i) + 1), 0)/365;
        end
        [g, G] = taylorInstrPC(KS.pl, KS.atAll{t}, o, KS.oIndAll{t}, KS.tcAll{t}, xp(1:ns));
        H = [G KS.Iz{t}];
        e = KS.z{t} - (H*xp + g - G*xp(1:ns));
        S = H*Pp*H' + Cv;  Kg = (Pp*H')/S;
        xu = xp + Kg*e;  Pu = Pp - Kg*H*Pp;
        m = KS.nz(t);
        cf(k+(1:m)) = KS.Iz{t}*xu(ns+1:end);
        err(k+(1:m)) = e;
        day(k+(1:m)) = t;
        k = k + m;
    end
end
