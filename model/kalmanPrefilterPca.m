function result = kalmanPrefilterPca(K, times)
%KALMANPREFILTERPCA Denoise observations and reconstruct filtered curves.
%
%   PCA is recalculated by runReducedIrCurvesInit using the reconstructed curves.
if numel(times) ~= K.nt
    error('kalmanrates:InvalidPrefilterInput', ...
          'times must contain one date per observation in K.');
end

originalZ = K.z;
originalEfInt = K.EfInt;
restoreModel = onCleanup(@() restoreModelState(K, originalZ, originalEfInt)); %#ok<NASGU> %Added 

[~, firstPass] = K.logLikelihoodEps();
xFirst = cellToMatrix(firstPass.xUpdate, K.nx);

zDenoised = cell(K.nt, 1);
for t = 1:K.nt % Syftet här är att rekonstruera observationerna från de filtrerade tillstånden, utan att inkludera observationsbrus.
    o = observationBasis(K, t);
    g = taylorInstrPC(K.pl, K.atAll{t}, o, K.oIndAll{t}, ...
                      K.tcAll{t}, xFirst(t, 1:K.ns)');
    quoteVariance = K.Iz{t} * K.Sigmav(:) / 100;
    noise = sqrt(quoteVariance) .* randn(size(quoteVariance));
    zDenoised{t} = g + K.Iz{t} * xFirst(t, K.ns+1:end)' + noise;
end

K.z = zDenoised;
[~, secondPass] = K.logLikelihoodEps();
xSecond = cellToMatrix(secondPass.xUpdate, K.nx);
curves = reconstructCurves(K, xSecond);

result.times = times(:);
result.xFirst = xFirst;
result.zDenoised = zDenoised;
result.xSecond = xSecond;
result.curves = curves;
end

function matrix = cellToMatrix(values, numberOfStates)
matrix = zeros(numel(values), numberOfStates);
for t = 1:numel(values)
    matrix(t, :) = values{t}';
end
end

function o = observationBasis(K, t)
observationTimes = K.oTAll{t};
o = [-K.EfInt(observationTimes, :) ...
     zeros(size(observationTimes, 1), K.nc)];
datesStepRel = K.datesStepRelAll{t};
for i = 1:K.nc
    o(:, K.np+i) = -max(observationTimes - (datesStepRel(i) + 1), 0) / 365;
end
end

function curves = reconstructCurves(K, states)
numberOfTenors = size(K.Ef, 1);
curves = zeros(numberOfTenors, K.nt);
for t = 1:K.nt
    stepBasis = zeros(numberOfTenors, K.nc);
    datesStepRel = K.datesStepRelAll{t};
    for i = 1:K.nc
        firstStepTenor = datesStepRel(i) + 1;
        if firstStepTenor >= 1 && firstStepTenor <= numberOfTenors
            stepBasis(firstStepTenor:end, i) = 1;
        end
    end
    curves(:, t) = [K.Ef stepBasis] * states(t, 1:K.ns)';
end
end

function restoreModelState(K, originalZ, originalEfInt)
K.z = originalZ;
K.EfInt = originalEfInt;
end
