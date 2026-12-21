function result = kalmanPrefilterPca(K, times, optimizeIdx, addNoise, xOpt)
%KALMANPREFILTERPCA Denoise observations and reconstruct filtered curves.
%
%   Kör Kalmanfiltret på de riktiga priserna z och bygger rena priser från
%   kurvtillstånden (beteckningar som i kalmanRante.pdf, ekv. 13):
%
%       zDenoised_t = g_t(x_t^{t,s})
%
%   Mätbruset v_t och de instrumentspecifika tillstånden x^u tas bort.
%   Filtret körs med samma startpunkt som kalmanOptimizeMain med
%   start_point data (data_start_point på dagarna optimizeIdx). Med
%   modellens egna startvärden (Sigmav = 10, Sigmaw = Sigma0 = 1 för x^u,
%   ax = 0) tar x^u upp en jämn kurvform på upp till ±60 bps, som annars
%   hamnar som ett systematiskt fel i de förfiltrerade kurvorna.
%   Om addNoise är true läggs slumpmässigt mätbrus till med standardavvikelsen
%   sqrt(Sigmav)/100 (motsvarande varians Sigmav/10000).
%   AddNoise är false som standard.
%
%   Ges xOpt (hela parametervektorn, xOpt i kalmanOptimizeResult.mat) körs
%   filtret med de optimerade parametrarna i stället för data_start_point.
%
%   PCA is recalculated by runReducedIrCurvesInit using the reconstructed curves.
if nargin < 4 || isempty(addNoise)
    addNoise = false;
end
if nargin < 5
    xOpt = [];
end
if numel(times) ~= K.nt
    error('kalmanrates:InvalidPrefilterInput', ...
          'times must contain one date per observation in K.');
end

original = struct('z', {K.z}, 'EfInt', K.EfInt, 'thetaF', K.thetaF, 'Sigmav', K.Sigmav, ...
                  'Sigmaw', K.Sigmaw, 'ax', K.ax, 'Sigma0', K.Sigma0);
restoreModel = onCleanup(@() restoreModelState(K, original)); %#ok<NASGU>
if isempty(xOpt)
    K = data_start_point(K, optimizeIdx);
else
    % Parametrarna måste höra till den här modellen: samma längd och samma
    % PCA (Ef optimeras inte, så den ska vara oförändrad).
    nEf = numel(K.Ef);
    nParams = numel(K.thetaF) + numel(K.Sigmav) + numel(K.Sigmaw) + ...
              numel(K.ax) + numel(K.Sigma0) + nEf;
    if numel(xOpt) ~= nParams || ...
            ~isequal(reshape(xOpt(end-nEf+1:end), size(K.Ef)), K.Ef)
        error('kalmanrates:ModelAlignment', ...
              'The optimized parameters do not belong to this model (size or PCA differs).');
    end
    K.storeParamVec(xOpt(:));
end
params = struct('thetaF', K.thetaF, 'Sigmav', K.Sigmav, 'Sigmaw', K.Sigmaw, ...
                'ax', K.ax, 'Sigma0', K.Sigma0);

[~, firstPass] = K.logLikelihoodEps();
xFirst = cellToMatrix(firstPass.xUpdate, K.nx);

zDenoised = cell(K.nt, 1);
for t = 1:K.nt % Rena priser från kurvtillstånden, utan v_t och x^u.
    o = observationBasis(K, t);
    zDenoised{t} = taylorInstrPC(K.pl, K.atAll{t}, o, K.oIndAll{t}, ...
                                 K.tcAll{t}, xFirst(t, 1:K.ns)');
    if addNoise
        quoteStd = sqrt(full(K.Iz{t} * K.Sigmav(:))) / 100;
        zDenoised{t} = zDenoised{t} + quoteStd .* randn(size(quoteStd));
    end
end

K.z = zDenoised;
[~, secondPass] = K.logLikelihoodEps();
xSecond = cellToMatrix(secondPass.xUpdate, K.nx);
curves = reconstructCurves(K, xSecond);

result.times = times(:);
result.xFirst = xFirst;
result.zDenoised = zDenoised;
result.params = params;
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

function restoreModelState(K, original)
K.z = original.z;
K.EfInt = original.EfInt;
K.thetaF = original.thetaF;
K.Sigmav = original.Sigmav;
K.Sigmaw = original.Sigmaw;
K.ax = original.ax;
K.Sigma0 = original.Sigma0;
end
