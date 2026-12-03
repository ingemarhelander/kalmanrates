function inst = lineSearchInstance(problem, noiseRel, seed, alphaLimit)
% lineSearchInstance - Ett linjeproblem med brus, redo för linjesökningen.
%
% x är alpha själv (x0 = 0, d = 1), så kalmanObj(x0 + alpha*d, K) = phi(alpha).
%
% In:   problem     ett element ur lineSearchProblems
%       noiseRel    brusnivå relativt problemet: sF = noiseRel*(phi* - phi(0)),
%                   sG = noiseRel*dphi(0). 0 = inget brus.
%       seed        frö för brusets fas (samma frö ger samma brus)
%       alphaLimit  (valfri) längsta steg som räknas som möjligt, standard
%                   polen - 1e-5 (utökningens gräns med ext_limitMargin 1e-5)
% Ut:   inst        name, noiseRel, seed, K (fun, valid, counter), x0, d,
%                   f0True, S0True, alphaStar, phiStar (bästa möjliga på
%                   [0, alphaLimit] utan brus), alphaStar1 och phiStar1
%                   (samma på [0, 1], dit backtracking når), trueValue(a)

    if nargin < 4 || isempty(alphaLimit)
        alphaLimit = problem.pole - 1e-5;
    end
    hi = min(alphaLimit, problem.nanAbove);
    [inst.alphaStar, inst.phiStar] = best_on(problem, hi);
    [inst.alphaStar1, inst.phiStar1] = best_on(problem, min(1, hi));

    inst.name = problem.name;
    inst.tags = problem.tags;
    inst.noiseRel = noiseRel;
    inst.seed = seed;
    inst.x0 = 0;
    inst.d = 1;
    inst.f0True = problem.phi(0);
    inst.S0True = problem.dphi(0);
    inst.alphaLimit = alphaLimit;
    inst.trueValue = @(a) true_value(problem, a);

    sF = noiseRel*(inst.phiStar - inst.f0True);
    sG = noiseRel*abs(inst.S0True);
    stream = RandStream('twister', 'Seed', seed);
    R = randn(stream, 2, 1);
    phase = 2*pi*rand(stream, 2, 1);

    inst.K = struct('fun', @(a) noisy_value(problem, a, sF, sG, R, phase), ...
                    'valid', @(a) all(a < problem.pole), ...
                    'counter', EvalCounter());
end

function [f, g] = noisy_value(problem, a, sF, sG, R, phase)
    [f, g] = true_value(problem, a);
    if isfinite(f) && (sF > 0 || sG > 0)
        z = pseudoNormal(a, R, phase);
        f = f + sF*z(1);
        g = g + sG*z(2);
    end
end

function [f, g] = true_value(problem, a)
    if ~(a < problem.pole) || a > problem.nanAbove
        f = NaN;  g = NaN;
        return
    end
    f = problem.phi(a);
    g = problem.dphi(a);
end

function [aBest, fBest] = best_on(problem, hi)
% Största phi på [0, hi]: tätt rutnät (linjärt och logaritmiskt, för de
% branta problemen) och sedan fminbnd runt den bästa rutnätspunkten.
    a = unique([0, linspace(0, hi, 20001), logspace(-13, log10(hi), 20001)]);
    a = a(a <= hi);
    f = problem.phi(a);
    f(~isfinite(f)) = -Inf;
    [fBest, i] = max(f);
    aBest = a(i);
    lo = a(max(i - 1, 1));
    up = a(min(i + 1, numel(a)));
    if up > lo
        [aRef, negF] = fminbnd(@(t) -problem.phi(t), lo, up, optimset('TolX', 1e-14*max(up, 1e-12)));
        if -negF > fBest
            aBest = aRef;
            fBest = -negF;
        end
    end
end
