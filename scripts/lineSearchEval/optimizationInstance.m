function inst = optimizationInstance(problem, noiseRel, seed, startPerturbation)
% optimizationInstance - Ett optimeringsproblem med brus och startpunkt.
%
% In:   problem            ett element ur optimizationProblems
%       noiseRel           brus: sF = noiseRel*|F(x0)|, sG = noiseRel*‖g(x0)‖/sqrt(n)
%       seed               frö för brus och startpunkt. 1 = problemets
%                          startpunkt; >1 = störd som numStarts i
%                          kalmanOptimizeMain: x0.*exp(s*randn), projicerad
%                          på de undre gränserna
%       startPerturbation  (valfri) s ovan, standard 0.1 (som config)
% Ut:   inst  name, noiseRel, seed, K (fun, valid, counter), x0, xLbd,
%             trueFun ([F, G] utan brus)

    if nargin < 4 || isempty(startPerturbation)
        startPerturbation = 0.1;
    end
    stream = RandStream('twister', 'Seed', 1000 + seed);
    x0 = problem.x0;
    if seed > 1
        z = randn(stream, size(x0));
        s = startPerturbation;
        for attempt = 1:20
            x0 = max(problem.x0.*exp(s*z), problem.xLbd);
            x0(problem.varIdx) = max(x0(problem.varIdx), 1e-12);
            if isfinite(problem.fun(x0)), break; end
            s = s/2;
        end
    end
    [f0, g0] = problem.fun(x0);
    sF = noiseRel*abs(f0);
    sG = noiseRel*norm(g0)/sqrt(numel(x0));
    n = numel(x0);
    R = randn(stream, n + 1, n)./max(abs(x0'), 1e-3);   % känslig i alla parametrar
    phase = 2*pi*rand(stream, n + 1, 1);

    inst.name = problem.name;
    inst.noiseRel = noiseRel;
    inst.seed = seed;
    inst.x0 = x0;
    inst.xLbd = problem.xLbd;
    inst.trueFun = problem.fun;
    inst.K = struct('fun', @(x) noisy(problem.fun, x, sF, sG, R, phase), ...
                    'valid', problem.valid, 'counter', EvalCounter());
end

function [f, g] = noisy(fun, x, sF, sG, R, phase)
    [f, g] = fun(x);
    if isfinite(f) && (sF > 0 || sG > 0)
        z = pseudoNormal(x, R, phase);
        f = f + sF*z(1);
        g = g + sG*z(2:end);
    end
end
