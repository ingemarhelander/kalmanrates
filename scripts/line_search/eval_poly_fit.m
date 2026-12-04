function [p, dp] = eval_poly_fit(fit, t)
% Värde och derivata m.a.p. t för en anpassning, med eller utan pol.
    t = t(:);
    q = numel(fit.y) - 1;
    c = [];
    if isfield(fit, 'pole'), c = fit.pole; end
    if isempty(c)
        s = t;  ds = ones(size(t));
    else
        t  = min(t, c*(1 - 1e-12));      % undvik komplexa värden vid/över polen
        s  = -log(1 - t/c);
        ds = 1 ./ (c - t);
    end
    Phi  = bsxfun(@power, s, 0:q);
    dPhi = [zeros(size(s)), bsxfun(@times, bsxfun(@power, s, 0:max(q-1,0)), 1:q)];
    p  = Phi * fit.y;
    dp = (dPhi * fit.y) .* ds;
end