function d2p = poly_curvature(fit, alpha)
% poly_curvature - Polynomets andraderivata p''(alpha).
%
% Samma format på fit.y som i poly_value. Utdata har samma form som alpha.

    q = numel(fit.y) - 1;

    if isfield(fit, 'pole') && ~isempty(fit.pole)
        c = fit.pole;
        % Match eval_poly_fit's domain guard and coefficient coordinates.
        t = min(alpha(:), c*(1 - 1e-12));
        s = -log(1 - t/c);
        dp = zeros(size(s));
        ddp = zeros(size(s));
        if q >= 1
            dy = (1:q)'.*fit.y(2:end);
            dp = s.^(0:q - 1)*dy;
        end
        if q >= 2
            ddy = ((2:q).*(1:q - 1))'.*fit.y(3:end);
            ddp = s.^(0:q - 2)*ddy;
        end
        % f(t)=P(s(t)), s' = 1/(c-t), s'' = 1/(c-t)^2.
        d2p = reshape((ddp + dp)./(c - t).^2, size(alpha));
        return
    end

    if q < 2
        d2p = zeros(size(alpha));    % högst linjärt polynom
        return
    end
    ddy = ((2:q).*(1:q - 1))'.*fit.y(3:end);     % koefficienterna för p''
    d2p = reshape(alpha(:).^(0:q - 2)*ddy, size(alpha));
end
