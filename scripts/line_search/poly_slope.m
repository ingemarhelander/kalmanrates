% poly_slope.m
function dp = poly_slope(fit, t)
    [~, dp] = eval_poly_fit(fit, t);
    dp = reshape(dp, size(t));
end