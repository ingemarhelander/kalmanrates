% poly_value.m
function p = poly_value(fit, t)
    p = eval_poly_fit(fit, t);
    p = reshape(p, size(t));
end