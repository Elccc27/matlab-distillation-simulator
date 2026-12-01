function [Rmin, theta] = underwood_min_reflux(zF, q, alpha, xD)

lo = 1 + 1e-9;
hi = alpha - 1e-9;
for k = 1:200
    theta = 0.5 * (lo + hi);
    f = alpha * zF / (alpha - theta) + (1 - zF) / (1 - theta) - (1 - q);
    if f < 0
        lo = theta;
    else
        hi = theta;
    end
end
theta = 0.5 * (lo + hi);

Rmin = alpha * xD / (alpha - theta) + (1 - xD) / (1 - theta) - 1;
end
