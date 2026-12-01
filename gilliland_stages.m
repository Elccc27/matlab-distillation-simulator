function [N, X, Y] = gilliland_stages(Nmin, Rmin, R)

if R <= Rmin
    error('gilliland_stages: R must be greater than Rmin.');
end

X = (R - Rmin) / (R + 1);
Y = 1 - exp(((1 + 54.4 * X) * (X - 1)) / ((11 + 117.2 * X) * sqrt(X)));
N = (Nmin + Y) / (1 - Y);
end
