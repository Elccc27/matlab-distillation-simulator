function [g1, g2] = wilson_gamma(x1, T_C)
% Wilson activity coefficients, IPA(1)-water(2)
d12 = 4543.8;  % J/mol, lambda12-lambda11
d21 = 5004.9;  % J/mol, lambda21-lambda22
V1 = 76.5;     % cm3/mol, IPA
V2 = 18.0;     % cm3/mol, water
R = 8.314;     % J/mol/K

T = T_C + 273.15;
x2 = 1 - x1;
L12 = (V2 / V1) * exp(-d12 / (R * T));
L21 = (V1 / V2) * exp(-d21 / (R * T));
g1 = exp(-log(x1 + L12 * x2) ...
    + x2 * (L12 / (x1 + L12 * x2) - L21 / (x2 + L21 * x1)));
g2 = exp(-log(x2 + L21 * x1) ...
    - x1 * (L12 / (x1 + L12 * x2) - L21 / (x2 + L21 * x1)));
end
