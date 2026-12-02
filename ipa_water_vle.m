function [x_eq, y_eq, T_eq] = ipa_water_vle(npts)
% Bubble-point T-x-y curve, IPA-water at 1 atm, Wilson + Antoine
if nargin < 1
    npts = 201;
end

P_atm = 760.0;  % mmHg
x_eq = linspace(0, 1, npts);
y_eq = zeros(1, npts);
T_eq = zeros(1, npts);

for i = 1:npts
    x = x_eq(i);
    if x == 0
        T_eq(i) = 100.0;  % water normal boiling point
        y_eq(i) = 0;
    elseif x == 1
        T_eq(i) = 82.5;   % IPA normal boiling point
        y_eq(i) = 1;
    else
        lo = 78.0;
        hi = 101.0;
        for k = 1:100
            mid = 0.5 * (lo + hi);
            [g1, g2] = wilson_gamma(x, mid);
            P = x * g1 * antoine_ipa(mid) + (1 - x) * g2 * antoine_water(mid);
            if P < P_atm
                lo = mid;
            else
                hi = mid;
            end
        end
        T = 0.5 * (lo + hi);
        T_eq(i) = T;
        [g1, ~] = wilson_gamma(x, T);
        y_eq(i) = x * g1 * antoine_ipa(T) / P_atm;
    end
end
end

function P = antoine_ipa(T)
A = 8.87829; B = 2010.33; C = 252.636;  % mmHg, degC
P = 10^(A - B / (T + C));
end

function P = antoine_water(T)
A = 8.07131; B = 1730.63; C = 233.426;  % mmHg, degC
P = 10^(A - B / (T + C));
end
