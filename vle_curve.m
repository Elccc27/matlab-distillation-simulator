function [x_eq, y_eq, T_eq, alpha_geo] = vle_curve(npts)

if nargin < 1
    npts = 201;
end

P_atm = 760.0;
x_eq = linspace(0, 1, npts);
y_eq = zeros(1, npts);
T_eq = zeros(1, npts);

for i = 1:npts
    x = x_eq(i);
    if x == 0
        T_eq(i) = 110.6;  % toluene normal boiling point
        y_eq(i) = 0;
    elseif x == 1
        T_eq(i) = 80.1;   % benzene normal boiling point
        y_eq(i) = 1;
    else
        lo = 80.0;
        hi = 111.0;
        for k = 1:100
            mid = 0.5 * (lo + hi);
            P = x * antoine_psat('benzene', mid) ...
                + (1 - x) * antoine_psat('toluene', mid);
            if P < P_atm
                lo = mid;
            else
                hi = mid;
            end
        end
        T = 0.5 * (lo + hi);
        T_eq(i) = T;
        y_eq(i) = x * antoine_psat('benzene', T) / P_atm;
    end
end

alpha_pts = zeros(1, npts - 2);
for i = 2:(npts - 1)
    alpha_pts(i - 1) = (y_eq(i) / (1 - y_eq(i))) / (x_eq(i) / (1 - x_eq(i)));
end
alpha_geo = exp(mean(log(alpha_pts)));
end
