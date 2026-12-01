clear; clc;

zF    = 0.50;   % feed benzene mole fraction
xD    = 0.95;   % distillate benzene mole fraction
xB    = 0.05;   % bottoms benzene mole fraction
q     = 1.0;    % saturated liquid feed
alpha = 2.45;   % constant relative volatility, benzene-toluene at 1 atm

[x_eq, y_eq, T_eq] = vle_curve(201);

fprintf('Bubble point at x = 0.50: T = %.2f degC, y = %.4f\n\n', ...
    interp1(x_eq, T_eq, 0.5), interp1(x_eq, y_eq, 0.5));

Nmin = fenske_min_stages(xD, xB, alpha);

[Rmin, theta] = underwood_min_reflux(zF, q, alpha, xD);

R = 1.5 * Rmin;
[N_gill, X_gill, Y_gill] = gilliland_stages(Nmin, Rmin, R);

fprintf('=== Shortcut results (Fenske-Underwood-Gilliland) ===\n');
fprintf('Nmin (Fenske, incl. reboiler)      = %.2f stages\n', Nmin);
fprintf('Underwood theta                     = %.4f\n', theta);
fprintf('Rmin (Underwood)                    = %.4f\n', Rmin);
fprintf('R = 1.5 * Rmin                      = %.4f\n', R);
fprintf('Gilliland X = %.4f, Y = %.4f\n', X_gill, Y_gill);
fprintf('N (Gilliland, incl. reboiler)       = %.2f stages\n\n', N_gill);

[n_mt, feed_stage, pts, op] = mccabe_thiele(x_eq, y_eq, xD, xB, zF, q, R);

fprintf('=== McCabe-Thiele stepping ===\n');
fprintf('D/F = %.4f, B/F = %.4f\n', op.D, op.B);
fprintf('L = %.4f, V = %.4f, Lbar = %.4f, Vbar = %.4f (basis F = 1)\n', ...
    op.L, op.V, op.Lbar, op.Vbar);
fprintf('Rectifying line: y = %.4f x + %.4f\n', op.m_rect, op.b_rect);
fprintf('Stripping line:  y = %.4f x + %.4f\n', op.m_strip, op.b_strip);
fprintf('Operating-line intersection at x = %.4f (q-line at x = %.2f)\n', ...
    op.x_int, zF);
fprintf('Stages (McCabe-Thiele, incl. reboiler) = %d\n', n_mt);
fprintf('Feed stage = %d\n', feed_stage);
fprintf('Final liquid composition reached: x = %.4f (target xB = %.2f)\n\n', ...
    pts(end, 1), xB);

fprintf('=== Validation ===\n');
fprintf('McCabe-Thiele stages: %d (incl. reboiler)\n', n_mt);
fprintf('Gilliland stages:     %.2f (incl. reboiler)\n', N_gill);
fprintf('Agreement within %.1f stage(s). The Gilliland correlation is\n', ...
    abs(N_gill - n_mt));
fprintf('empirical, so agreement to about one stage is the expected check.\n');
fprintf('Rounded up, the design needs %d theoretical stages including\n', ...
    ceil(N_gill));
fprintf('the reboiler, i.e. %d trays plus a reboiler.\n\n', ceil(N_gill) - 1);

png_name = 'mccabe_thiele_benzene_toluene.png';
plot_mccabe_thiele(x_eq, y_eq, pts, op, xD, xB, zF, q, R, png_name);
fprintf('McCabe-Thiele diagram saved as %s\n', png_name);

function P = antoine_psat(compound, T)

if strcmpi(compound, 'benzene')
    A = 6.90565; B = 1211.033; C = 220.790;
elseif strcmpi(compound, 'toluene')
    A = 6.95464; B = 1344.8; C = 219.482;
else
    error('antoine_psat: unknown compound "%s". Use benzene or toluene.', compound);
end

P = 10^(A - B / (T + C));
end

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

function Nmin = fenske_min_stages(xD, xB, alpha)

Nmin = log((xD / (1 - xD)) * ((1 - xB) / xB)) / log(alpha);
end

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

function [N, X, Y] = gilliland_stages(Nmin, Rmin, R)

if R <= Rmin
    error('gilliland_stages: R must be greater than Rmin.');
end

X = (R - Rmin) / (R + 1);
Y = 1 - exp(((1 + 54.4 * X) * (X - 1)) / ((11 + 117.2 * X) * sqrt(X)));
N = (Nmin + Y) / (1 - Y);
end

function [n_stages, feed_stage, pts, op] = mccabe_thiele(x_eq, y_eq, xD, xB, zF, q, R)

D = (zF - xB) / (xD - xB);
B = 1 - D;
L = R * D;
V = (R + 1) * D;
Lbar = L + q;
Vbar = V - (1 - q);

op.m_rect = R / (R + 1);
op.b_rect = xD / (R + 1);
op.m_strip = Lbar / Vbar;
op.b_strip = -(B / Vbar) * xB;
op.D = D;
op.B = B;
op.L = L;
op.V = V;
op.Lbar = Lbar;
op.Vbar = Vbar;

op.x_int = (op.b_strip - op.b_rect) / (op.m_rect - op.m_strip);

x_from_y = @(y) interp1(y_eq, x_eq, min(max(y, 0), 1), 'linear');

x = xD;
y = xD;
n_stages = 0;
feed_stage = NaN;
pts = [x, y];

while x > xB
    x_new = x_from_y(y);
    n_stages = n_stages + 1;
    if isnan(feed_stage) && x_new <= zF
        feed_stage = n_stages;
    end
    pts = [pts; x_new, y];
    if x_new <= xB
        pts = [pts; x_new, x_new];
        x = x_new;
        break
    end
    if x_new > op.x_int
        y = op.m_rect * x_new + op.b_rect;
    else
        y = op.m_strip * x_new + op.b_strip;
    end
    x = x_new;
    pts = [pts; x_new, y];
end
end

function fig = plot_mccabe_thiele(x_eq, y_eq, pts, op, xD, xB, zF, q, R, png_name)

if nargin < 10
    png_name = '';
end

fig = figure;
hold on;

plot(x_eq, y_eq, 'b-', 'LineWidth', 1.5);
plot([0 1], [0 1], 'k--', 'LineWidth', 1);

x_int = op.x_int;
y_int = op.m_rect * x_int + op.b_rect;
plot([x_int xD], [y_int xD], 'r-', 'LineWidth', 1.5);          % rectifying
plot([xB x_int], [xB y_int], 'g-', 'LineWidth', 1.5);          % stripping

if abs(q - 1) < 1e-9
    plot([zF zF], [y_int zF], 'm-.', 'LineWidth', 1.2);
else
    x_q = [zF, x_int];
    y_q = (q / (q - 1)) * x_q - zF / (q - 1);
    plot(x_q, y_q, 'm-.', 'LineWidth', 1.2);
end

plot(pts(:, 1), pts(:, 2), 'k-', 'LineWidth', 1.2);

xlabel('Liquid mole fraction benzene, x');
ylabel('Vapor mole fraction benzene, y');
title(sprintf('McCabe-Thiele diagram, benzene-toluene, R = %.2f, q = %.1f', R, q));
legend('Equilibrium curve', 'y = x', 'Rectifying line', ...
    'Stripping line', 'q-line', 'Stages', 'Location', 'southeast');
axis([0 1 0 1]);
axis square;
grid on;
hold off;

if ~isempty(png_name)
    print(fig, '-dpng', '-r200', png_name);
end
end
