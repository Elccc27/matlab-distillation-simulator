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
