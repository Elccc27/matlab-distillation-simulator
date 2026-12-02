clear; clc;

[x_eq, y_eq, T_eq] = ipa_water_vle(201);

d = y_eq - x_eq;
k = find(diff(sign(d(2:end))) ~= 0, 1) + 1;  % skip the x = 0 endpoint, where d = 0
x_az = x_eq(k) + (0 - d(k)) * (x_eq(k + 1) - x_eq(k)) / (d(k + 1) - d(k));
T_az = interp1(x_eq, T_eq, x_az);
wt_az = x_az * 60.1 / (x_az * 60.1 + (1 - x_az) * 18.0);

fprintf('=== IPA-water azeotrope, 1 atm (Wilson + Antoine) ===\n');
fprintf('Azeotrope: x = %.4f IPA (%.1f wt%%), T = %.2f degC\n', x_az, wt_az * 100, T_az);
fprintf('Literature: x = 0.685 IPA (87.7 wt%%), T = 80.4 degC\n\n');

fprintf('=== Check against published VLE points, 101.3 kPa ===\n');
x_chk = [0.095, 0.354, 0.803, 0.901];
y_lit = [0.487, 0.589, 0.724, 0.798];
T_lit = [82.3, 80.8, 80.8, 81.5];
for i = 1:length(x_chk)
    fprintf('x = %.3f: y = %.3f (lit %.3f), T = %.2f degC (lit %.1f)\n', ...
        x_chk(i), interp1(x_eq, y_eq, x_chk(i)), y_lit(i), ...
        interp1(x_eq, T_eq, x_chk(i)), T_lit(i));
end
fprintf('\n');

% Fenske and Underwood need a constant relative volatility, so they do
% not apply here. R is set directly as the operating reflux.
zF = 0.30;
xB = 0.05;
q = 1.0;
R = 3.0;

[nA, feedA, ptsA, opA, reachedA] = ipa_mccabe_thiele(x_eq, y_eq, 0.65, xB, zF, q, R);
fprintf('=== Case A: distillate below the azeotrope, xD = 0.65 ===\n');
fprintf('D/F = %.4f, L = %.4f, V = %.4f (basis F = 1)\n', opA.D, opA.L, opA.V);
fprintf('Stages (incl. reboiler) = %d, feed stage = %d, reached xB: %d\n\n', ...
    nA, feedA, reachedA);

[nB, feedB, ptsB, opB, reachedB] = ipa_mccabe_thiele(x_eq, y_eq, 0.90, xB, zF, q, R);
fprintf('=== Case B: distillate above the azeotrope, xD = 0.90 ===\n');
fprintf('D/F = %.4f, L = %.4f, V = %.4f (basis F = 1)\n', opB.D, opB.L, opB.V);
fprintf('Stages tried = %d (cap 60), feed stage reached: %d, reached xB: %d\n', ...
    nB, ~isnan(feedB), reachedB);
fprintf('Profile stalls at x = %.4f, above the azeotrope. One column\n', ptsB(end, 1));
fprintf('cannot cross the azeotrope, which is why the capstone used\n');
fprintf('two-column pressure-swing distillation.\n');

plot_ipa_vle(x_eq, y_eq, T_eq, x_az, T_az, ptsA, opA, 0.65, zF, R);
fprintf('\nFigures saved as ipa_water_yx.png and ipa_water_txy.png\n');
