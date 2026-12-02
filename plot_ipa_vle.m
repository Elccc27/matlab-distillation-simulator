function plot_ipa_vle(x_eq, y_eq, T_eq, x_az, T_az, pts, op, xD, zF, R)
% y-x diagram with the McCabe-Thiele steps, and the T-x-y diagram
fig = figure;
hold on;
plot(x_eq, y_eq, 'b-', 'LineWidth', 1.5);
plot([0 1], [0 1], 'k--', 'LineWidth', 1);
plot(x_az, x_az, 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
plot(pts(:, 1), pts(:, 2), 'k-', 'LineWidth', 1.2);
xlabel('Liquid mole fraction IPA, x');
ylabel('Vapor mole fraction IPA, y');
title(sprintf('IPA-water y-x, 1 atm, R = %.1f (azeotrope x = %.3f)', R, x_az));
legend('Equilibrium curve', 'y = x', 'Azeotrope', 'Stages', 'Location', 'southeast');
axis([0 1 0 1]);
axis square;
grid on;
hold off;
print(fig, '-dpng', '-r200', 'ipa_water_yx.png');

fig2 = figure;
hold on;
plot(x_eq, T_eq, 'b-', 'LineWidth', 1.5);
plot(y_eq, T_eq, 'r-', 'LineWidth', 1.5);
plot(x_az, T_az, 'ko', 'MarkerSize', 8, 'LineWidth', 1.5);
xlabel('Mole fraction IPA');
ylabel('Temperature, degC');
title('IPA-water T-x-y, 1 atm (blue: bubble point, red: dew point)');
legend('Bubble point', 'Dew point', 'Azeotrope', 'Location', 'northeast');
grid on;
hold off;
print(fig2, '-dpng', '-r200', 'ipa_water_txy.png');
end
