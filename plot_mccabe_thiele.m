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
