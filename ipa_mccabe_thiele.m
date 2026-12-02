function [n_stages, feed_stage, pts, op, reached] = ipa_mccabe_thiele(x_eq, y_eq, xD, xB, zF, q, R)
% McCabe-Thiele stepping on a given equilibrium curve, with a stage cap.
% reached = false means the profile stalled before the bottoms spec
% (a pinch), not that the loop ran out of stages by accident.
max_stages = 60;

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
reached = false;

while x > xB && n_stages < max_stages
    x_new = x_from_y(y);
    if abs(x_new - x) < 1e-6
        break;  % pinch, composition stops changing
    end
    n_stages = n_stages + 1;
    if isnan(feed_stage) && x_new <= zF
        feed_stage = n_stages;
    end
    pts = [pts; x_new, y];
    if x_new <= xB
        pts = [pts; x_new, x_new];
        x = x_new;
        reached = true;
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
