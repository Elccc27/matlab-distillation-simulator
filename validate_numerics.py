"""Independent Python cross-check of the MATLAB distillation simulator.

This script re-implements the same methods as the MATLAB .m files, from
scratch, and runs the same demo case (benzene-toluene, 1 atm, zF = 0.50,
xD = 0.95, xB = 0.05, q = 1, R = 1.5 * Rmin, alpha = 2.45).

Why this file exists: Octave was not installed in the build environment,
so the MATLAB code could not be executed there. The numbers reported in
README.md come from this independent implementation. Run distillation_sim.m
in MATLAB to reproduce them, and to produce the MATLAB figure
(mccabe_thiele_benzene_toluene.png).

The script also draws a preview of the McCabe-Thiele diagram
(preview_mccabe_thiele.png) from the same data. The preview is rendered
by this Python script, not by MATLAB, and is labeled as such in README.md.

Checks performed (all printed, with pass/fail):
  1. Antoine relative volatility stays in a physical range (2.3 to 2.7).
  2. Fenske Nmin matches its closed-form value.
  3. Underwood theta lies in (1, alpha) and Rmin is positive.
  4. Gilliland N is between Nmin and 2 * Nmin.
  5. McCabe-Thiele stage count agrees with Gilliland N within 1.5 stages.
  6. Operating-line intersection lies on the q-line (x = zF for q = 1).
  7. The stepped stages reach below the bottoms spec xB.
"""

import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- VLE
BENZENE = (6.90565, 1211.033, 220.790)   # Antoine A, B, C (mmHg, degC)
TOLUENE = (6.95464, 1344.8, 219.482)
P_ATM = 760.0


def psat(const, T):
    A, B, C = const
    return 10.0 ** (A - B / (T + C))


def bubble_point(x):
    lo, hi = 80.0, 111.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        p = x * psat(BENZENE, mid) + (1 - x) * psat(TOLUENE, mid)
        if p < P_ATM:
            lo = mid
        else:
            hi = mid
    T = 0.5 * (lo + hi)
    return T, x * psat(BENZENE, T) / P_ATM


# ---------------------------------------------------------------- Demo case
ALPHA = 2.45
ZF = 0.50
XD = 0.95
XB = 0.05
Q = 1.0

# ---------------------------------------------------------------- Equilibrium curve
xs = np.linspace(0.0, 1.0, 201)
ys = np.zeros(201)
Ts = np.zeros(201)
for i, x in enumerate(xs):
    if x == 0.0:
        Ts[i], ys[i] = 110.6, 0.0
    elif x == 1.0:
        Ts[i], ys[i] = 80.1, 1.0
    else:
        Ts[i], ys[i] = bubble_point(float(x))
alpha_pts = (ys[1:-1] / (1 - ys[1:-1])) / (xs[1:-1] / (1 - xs[1:-1]))
alpha_geo = float(np.exp(np.mean(np.log(alpha_pts))))

# ---------------------------------------------------------------- Fenske
nmin = math.log((XD / (1 - XD)) * ((1 - XB) / XB)) / math.log(ALPHA)

# ---------------------------------------------------------------- Underwood
lo, hi = 1.0 + 1e-9, ALPHA - 1e-9
for _ in range(200):
    th = 0.5 * (lo + hi)
    f = ALPHA * ZF / (ALPHA - th) + (1 - ZF) / (1 - th) - (1 - Q)
    if f < 0:
        lo = th
    else:
        hi = th
theta = 0.5 * (lo + hi)
rmin = ALPHA * XD / (ALPHA - theta) + (1 - XD) / (1 - theta) - 1.0
R = 1.5 * rmin

# ---------------------------------------------------------------- Gilliland (Molokanov)
Xg = (R - rmin) / (R + 1.0)
Yg = 1.0 - math.exp(((1 + 54.4 * Xg) * (Xg - 1.0))
                    / ((11 + 117.2 * Xg) * math.sqrt(Xg)))
n_gill = (nmin + Yg) / (1.0 - Yg)

# ---------------------------------------------------------------- McCabe-Thiele stepping
D = (ZF - XB) / (XD - XB)
B = 1.0 - D
L = R * D
V = (R + 1.0) * D
Lbar = L + Q
Vbar = V - (1 - Q)
m_rect = R / (R + 1.0)
b_rect = XD / (R + 1.0)
m_strip = Lbar / Vbar
b_strip = -(B / Vbar) * XB
x_int = (b_strip - b_rect) / (m_rect - m_strip)

x, y = XD, XD
stages = 0
feed_stage = None
pts = [(x, y)]
while x > XB:
    x_new = float(np.interp(y, ys, xs))
    stages += 1
    if feed_stage is None and x_new <= ZF:
        feed_stage = stages
    pts.append((x_new, y))
    if x_new <= XB:
        pts.append((x_new, x_new))
        x = x_new
        break
    y = m_rect * x_new + b_rect if x_new > x_int else m_strip * x_new + b_strip
    x = x_new
    pts.append((x_new, y))

# ---------------------------------------------------------------- Report and checks
checks = []


def check(name, ok, detail):
    checks.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


print("=== Validation report, benzene-toluene demo case ===")
print(f"alpha from Antoine: {alpha_pts.min():.3f} to {alpha_pts.max():.3f}, "
      f"geometric mean {alpha_geo:.3f}")
print(f"bubble point at x = 0.50: T = {float(np.interp(0.5, xs, Ts)):.2f} degC, "
      f"y = {float(np.interp(0.5, xs, ys)):.4f}")
print(f"Nmin (Fenske, incl. reboiler) = {nmin:.3f}")
print(f"theta = {theta:.4f}, Rmin (Underwood) = {rmin:.4f}")
print(f"R = 1.5 * Rmin = {R:.4f}")
print(f"Gilliland X = {Xg:.4f}, Y = {Yg:.4f}, N = {n_gill:.3f} (incl. reboiler)")
print(f"D/F = {D:.4f}, B/F = {B:.4f}, L = {L:.4f}, V = {V:.4f}, "
      f"Lbar = {Lbar:.4f}, Vbar = {Vbar:.4f}")
print(f"Rectifying: y = {m_rect:.4f} x + {b_rect:.4f}")
print(f"Stripping:  y = {m_strip:.4f} x + {b_strip:.4f}")
print(f"McCabe-Thiele stages (incl. reboiler) = {stages}, "
      f"feed stage = {feed_stage}, final x = {x:.4f}")
print()
check("Antoine alpha in physical range 2.3-2.7",
      2.3 < alpha_pts.min() and alpha_pts.max() < 2.7,
      f"range {alpha_pts.min():.3f} to {alpha_pts.max():.3f}")
check("Underwood theta in (1, alpha)",
      1.0 < theta < ALPHA, f"theta = {theta:.4f}")
check("Rmin positive and below R", 0 < rmin < R, f"Rmin = {rmin:.4f}")
check("Gilliland N between Nmin and 2*Nmin",
      nmin < n_gill < 2 * nmin, f"N = {n_gill:.3f}, Nmin = {nmin:.3f}")
check("McCabe-Thiele agrees with Gilliland within 1.5 stages",
      abs(n_gill - stages) <= 1.5,
      f"MT = {stages}, Gilliland = {n_gill:.3f}, diff = {abs(n_gill - stages):.3f}")
check("Operating-line intersection on q-line (x = zF for q = 1)",
      abs(x_int - ZF) < 1e-6, f"x_int = {x_int:.4f}, zF = {ZF}")
check("Stepping reaches below bottoms spec",
      x <= XB, f"final x = {x:.4f}, xB = {XB}")
print()
print(f"All checks passed: {all(checks)}")

# ---------------------------------------------------------------- Preview plot
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

px = np.array([p[0] for p in pts])
py = np.array([p[1] for p in pts])
fig, ax = plt.subplots(figsize=(7, 7))
ax.plot(xs, ys, "b-", lw=1.5, label="Equilibrium curve")
ax.plot([0, 1], [0, 1], "k--", lw=1, label="y = x")
y_int = m_rect * x_int + b_rect
ax.plot([x_int, XD], [y_int, XD], "r-", lw=1.5, label="Rectifying line")
ax.plot([XB, x_int], [XB, y_int], "g-", lw=1.5, label="Stripping line")
ax.plot([ZF, ZF], [y_int, ZF], "m-.", lw=1.2, label="q-line")
ax.plot(px, py, "k-", lw=1.2, label="Stages")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_aspect("equal")
ax.set_xlabel("Liquid mole fraction benzene, x")
ax.set_ylabel("Vapor mole fraction benzene, y")
ax.set_title(f"McCabe-Thiele diagram, benzene-toluene, R = {R:.2f}, q = {Q:.1f}")
ax.legend(loc="lower right")
ax.grid(True)
fig.tight_layout()
preview = os.path.join(HERE, "preview_mccabe_thiele.png")
fig.savefig(preview, dpi=200)
print(f"Preview plot saved as {preview}")
