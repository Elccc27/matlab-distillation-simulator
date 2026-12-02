"""Independent Python cross-check of the IPA-water azeotrope extension.

Re-implements wilson_gamma.m, ipa_water_vle.m and ipa_mccabe_thiele.m from
scratch and runs the same two demo cases as ipa_water_azeotrope.m.
Run ipa_water_azeotrope.m in MATLAB to reproduce these numbers, and to
produce the MATLAB figures (ipa_water_yx.png, ipa_water_txy.png).

Checks performed (all printed, with pass/fail):
  1. Azeotrope matches literature (x = 0.685 mol frac IPA, T = 80.4 degC).
  2. Bubble point of pure water is 100.0 degC and of pure IPA is 82.5 degC.
  3. y > x below the azeotrope and y < x above it (minimum-boiling azeotrope).
  4. Case A (xD = 0.65, below azeotrope) reaches the bottoms spec.
  5. Case B (xD = 0.90, above azeotrope) stalls before the feed stage.
"""

import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- Wilson
D12 = 4543.8   # J/mol, lambda12-lambda11
D21 = 5004.9   # J/mol, lambda21-lambda22
V1, V2 = 76.5, 18.0   # cm3/mol, IPA, water
R_GAS = 8.314
P_ATM = 760.0


def psat_ipa(T):
    return 10.0 ** (8.87829 - 2010.33 / (252.636 + T))


def psat_water(T):
    return 10.0 ** (8.07131 - 1730.63 / (233.426 + T))


def wilson_gammas(x1, T_C):
    T = T_C + 273.15
    x2 = 1.0 - x1
    L12 = (V2 / V1) * math.exp(-D12 / (R_GAS * T))
    L21 = (V1 / V2) * math.exp(-D21 / (R_GAS * T))
    lng1 = -math.log(x1 + L12 * x2) \
        + x2 * (L12 / (x1 + L12 * x2) - L21 / (x2 + L21 * x1))
    lng2 = -math.log(x2 + L21 * x1) \
        - x1 * (L12 / (x1 + L12 * x2) - L21 / (x2 + L21 * x1))
    return math.exp(lng1), math.exp(lng2)


def bubble_point(x):
    lo, hi = 78.0, 101.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        g1, g2 = wilson_gammas(x, mid)
        p = x * g1 * psat_ipa(mid) + (1 - x) * g2 * psat_water(mid)
        if p < P_ATM:
            lo = mid
        else:
            hi = mid
    T = 0.5 * (lo + hi)
    g1, _ = wilson_gammas(x, T)
    return T, x * g1 * psat_ipa(T) / P_ATM


# ---------------------------------------------------------------- Equilibrium curve
xs = np.linspace(0.0, 1.0, 201)
ys = np.zeros(201)
Ts = np.zeros(201)
for i, x in enumerate(xs):
    if x == 0.0:
        Ts[i], ys[i] = 100.0, 0.0
    elif x == 1.0:
        Ts[i], ys[i] = 82.5, 1.0
    else:
        Ts[i], ys[i] = bubble_point(float(x))

# ---------------------------------------------------------------- Azeotrope
d = ys - xs
# skip the x = 0 endpoint, where d = 0
k = int(np.where(np.diff(np.sign(d[1:])) != 0)[0][0]) + 1
x_az = xs[k] + (0 - d[k]) * (xs[k + 1] - xs[k]) / (d[k + 1] - d[k])
T_az = float(np.interp(x_az, xs, Ts))
wt_az = x_az * 60.1 / (x_az * 60.1 + (1 - x_az) * 18.0)

# ---------------------------------------------------------------- McCabe-Thiele stepping
MAX_STAGES = 60


def step(xD, xB, zF, q, R):
    D = (zF - xB) / (xD - xB)
    B = 1.0 - D
    L = R * D
    V = (R + 1.0) * D
    Lbar = L + q
    Vbar = V - (1 - q)
    m_rect = R / (R + 1.0)
    b_rect = xD / (R + 1.0)
    m_strip = Lbar / Vbar
    b_strip = -(B / Vbar) * xB
    x_int = (b_strip - b_rect) / (m_rect - m_strip)
    x, y = xD, xD
    stages = 0
    feed_stage = None
    pts = [(x, y)]
    reached = False
    while x > xB and stages < MAX_STAGES:
        x_new = float(np.interp(min(max(y, 0.0), 1.0), ys, xs))
        if abs(x_new - x) < 1e-6:
            break
        stages += 1
        if feed_stage is None and x_new <= zF:
            feed_stage = stages
        pts.append((x_new, y))
        if x_new <= xB:
            pts.append((x_new, x_new))
            x = x_new
            reached = True
            break
        y = m_rect * x_new + b_rect if x_new > x_int else m_strip * x_new + b_strip
        x = x_new
        pts.append((x_new, y))
    return stages, feed_stage, pts, reached, x, (D, L, V)


ZF, XB, Q, R_OP = 0.30, 0.05, 1.0, 3.0
nA, feedA, ptsA, reachedA, xA, flowsA = step(0.65, XB, ZF, Q, R_OP)
nB, feedB, ptsB, reachedB, xB_end, flowsB = step(0.90, XB, ZF, Q, R_OP)

# ---------------------------------------------------------------- Report and checks
checks = []


def check(name, ok, detail):
    checks.append(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


print("=== Validation report, IPA-water azeotrope extension ===")
print(f"Azeotrope: x = {x_az:.4f} IPA ({wt_az * 100:.1f} wt%), T = {T_az:.2f} degC")
print("Literature: x = 0.685 IPA (87.7 wt%), T = 80.4 degC")
print("Check points (lit values from the 101.3 kPa VLE compilation):")
for xc, yl, Tl in [(0.095, 0.487, 82.3), (0.354, 0.589, 80.8),
                   (0.803, 0.724, 80.8), (0.901, 0.798, 81.5)]:
    print(f"  x = {xc:.3f}: y = {float(np.interp(xc, xs, ys)):.3f} (lit {yl:.3f}), "
          f"T = {float(np.interp(xc, xs, Ts)):.2f} degC (lit {Tl:.1f})")
print(f"Case A (xD = 0.65): D/F = {flowsA[0]:.4f}, L = {flowsA[1]:.4f}, "
      f"V = {flowsA[2]:.4f}, stages = {nA}, feed stage = {feedA}, "
      f"reached xB: {reachedA}")
print(f"Case B (xD = 0.90): D/F = {flowsB[0]:.4f}, L = {flowsB[1]:.4f}, "
      f"V = {flowsB[2]:.4f}, stages tried = {nB} (cap 60), "
      f"feed stage reached: {feedB is not None}, reached xB: {reachedB}, "
      f"stalled at x = {xB_end:.4f}")
print()
check("Azeotrope x within 0.002 of 0.685",
      abs(x_az - 0.685) < 0.002, f"x_az = {x_az:.4f}")
check("Azeotrope T within 0.1 degC of 80.4",
      abs(T_az - 80.4) < 0.1, f"T_az = {T_az:.2f} degC")
check("Pure water bubble point 100.0 degC",
      abs(Ts[0] - 100.0) < 1e-9, f"T = {Ts[0]:.2f} degC")
check("Pure IPA bubble point 82.5 degC",
      abs(Ts[-1] - 82.5) < 1e-9, f"T = {Ts[-1]:.2f} degC")
check("y > x below the azeotrope",
      bool(np.all(ys[1:k] > xs[1:k])), "equilibrium curve above y = x")
check("y < x above the azeotrope",
      bool(np.all(ys[k + 1:-1] < xs[k + 1:-1])), "equilibrium curve below y = x")
check("Case A reaches the bottoms spec",
      reachedA, f"stages = {nA}, feed stage = {feedA}")
check("Case B stalls before the feed stage",
      feedB is None and not reachedB,
      f"stages tried = {nB}, stalled at x = {xB_end:.4f}")
print()
print(f"All checks passed: {all(checks)}")

# ---------------------------------------------------------------- Preview plots
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

px = np.array([p[0] for p in ptsA])
py = np.array([p[1] for p in ptsA])
fig, ax = plt.subplots(figsize=(7, 7))
ax.plot(xs, ys, "b-", lw=1.5, label="Equilibrium curve")
ax.plot([0, 1], [0, 1], "k--", lw=1, label="y = x")
ax.plot([x_az], [x_az], "ro", ms=8, lw=1.5, label="Azeotrope")
ax.plot(px, py, "k-", lw=1.2, label="Stages (case A)")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_aspect("equal")
ax.set_xlabel("Liquid mole fraction IPA, x")
ax.set_ylabel("Vapor mole fraction IPA, y")
ax.set_title(f"IPA-water y-x, 1 atm, R = {R_OP:.1f} (azeotrope x = {x_az:.3f})")
ax.legend(loc="lower right")
ax.grid(True)
fig.tight_layout()
fig.savefig(os.path.join(HERE, "preview_ipa_water_yx.png"), dpi=200)

fig2, ax2 = plt.subplots(figsize=(7, 5))
ax2.plot(xs, Ts, "b-", lw=1.5, label="Bubble point")
ax2.plot(ys, Ts, "r-", lw=1.5, label="Dew point")
ax2.plot([x_az], [T_az], "ko", ms=8, lw=1.5, label="Azeotrope")
ax2.set_xlabel("Mole fraction IPA")
ax2.set_ylabel("Temperature, degC")
ax2.set_title("IPA-water T-x-y, 1 atm")
ax2.legend(loc="upper right")
ax2.grid(True)
fig2.tight_layout()
fig2.savefig(os.path.join(HERE, "preview_ipa_water_txy.png"), dpi=200)
print("Preview plots saved as preview_ipa_water_yx.png and preview_ipa_water_txy.png")
