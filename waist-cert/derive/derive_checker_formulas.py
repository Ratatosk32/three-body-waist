import json
import math
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "verify"))
import waist_check as cs

x, y, a, b = sp.symbols("x y a b", real=True)
F, F1, F2 = sp.symbols("F F1 F2", positive=True)
s = x**2 + y**2
phix = (F1 + 2 * x * F2) / (2 * F) - x / s
phiy_over_y = F2 / F - 1 / s
N = 2 + phix * (2 * x - a - b) - phiy_over_y * ((x - a) * (x - b) - y**2)
claimed = 1 + a * b / s + ((2 * x - a - b) * F1 + 2 * F2 * (s - a * b)) / (2 * F)
d1 = sp.simplify(N - claimed)
print("1. N for phi = (1/2) log 2F(xi, s) - (1/2) log s (F1 = dF/dxi at fixed s, F2 = dF/ds) minus the checker's "
      "1 + ab/s + B:", d1)

X, S = sp.symbols("X S", real=True)
beta0 = sp.symbols("beta0", positive=True)
cps = sp.symbols("cp1 cp2", positive=True)
aps = sp.symbols("ap1 ap2", positive=True)
b1s = sp.symbols("b11 b12", real=True)
b2s = sp.symbols("b21 b22", real=True)
Ds = [ap + (2 * X * b1 + (1 - S) * b2) / (1 + S) for ap, b1, b2 in zip(aps, b1s, b2s)]
V = sum(cp / D for cp, D in zip(cps, Ds))
Fe = beta0 / (1 + S) + V * S / (1 + S)**2
iq = 1 / (1 + S)
Vx = sum(-(cp * 2 * b1 * iq / D**2) for cp, b1, D in zip(cps, b1s, Ds))
Vs = sum(cp * (2 * X * b1 + 2 * b2) * iq**2 / D**2 for cp, b1, b2, D in zip(cps, b1s, b2s, Ds))
Fx_code = Vx * S * iq**2
Fs_code = -(beta0 * iq**2) + Vs * S * iq**2 + V * (1 - S) * iq**3
d2 = sp.simplify(sp.diff(Fe, X) - Fx_code)
d3 = sp.simplify(sp.diff(Fe, S) - Fs_code)
print("2. checker's F_xi|s and F_s against sympy differentiation of F = beta0/(1+s) + V s/(1+s)^2:", d2, d3)

sys.path.insert(0, r"D:\nature-math\waist-stutter\float")
import importlib.util
spec = importlib.util.spec_from_file_location("vcmod", r"D:\nature-math\three-body-waist\verify\verify_converse.py")
vc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(vc)
rng = np.random.default_rng(7)
worst = 0.0
for m in ((1.0, 1.0, 2.0), (1.0, 1.0, 0.5), (1.0, 0.2, 0.19)):
    co = cs.coeffs(m)
    fr = cs.frames(co)
    cols = vc.collisions(m)
    data = json.load(open(os.path.join(os.path.dirname(HERE), "certificates", "stutter_1_1_2.json")))
    for arc in data["arcs"]:
        for k in range(3):
            aa, bb, sigma, cen = cs.arc_in_chart(arc, k, fr)
            af, bf = float(aa.lo), float(bb.lo)
            c = np.array([float(fr[k][0][0].lo), float(fr[k][0][1].lo), 0.0])
            e1 = np.array([float(fr[k][1][0].lo), float(fr[k][1][1].lo), 0.0])
            ch = vc.Chart(c, e1)
            betas, czs = [], []
            for (cc, ak, _), cv in zip(vc.coeffs(m), cols):
                cz = float(ch.to_z(cv.reshape(3, 1))[0, 0])
                betas.append(cc * (1 + cz * cz) / (2 * ak))
                czs.append(cz)
            for _ in range(20):
                xi, eta = rng.uniform(-1.5, 1.5), rng.uniform(0.01, 1.5)
                if min(math.hypot(xi - cz, eta) for cz in czs) < 0.05:
                    continue
                ss = xi * xi + eta * eta
                Dl = [(xi - cz) ** 2 + eta * eta for cz in czs]
                Sig = sum(be / D for be, D in zip(betas, Dl))
                Ncl = (1 + af * bf) / (1 + ss) + sum(be * (cz - af) * (cz - bf) / D ** 2 for be, cz, D in zip(betas, czs, Dl)) / Sig
                pred = sigma * (Ncl if cen else ss * Ncl)
                Q = cs.Q_box(co, fr, k, cs.Iv(np.array([xi])), cs.Iv(np.array([eta])), aa, bb, sigma, cen)
                worst = max(worst, abs(0.5 * (float(Q.lo[0]) + float(Q.hi[0])) - pred) / max(abs(pred), 1e-3))
print(f"3. checker's Q (first principles: U from the paper's affine r_ij^2) vs the closed form N of section 2 with "
      f"beta_k from verify_converse.py's coefficients and chart, 3 triples x 3 arcs x 3 charts x 20 points: max rel diff "
      f"{worst:.2e}")
print("ALL ZERO" if d1 == 0 and d2 == 0 and d3 == 0 and worst < 1e-9 else "SOME NONZERO")
