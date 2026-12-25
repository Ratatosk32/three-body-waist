import json
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, "D:/nature-math/waist-cert/verify")
from waist_check import Iv, T_and_tu, coeffs, frames

tau = json.load(open("D:/nature-math/waist-cert/certificates/barrier_1_1_2.json", encoding="utf-8"))
tau["monomials"] = [tuple(v) for v in tau["monomials"]]
m1, m2, m3 = [sp.Rational(v).limit_denominator(1000) for v in tau["masses"]]
M12, M = m1 + m2, m1 + m2 + m3
mu12, mu3 = m1 * m2 / M12, m3 * M12 / M
A, B1, B2 = 1 / sp.sqrt(mu3), m2 / (M12 * sp.sqrt(mu12)), -m1 / (M12 * sp.sqrt(mu12))
u, chi = sp.symbols("u chi", real=True)
x, y = sp.exp(-u) * sp.cos(chi), sp.exp(-u) * sp.sin(chi)
r2 = sp.exp(-2 * u)
w0, w1 = (r2 - 1) / (1 + r2), -2 * x / (1 + r2)
U = m1 * m2 / ((1 + w0) / (2 * mu12))
for c, B in ((m1 * m3, B1), (m2 * m3, B2)):
    U += c / ((A ** 2 + B ** 2) / 2 + (B ** 2 - A ** 2) / 2 * w0 + A * B * w1)
P = sum(sp.Float(cf, 30) * x ** i * y ** j for cf, (i, j) in zip(tau["coef"], tau["monomials"]))
tauc = u + r2 * P
psi = sp.log(2 * r2 * U / (1 + r2) ** 2) / 2
tu_, tc_ = sp.diff(tauc, u), sp.diff(tauc, chi)
S = (sp.diff(tauc, u, 2) * tc_ ** 2 - 2 * sp.diff(tauc, u, chi) * tu_ * tc_ + sp.diff(tauc, chi, 2) * tu_ ** 2
     + (tu_ ** 2 + tc_ ** 2) * (sp.diff(psi, u) * tu_ + sp.diff(psi, chi) * tc_))
co = coeffs(tuple(tau["masses"]))
fr = frames(co)
rng = np.random.default_rng(5)
worst = 0.0
for _ in range(12):
    rr, th = rng.uniform(0.05, 1.14), rng.uniform(0, 2 * np.pi)
    X, Y = rr * np.cos(th), rr * np.sin(th)
    T, tu, _ = T_and_tu(co, fr, tau, np.array([X]), np.array([X]), np.array([Y]), np.array([Y]))
    ref = float(sp.N((S / r2).subs({u: -sp.log(sp.Float(rr, 30)), chi: sp.Float(th, 30)}), 25))
    inside = T.lo[0] - 1e-12 * abs(ref) <= ref <= T.hi[0] + 1e-12 * abs(ref)
    worst = max(worst, abs(ref - 0.5 * (T.lo[0] + T.hi[0])) / abs(ref))
    print(f"r {rr:.4f} angle {th:.4f}: sympy S_cyl / r^2 = {ref:+.12e}, checker T in [{T.lo[0]:+.12e}, {T.hi[0]:+.12e}]"
          f" {'contains' if inside else 'MISSES'}")
print(f"max relative difference {worst:.2e}")
