import json
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "verify"))
from waist_check import Iv, T_and_tu, coeffs, frames, load, piece_tau_mv

tau = load(sys.argv[1])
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
psi = sp.log(2 * r2 * U / (1 + r2) ** 2) / 2
co = coeffs(tuple(tau["masses"]))
fr = frames(co)
rng = np.random.default_rng(5)
worst = 0.0
allin = True
for ip, pc in enumerate(tau["pieces"]):
    P = 0
    for cf, mm in zip(pc["coef"], pc["monomials"]):
        t = sp.Rational(cf) * x ** mm[0] * y ** mm[1]
        if len(mm) == 3:
            t = t / ((x - sp.Rational(pc["pole"])) ** 2 + y ** 2) ** mm[2]
        P += t
    tauc = u + sp.Rational(pc["shift"]) + r2 * P
    tu_, tc_ = sp.diff(tauc, u), sp.diff(tauc, chi)
    S = (sp.diff(tauc, u, 2) * tc_ ** 2 - 2 * sp.diff(tauc, u, chi) * tu_ * tc_ + sp.diff(tauc, chi, 2) * tu_ ** 2
         + (tu_ ** 2 + tc_ ** 2) * (sp.diff(psi, u) * tu_ + sp.diff(psi, chi) * tc_))
    for _ in range(10):
        rr, th = rng.uniform(0.05, 1.3), rng.uniform(0, 2 * np.pi)
        X, Y = rr * np.cos(th), rr * np.sin(th)
        if X < -1.0:
            X = -X
        sub = {u: -sp.log(sp.sqrt(sp.Rational(X) ** 2 + sp.Rational(Y) ** 2)), chi: sp.atan2(sp.Rational(Y), sp.Rational(X))}
        T, tu, _ = T_and_tu(co, fr, pc, np.array([X]), np.array([X]), np.array([Y]), np.array([Y]))
        ref = float(sp.N((S / r2).subs(sub), 30))
        reft = float(sp.N(tauc.subs(sub), 30))
        refu = float(sp.N(tu_.subs(sub), 30))
        tv = piece_tau_mv(pc, np.array([X]), np.array([X]), np.array([Y]), np.array([Y]))
        inside = (T.lo[0] - 1e-11 * abs(ref) <= ref <= T.hi[0] + 1e-11 * abs(ref)) and tv.lo[0] - 1e-12 <= reft <= tv.hi[0] + 1e-12 \
            and tu.lo[0] - 1e-11 <= refu <= tu.hi[0] + 1e-11
        allin &= bool(inside)
        worst = max(worst, abs(ref - 0.5 * (T.lo[0] + T.hi[0])) / abs(ref))
        print(f"piece {ip} ({X:+.4f}, {Y:+.4f}): sympy S_cyl / r^2 = {ref:+.12e}, checker T in [{T.lo[0]:+.12e}, {T.hi[0]:+.12e}]; "
              f"tau {reft:+.10f} in [{tv.lo[0]:+.10f}, {tv.hi[0]:+.10f}] {'contains' if inside else 'MISSES'}")
print(f"max relative difference of T {worst:.2e}; all contained: {allin}")
