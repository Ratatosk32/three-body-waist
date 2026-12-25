import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "verify"))
from waist_check import T_and_tu, coeffs, frames, load, piece_tau_mv

tau = load(sys.argv[1])
co = coeffs(tuple(tau["masses"]))
fr = frames(co)
rng = np.random.default_rng(11)
bad = 0
ratios = []
for pc in tau["pieces"]:
    for side in (0.05, 0.01, 0.002):
        n = 300
        X0 = rng.uniform(-1.0, 1.5, n); Y0 = rng.uniform(-1.5, 1.5, n)
        T, tu, _ = T_and_tu(co, fr, pc, X0, X0 + side, Y0, Y0 + side)
        tv = piece_tau_mv(pc, X0, X0 + side, Y0, Y0 + side)
        lo = np.full(n, np.inf); hi = np.full(n, -np.inf)
        for _ in range(60):
            px = X0 + side * rng.uniform(0, 1, n); py = Y0 + side * rng.uniform(0, 1, n)
            Tp, tup, _ = T_and_tu(co, fr, pc, px, px, py, py)
            tp = piece_tau_mv(pc, px, px, py, py)
            bad += int(np.sum(~((Tp.lo >= T.lo) & (Tp.hi <= T.hi) & (tup.lo >= tu.lo) & (tup.hi <= tu.hi) & (tp.lo >= tv.lo) & (tp.hi <= tv.hi))))
            lo = np.minimum(lo, Tp.lo); hi = np.maximum(hi, Tp.hi)
        ratios.append((side, float(np.median((T.hi - T.lo) / (hi - lo)))))
print(f"sample points whose point enclosure of T, d_u tau or tau is not inside the box enclosure: {bad} (must be 0)")
print(f"median (box enclosure width) / (sampled range of T) by box side: {ratios}")
