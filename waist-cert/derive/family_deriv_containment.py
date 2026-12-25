import argparse
import hashlib
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
xi, eta, s = sp.symbols("xi eta s", real=True)


def load_checker(path):
    spec = importlib.util.spec_from_file_location("family_checker_under_test", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def pair_coeffs():
    m1 = m2 = sp.Integer(1)
    m3 = s
    M12 = m1 + m2
    M = M12 + m3
    mu12 = m1 * m2 / M12
    mu3 = m3 * M12 / M
    A = 1 / sp.sqrt(mu3)
    s12 = sp.sqrt(mu12)
    out = [(m1 * m2, 1 / (2 * mu12), (1 / (2 * mu12), sp.Integer(0)))]
    for c, B in ((m1 * m3, m2 / (M12 * s12)), (m2 * m3, -(m1 / (M12 * s12)))):
        out.append((c, (A ** 2 + B ** 2) / 2, ((B ** 2 - A ** 2) / 2, A * B)))
    return out


def V_expr():
    r2 = xi ** 2 + eta ** 2
    w0, w1 = -(1 - r2) / (1 + r2), -2 * xi / (1 + r2)
    return sum(c / (w0 * b[0] + w1 * b[1] + a) for c, a, b in pair_coeffs()[1:])


def T_expr(tau):
    co = pair_coeffs()
    c12, a12 = co[0][0], co[0][1]
    V = V_expr()
    Vx, Vy = sp.diff(V, xi), sp.diff(V, eta)
    P = sum(sp.Rational(Fraction(c)) * xi ** i * eta ** j for c, (i, j) in zip(tau["coef"], tau["monomials"]))
    x, y = xi, eta
    px, py = sp.diff(P, xi), sp.diff(P, eta)
    pxx, pxy, pyy = sp.diff(P, xi, 2), sp.diff(P, xi, eta), sp.diff(P, eta, 2)
    r2 = x ** 2 + y ** 2
    q = r2 + 1
    F = c12 / (2 * a12) / q + V * r2 / q ** 2
    Psi = (x * Vx + y * Vy + 2 * V * (1 - r2) / q - c12 / a12) / q ** 2
    Psic = (x * Vy - y * Vx) / q ** 2
    pu = -Psi / (2 * F)
    pc = Psic / (2 * F)
    EP = x * px + y * py
    AP = x * py - y * px
    E2P = x ** 2 * pxx + 2 * x * y * pxy + y ** 2 * pyy + EP
    A2P = y ** 2 * pxx - 2 * x * y * pxy + x ** 2 * pyy - EP
    EAP = AP + x * y * (pyy - pxx) + (x ** 2 - y ** 2) * pxy
    huu = 4 * P + 4 * EP + E2P
    huc = -(2 * AP + EAP)
    hcc = A2P
    hc = r2 * AP
    tu = 1 - r2 * (2 * P + EP)
    return huu * hc ** 2 - 2 * huc * tu * hc + hcc * tu ** 2 + (tu ** 2 + hc ** 2) * (pu * tu + pc * hc)


def inside(v, lo, hi):
    return mp.mpf(float(lo)) <= v <= mp.mpf(float(hi))


def part_coeffs(cf, rng, log):
    dco = [(sp.diff(c, s), sp.diff(a, s), sp.diff(b[0], s), sp.diff(b[1], s)) for c, a, b in pair_coeffs()[1:]]
    fns = [[sp.lambdify(s, e, "mpmath") for e in d] for d in dco]
    n = bad = 0
    for m3 in list(rng.uniform(0.3, 3.0, 200)) + [0.567, 0.6, 1.0, 1.07, 1.22, 2.0, 3.0]:
        for width in (0.0, 1e-3):
            lo, hi = float(m3), float(m3) + width
            cod = cf.coeffs_dm3((1.0, 1.0, (lo, hi)) if width else (1.0, 1.0, float(m3)))
            for p in (1, 2):
                dc, da, db = cod[p]
                got = [dc, da, db[0], db[1]]
                pts = (lo, hi, float(rng.uniform(lo, hi))) if width else (lo,)
                for q, f in enumerate(fns[p - 1]):
                    for mt in pts:
                        v = f(mp.mpf(mt))
                        n += 1
                        if not inside(v, np.min(got[q].lo), np.max(got[q].hi)):
                            bad += 1
                            if bad <= 3:
                                log(f"    OUT pair {p} coefficient {'c a b0 b1'.split()[q]} m3 {mt!r}: d/dm3 = {mp.nstr(v, 12)}, "
                                    f"enclosure [{float(np.min(got[q].lo))!r}, {float(np.max(got[q].hi))!r}]")
    log(f"  coeffs_dm3: {n} derivatives d(c, a, b0, b1)/dm3 of the pairs 13 and 23 (sympy, 40 digits), {bad} outside the "
        f"checker's enclosure")
    return n, bad


def part_V(cf, rng, mrange, nbox, log):
    V = V_expr()
    Vs = sp.diff(V, s)
    fv = [sp.lambdify((xi, eta, s), e, "mpmath") for e in (Vs, sp.diff(Vs, xi), sp.diff(Vs, eta))]
    n = bad = nan = 0
    for _ in range(nbox):
        w = 10 ** rng.uniform(-6, -2)
        m0 = rng.uniform(mrange[0], mrange[1] - w)
        x0, y0 = rng.uniform(-1.6, 1.6), rng.uniform(-2, 2)
        h = 10 ** rng.uniform(-4, -1)
        X0, X1, Y0, Y1 = np.array([x0]), np.array([x0 + h]), np.array([y0]), np.array([y0 + h])
        m = (1.0, 1.0, (np.array([m0]), np.array([m0 + w])))
        co = cf.coeffs(m)
        Vm = cf.Vm_jet(co, cf.coeffs_dm3(m), cf.frames(co), X0, X1, Y0, Y1)
        for _k in range(5):
            px, py, pm = rng.uniform(x0, x0 + h), rng.uniform(y0, y0 + h), rng.uniform(m0, m0 + w)
            for f, iv in zip(fv, (Vm.v, Vm.x, Vm.y)):
                n += 1
                if np.isnan(iv.lo[0]) or np.isnan(iv.hi[0]):
                    nan += 1
                    continue
                v = f(mp.mpf(px), mp.mpf(py), mp.mpf(pm))
                if not inside(v, iv.lo[0], iv.hi[0]):
                    bad += 1
                    if bad <= 3:
                        log(f"    OUT dV/dm3 jet at ({px!r}, {py!r}), m3 {pm!r}: {mp.nstr(v, 12)} not in "
                            f"[{float(iv.lo[0])!r}, {float(iv.hi[0])!r}]")
    log(f"  Vm_jet: {n} values of dV/dm3, d2V/dm3 dxi, d2V/dm3 deta at random points of {nbox} random boxes x mass pieces "
        f"in m3 [{mrange[0]}, {mrange[1]}], {bad} outside the checker's enclosure, {nan} NaN enclosures (no claim)")
    return n, bad


def part_T(cf, rng, tname, tau, ents, nbox, log):
    t = time.time()
    T = T_expr(tau)
    fT = sp.lambdify((xi, eta, s), T, "mpmath")
    fTs = sp.lambdify((xi, eta, s), sp.diff(T, s), "mpmath")
    cnt = dict(n=0, out_T=0, out_dT=0, nan_dT=0, inf_T=0)
    for _ in range(nbox):
        e = ents[rng.integers(len(ents))]
        x0r, x1r, y0r, y1r = (float(v) for v in e["L"])
        lo_e, hi_e = float(Fraction(e["m"][0])), float(Fraction(e["m"][1]))
        lev = int(rng.integers(0, 9))
        hx, hy = (x1r - x0r) / 64 / 2 ** lev, (y1r - y0r) / 64 / 2 ** lev
        ix, iy = int(rng.integers(0, 64 * 2 ** lev)), int(rng.integers(0, 64 * 2 ** lev))
        x0, y0 = x0r + ix * hx, y0r + iy * hy
        X0, X1, Y0, Y1 = np.array([x0]), np.array([x0 + hx]), np.array([y0]), np.array([y0 + hy])
        w = min(10 ** rng.uniform(-6, -1.3), hi_e - lo_e)
        a0 = rng.uniform(lo_e, hi_e - w)
        A0, A1 = np.array([a0]), np.array([a0 + w])
        m = (1.0, 1.0, (A0, A1))
        coP = cf.coeffs(m)
        fr = cf.frames(cf.coeffs((1.0, 1.0, (lo_e, hi_e))))
        Td, _, _ = cf.T_and_tu(coP, fr, tau, X0, X1, Y0, Y1)
        mm = 0.5 * (A0 + A1)
        mc = dict(co=coP, co_c=cf.coeffs((1.0, 1.0, mm)), cod=cf.coeffs_dm3(m), dM=cf.Iv(cf._down(A0 - mm), cf._up(A1 - mm)))
        Ta, _, _ = cf.T_mass_centred(mc, fr, tau, X0, X1, Y0, Y1)
        Tf = cf.Iv(np.maximum(Td.lo, Ta.lo), np.minimum(Td.hi, Ta.hi))
        Tm = cf.T_dm3(mc, fr, tau, X0, X1, Y0, Y1)
        pts = [(x0, y0), (x0 + hx, y0 + hy), (x0, y0 + hy), (x0 + hx, y0)] + \
              [(rng.uniform(x0, x0 + hx), rng.uniform(y0, y0 + hy)) for _ in range(4)]
        for px, py in pts:
            if px == 0 and py == 0:
                continue
            for pm in (a0, a0 + w, float(mm[0]), rng.uniform(a0, a0 + w)):
                cnt["n"] += 1
                if not (np.isfinite(Tf.lo[0]) and np.isfinite(Tf.hi[0])):
                    cnt["inf_T"] += 1
                elif not inside(fT(mp.mpf(px), mp.mpf(py), mp.mpf(pm)), Tf.lo[0], Tf.hi[0]):
                    cnt["out_T"] += 1
                if np.isnan(Tm.lo[0]) or np.isnan(Tm.hi[0]):
                    cnt["nan_dT"] += 1
                    continue
                dv = fTs(mp.mpf(px), mp.mpf(py), mp.mpf(pm))
                if not inside(dv, Tm.lo[0], Tm.hi[0]):
                    cnt["out_dT"] += 1
                    if cnt["out_dT"] <= 3:
                        log(f"    OUT dT/dm3 ({tname}) at ({px!r}, {py!r}), m3 {pm!r}: {mp.nstr(dv, 12)} not in "
                            f"[{float(Tm.lo[0])!r}, {float(Tm.hi[0])!r}] (box side {hx:.3g}, mass width {w:.2e})")
    log(f"  T and dT/dm3, tau {tname}: {nbox} boxes of the checker's sizes in the entries' rectangles x random mass pieces "
        f"inside the entries' intervals, {cnt['n']} (point, mass) samples: dT/dm3 outside T_dm3's enclosure "
        f"{cnt['out_dT']} (NaN enclosures, i.e. no claim: {cnt['nan_dT']}); T outside the final enclosure used by "
        f"check_II {cnt['out_T']} (infinite enclosures: {cnt['inf_T']}); {time.time() - t:.0f} s")
    return cnt["n"], cnt["out_dT"] + cnt["out_T"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checker", default=os.path.join(ROOT, "verify", "waist_family_check.py"))
    ap.add_argument("--certs", default=os.path.join(ROOT, "certificates", "family"))
    ap.add_argument("--boxes", type=int, default=150)
    ap.add_argument("--seed", type=int, default=20261225)
    a = ap.parse_args()
    mp.mp.dps = 40
    t = time.time()

    def log(x):
        print(x, flush=True)
    raw = open(a.checker, "rb").read()
    log(f"derivative-containment test of the stage F checker {os.path.relpath(a.checker, ROOT)} (md5 "
        f"{hashlib.md5(raw).hexdigest()}, sha256 {hashlib.sha256(raw).hexdigest()}); sympy {sp.__version__}, mpmath "
        f"{mp.__version__}, numpy {np.__version__}; 40 digits; seed {a.seed}")
    cf = load_checker(a.checker)
    rng = np.random.default_rng(a.seed)
    man = json.load(open(os.path.join(a.certs, "manifest.json"), encoding="utf-8"))
    mrange = (float(Fraction(man["cover"][0])), float(Fraction(man["cover"][1])))
    total = bad = 0
    for n, b in (part_coeffs(cf, rng, log), part_V(cf, rng, mrange, 400, log)):
        total, bad = total + n, bad + b
    for tname in sorted({e["tau"] for e in man["entries"]}):
        tau, _ = cf.load_tau(os.path.join(a.certs, tname))
        n, b = part_T(cf, rng, tname, tau, [e for e in man["entries"] if e["tau"] == tname], a.boxes, log)
        total, bad = total + n, bad + b
    log(f"DERIVATIVE CONTAINMENT {'PASS' if bad == 0 else 'FAIL'}: {bad} of {total} high-precision values outside the "
        f"checker's enclosures ({time.time() - t:.0f} s)")
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
