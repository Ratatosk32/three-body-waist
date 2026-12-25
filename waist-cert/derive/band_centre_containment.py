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
PROTO = os.path.join(ROOT, "derive", "original", "band", "centre_iv.py")
PROTO_SRC = os.path.join(os.path.dirname(ROOT), "waist-band", "centre_iv.py")
xi, eta, s = sp.symbols("xi eta s", real=True)
KEYS3 = [(a, t - a) for t in range(4) for a in range(t, -1, -1)]


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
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


def P_expr(tau):
    return sum(sp.Rational(Fraction(c)) * xi ** i * eta ** j for c, (i, j) in zip(tau["coef"], tau["monomials"]))


def T_expr(tau):
    co = pair_coeffs()
    c12, a12 = co[0][0], co[0][1]
    V = V_expr()
    Vx, Vy = sp.diff(V, xi), sp.diff(V, eta)
    P = P_expr(tau)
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
    return huu * hc ** 2 - 2 * huc * tu * hc + hcc * tu ** 2 + (tu ** 2 + hc ** 2) * (pu * tu + pc * hc), tu


def ends(x):
    return mp.mpf(x._mpi_[0]), mp.mpf(x._mpi_[1])


def inside(v, lo, hi):
    return mp.mpf(float(lo)) <= v <= mp.mpf(float(hi))


def random_box(rng, where, mrange):
    if where == "B0":
        x0, y0 = rng.uniform(-0.05, 0.05), rng.uniform(-0.0625, 0.0625)
        h = 10 ** rng.uniform(-5, -1.6)
    else:
        x0, y0 = rng.uniform(-1.6, 1.6), rng.uniform(-2, 2)
        h = 10 ** rng.uniform(-4, -1)
    w = 10 ** rng.uniform(-7, np.log10(mrange[1] - mrange[0]))
    m0 = rng.uniform(mrange[0], mrange[1] - w)
    return x0, x0 + h, y0, y0 + h, m0, m0 + w


def part_V(cg, rng, mrange, nbox, log):
    t = time.time()
    V = V_expr()
    fns = {k: sp.lambdify((xi, eta, s), sp.diff(V, xi, k[0], eta, k[1]) if sum(k) else V, "mpmath") for k in KEYS3}
    n = bad = nan = 0
    for q in range(nbox):
        x0, x1, y0, y1, m0, m1 = random_box(rng, "B0" if q % 2 else "Q", mrange)
        m = (1.0, 1.0, (np.array([m0]), np.array([m1])))
        co = cg.coeffs(m)
        Vt = cg.V_taylor(co, cg.frames(co), cg.Iv(np.array([x0]), np.array([x1])), cg.Iv(np.array([y0]), np.array([y1])), 3)
        for _ in range(4):
            px, py, pm = rng.uniform(x0, x1), rng.uniform(y0, y1), rng.uniform(m0, m1)
            for k in KEYS3:
                e = Vt.deriv(*k)
                n += 1
                if np.isnan(e.lo[0]) or np.isnan(e.hi[0]):
                    nan += 1
                    continue
                v = fns[k](mp.mpf(px), mp.mpf(py), mp.mpf(pm))
                if not inside(v, e.lo[0], e.hi[0]):
                    bad += 1
                    if bad <= 3:
                        log(f"    OUT d^{k} V at ({px!r}, {py!r}), m3 {pm!r}: {mp.nstr(v, 12)} not in "
                            f"[{float(e.lo[0])!r}, {float(e.hi[0])!r}]")
    log(f"  V_taylor (third-order interval jets of V): {n} values of the 10 derivatives d^(a+b) V/dxi^a deta^b, "
        f"a + b <= 3 (sympy, 40 digits), at random points of {nbox} random boxes x mass pieces in "
        f"[{mrange[0]}, {mrange[1]}] (half in B0, half in the rectangle), {bad} outside the checker's enclosure, "
        f"{nan} NaN enclosures (no claim); {time.time() - t:.0f} s")
    return n, bad


def part_P(cg, rng, tau, nbox, log):
    t = time.time()
    P = P_expr(tau)
    keys = [(a, b) for a in range(5) for b in range(5 - a)]
    exprs = {k: sp.diff(P, xi, k[0], eta, k[1]) if sum(k) else P for k in keys}
    n = bad = 0
    for q in range(nbox):
        x0, x1, y0, y1, _, _ = random_box(rng, "B0" if q % 2 else "Q", (0.56639, 0.567))
        Pd = cg.poly_derivs(tau, cg.Iv(np.array([x0]), np.array([x1])), cg.Iv(np.array([y0]), np.array([y1])), 4)
        for _ in range(4):
            px, py = Fraction(rng.uniform(x0, x1)), Fraction(rng.uniform(y0, y1))
            for k in keys:
                v = exprs[k].subs({xi: sp.Rational(px.numerator, px.denominator),
                                   eta: sp.Rational(py.numerator, py.denominator)})
                n += 1
                if not (Fraction(float(Pd[k].lo[0])) <= Fraction(str(v)) <= Fraction(float(Pd[k].hi[0]))):
                    bad += 1
    log(f"  poly_derivs to order 4: {n} exact-rational derivatives of P (15 per point, sympy), {bad} outside the "
        f"checker's enclosure; {time.time() - t:.0f} s")
    return n, bad


HNAMES = ("T", "Txx", "Txy", "Tyy", "det", "tu")


def sympy_T_fns(tau, log):
    t = time.time()
    T, tu = T_expr(tau)
    exprs = dict(T=T, Txx=sp.diff(T, xi, 2), Txy=sp.diff(T, xi, eta), Tyy=sp.diff(T, eta, 2), tu=tu)
    fns = {k: sp.lambdify((xi, eta, s), e, "mpmath") for k, e in exprs.items()}
    log(f"    sympy T and its second derivatives built and lambdified ({time.time() - t:.0f} s)")
    return fns


def sympy_values(fns, px, py, pm):
    v = {k: f(mp.mpf(px), mp.mpf(py), mp.mpf(pm)) for k, f in fns.items()}
    v["det"] = v["Txx"] * v["Tyy"] - v["Txy"] ** 2
    return v


def compare(v, enc, where, counts, log):
    for k in HNAMES:
        lo, hi = enc[k]
        counts["n"] += 1
        if not (np.isfinite(lo) and np.isfinite(hi)):
            counts["nan"] += 1
            continue
        if not inside(v[k], lo, hi):
            counts["bad"] += 1
            if counts["bad"] <= 3:
                log(f"    OUT {k} {where}: {mp.nstr(v[k], 12)} not in [{float(lo)!r}, {float(hi)!r}]")


def part_T(cg, rng, tau, fns, mrange, nbox, log):
    t = time.time()
    box = dict(n=0, bad=0, nan=0)
    pt = dict(n=0, bad=0, nan=0)
    for q in range(nbox):
        x0, x1, y0, y1, m0, m1 = random_box(rng, "B0" if q % 4 else "Q", mrange)
        m = (1.0, 1.0, (np.array([m0]), np.array([m1])))
        co = cg.coeffs(m)
        H = cg.centre_hessian(co, cg.frames(co), tau, np.array([x0]), np.array([x1]), np.array([y0]), np.array([y1]))
        for _ in range(3):
            px, py, pm = rng.uniform(x0, x1), rng.uniform(y0, y1), rng.uniform(m0, m1)
            v = sympy_values(fns, px, py, pm)
            compare(v, {k: (H[k].lo[0], H[k].hi[0]) for k in HNAMES}, f"at ({px!r}, {py!r}), m3 {pm!r} (box)", box,
                    log)
            cp = cg.coeffs((1.0, 1.0, (np.array([pm]), np.array([pm]))))
            X, Y = np.array([px]), np.array([py])
            Hp = cg.centre_hessian(cp, cg.frames(cp), tau, X, X, Y, Y)
            compare(v, {k: (Hp[k].lo[0], Hp[k].hi[0]) for k in HNAMES}, f"at ({px!r}, {py!r}), m3 {pm!r} (point)",
                    pt, log)
    log(f"  centre_hessian: values of T, T_xixi, T_xieta, T_etaeta, det = T_xixi T_etaeta - T_xieta^2 and tau_u from "
        f"sympy (direct symbolic differentiation of the paper's formula (eq:T), 40 digits) at {3 * nbox} random "
        f"points of {nbox} random boxes x mass pieces (3/4 in B0): {box['bad']} of {box['n']} outside the checker's "
        f"box enclosure, {pt['bad']} of {pt['n']} outside the checker's enclosure on the degenerate box (the point "
        f"itself, at the point mass), {box['nan'] + pt['nan']} non-finite enclosures (no claim); "
        f"{time.time() - t:.0f} s")
    return box["n"] + pt["n"], box["bad"] + pt["bad"]


def part_leaves(cg, rng, tau, fns, mfl, gxc, gyc, nleaf, npts, log):
    t = time.time()
    r = cg.check_centre(mfl, tau, gxc, gyc, log=lambda x: None, **cg.SEARCH_C)
    lv = cg.join_leaves(r["leaves"])
    acc = r.get("accepted")
    n = int(lv["code"].size)
    if not r["ok"] or acc is None or any(acc[k][0].size != n for k in HNAMES):
        log(f"  accepted G3 leaves: the checker's search did not return {n} accepted leaves with their recorded "
            f"enclosures of {', '.join(HNAMES)} (ok {r['ok']}); counted as a failure")
        return 1, 1
    pick = rng.choice(n, size=min(nleaf, n), replace=False)
    c = dict(n=0, bad=0, nan=0)
    for q in pick:
        enc = {k: (acc[k][0][q], acc[k][1][q]) for k in HNAMES}
        for _ in range(npts):
            px = rng.uniform(lv["X0"][q], lv["X1"][q])
            py = rng.uniform(lv["Y0"][q], lv["Y1"][q])
            pm = rng.uniform(lv["M0"][q], lv["M1"][q])
            compare(sympy_values(fns, px, py, pm), enc, f"at ({px!r}, {py!r}), m3 {pm!r} (leaf {int(q)})", c, log)
    log(f"  accepted G3 leaves: {len(pick)} random leaves of the {n} the checker's (c3) search accepted, {npts} random "
        f"(point, mass) samples in each leaf's box x its own mass interval [M0, M1]: sympy values of "
        f"{', '.join(HNAMES)} outside the enclosure the search recorded for that leaf (the one its acceptance used): "
        f"{c['bad']} of {c['n']}, {c['nan']} non-finite; {time.time() - t:.0f} s")
    return c["n"], c["bad"]


def part_proto(cg, proto, rng, tau_json, tau, mfl, gxc, gyc, nleaf, log):
    t = time.time()
    r = cg.check_centre(mfl, tau, gxc, gyc, log=lambda x: None, **cg.SEARCH_C)
    lv = cg.join_leaves(r["leaves"])
    pick = rng.choice(lv["code"].size, size=min(nleaf, lv["code"].size), replace=False)
    boxes = [(lv["X0"][q], lv["X1"][q], lv["Y0"][q], lv["Y1"][q], lv["M0"][q], lv["M1"][q]) for q in pick]
    boxes += [(gxc[i], gxc[i + 1], gyc[j], gyc[j + 1], mfl[2][0], mfl[2][1]) for i in range(gxc.size - 1)
              for j in range(gyc.size - 1)]
    names = ("T", "Txx", "Tyy", "Txy", "tu")
    n_pt = bad_pt = n_box = bad_box = 0
    ratio = {k: [] for k in names}
    worst = dict(Txx=-np.inf, Tyy=-np.inf, det=np.inf)
    for (x0, x1, y0, y1, m0, m1) in boxes:
        co = cg.coeffs((1.0, 1.0, (np.array([m0]), np.array([m1]))))
        H = cg.centre_hessian(co, cg.frames(co), tau, np.array([x0]), np.array([x1]), np.array([y0]), np.array([y1]))
        X = proto.ivq(Fraction(float(x0)), Fraction(float(x1)))
        Y = proto.ivq(Fraction(float(y0)), Fraction(float(y1)))
        M = proto.ivq(Fraction(float(m0)), Fraction(float(m1)))
        Tj, tuj = proto.T_jet(tau_json, X, Y, M, n=4)
        pv = dict(T=Tj.c[(0, 0)], Txx=Tj.c[(2, 0)] * 2, Tyy=Tj.c[(0, 2)] * 2, Txy=Tj.c[(1, 1)], tu=tuj.c[(0, 0)])
        pdet = pv["Txx"] * pv["Tyy"] - pv["Txy"] * pv["Txy"]
        worst["Txx"] = max(worst["Txx"], float(ends(pv["Txx"])[1]))
        worst["Tyy"] = max(worst["Tyy"], float(ends(pv["Tyy"])[1]))
        worst["det"] = min(worst["det"], float(ends(pdet)[0]))
        for k in names:
            n_box += 1
            lo, hi = float(H[k].lo[0]), float(H[k].hi[0])
            pa, pb = ends(pv[k])
            if not (mp.mpf(lo) <= pb and pa <= mp.mpf(hi)):
                bad_box += 1
            wp = float(pb - pa)
            if wp > 0:
                ratio[k].append((hi - lo) / wp)
        for _ in range(3):
            px, py, pm = rng.uniform(x0, x1), rng.uniform(y0, y1), rng.uniform(m0, m1)
            Tp, tup = proto.T_jet(tau_json, proto.ivq(Fraction(px), Fraction(px)), proto.ivq(Fraction(py), Fraction(py)),
                                  proto.ivq(Fraction(pm), Fraction(pm)), n=4)
            qv = dict(T=Tp.c[(0, 0)], Txx=Tp.c[(2, 0)] * 2, Tyy=Tp.c[(0, 2)] * 2, Txy=Tp.c[(1, 1)], tu=tup.c[(0, 0)])
            for k in names:
                n_pt += 1
                qa, qb = ends(qv[k])
                if not (mp.mpf(float(H[k].lo[0])) <= qa and qb <= mp.mpf(float(H[k].hi[0]))):
                    bad_pt += 1
                    if bad_pt <= 3:
                        log(f"    OUT {k} at ({px!r}, {py!r}), m3 {pm!r}: prototype {qv[k]} not in numpy "
                            f"[{float(H[k].lo[0])!r}, {float(H[k].hi[0])!r}]")
    med = {k: float(np.median(v)) if v else float("nan") for k, v in ratio.items()}
    log(f"  prototype centre_iv.py (mpmath iv, 100 bits) at the same boxes: {len(boxes)} boxes ({len(pick)} random "
        f"leaves of the (c3) cover and the {len(boxes) - len(pick)} root cells of B0): numpy and mpmath box enclosures "
        f"of T, T_xixi, T_etaeta, T_xieta, tau_u disjoint in {bad_box} of {n_box} cases; mpmath values at "
        f"{3 * len(boxes)} random (point, mass) samples outside the numpy box enclosure: {bad_pt} of {n_pt}; median "
        f"width ratio numpy/mpmath {', '.join(f'{k} {v:.2f}' for k, v in med.items())}; the prototype's own bounds on "
        f"the sampled leaves: T_xixi <= {worst['Txx']:.4f}, T_etaeta <= {worst['Tyy']:.4f} (root cells included, "
        f"so these are loose), det >= {worst['det']:.4f}; {time.time() - t:.0f} s")
    return n_box + n_pt, bad_box + bad_pt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checker", default=os.path.join(ROOT, "verify", "waist_band_check.py"))
    ap.add_argument("--certs", default=os.path.join(ROOT, "certificates", "band"))
    ap.add_argument("--seed", type=int, default=20261225)
    ap.add_argument("--vboxes", type=int, default=300)
    ap.add_argument("--pboxes", type=int, default=60)
    ap.add_argument("--tboxes", type=int, default=80)
    ap.add_argument("--leaves", type=int, default=120)
    ap.add_argument("--accleaves", type=int, default=120)
    ap.add_argument("--accpoints", type=int, default=2)
    a = ap.parse_args()
    mp.mp.dps = 40
    t = time.time()

    def log(x):
        print(x, flush=True)
    raw = open(a.checker, "rb").read()
    praw = open(PROTO, "rb").read()
    same = os.path.exists(PROTO_SRC) and open(PROTO_SRC, "rb").read() == praw
    log(f"centre containment test of the stage G checker {os.path.relpath(a.checker, ROOT)} (md5 "
        f"{hashlib.md5(raw).hexdigest()}, sha256 {hashlib.sha256(raw).hexdigest()}); prototype "
        f"{os.path.relpath(PROTO, ROOT)} md5 {hashlib.md5(praw).hexdigest()} (byte-identical to waist-band/centre_iv.py: "
        f"{same}); sympy {sp.__version__}, mpmath {mp.__version__}, numpy {np.__version__}; seed {a.seed}")
    cg = load(a.checker, "band_checker_under_test")
    proto = load(PROTO, "band_centre_prototype")
    rng = np.random.default_rng(a.seed)
    man = json.load(open(os.path.join(a.certs, "manifest.json"), encoding="utf-8"))
    e = man["entry"]
    tpath = os.path.join(a.certs, e["tau"])
    tau, _ = cg.load_tau(tpath)
    tau_json = json.load(open(tpath, encoding="utf-8"))
    _, _, flo, fhi = cg.exact_bounds(*e["m"])
    mfl = (1.0, 1.0, (flo, fhi))
    L = [float(v) for v in e["L"]]
    gx, gy = cg.root_grid(L[0], L[1], cg.SEARCH_II["n0"]), cg.root_grid(L[2], L[3], cg.SEARCH_II["n0"])
    i0, i1, j0, j1 = e["centre_cells"]
    gxc, gyc = gx[i0:i1 + 1], gy[j0:j1 + 1]
    total = bad = 0
    for n, b in (part_V(cg, rng, (flo, fhi), a.vboxes, log), part_P(cg, rng, tau, a.pboxes, log)):
        total, bad = total + n, bad + b
    fns = sympy_T_fns(tau, log)
    for n, b in (part_T(cg, rng, tau, fns, (flo, fhi), a.tboxes, log),
                 part_leaves(cg, rng, tau, fns, mfl, gxc, gyc, a.accleaves, a.accpoints, log),
                 part_proto(cg, proto, rng, tau_json, tau, mfl, gxc, gyc, a.leaves, log)):
        total, bad = total + n, bad + b
    log(f"CENTRE CONTAINMENT {'PASS' if bad == 0 else 'FAIL'}: {bad} of {total} values or box pairs outside or "
        f"disjoint ({time.time() - t:.0f} s)")
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
