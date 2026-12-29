import json
import os
import platform
import random
import sys
import time

import numpy as np
import flint
from flint import arb, ctx

PREC = 106
FLINT_PIN = "0.9.0"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CERT = os.path.join(ROOT, "certificates")
MUT = os.path.join(ROOT, "logs", "mutations")
NAMES = ["C12", "C13", "C23"]
TRIPLES = ["1_1_0.57", "1_1_0.6", "1_1_2", "1_0.5_0.45", "1_0.2_0.19"]
ZERO, ONE, TWO = arb(0), arb(1), arb(2)
T_START = time.time()
LOG = []


def say(s=""):
    line = s
    print(line, flush=True)
    LOG.append(line)


def ball(lo, hi):
    lo, hi = float(lo), float(hi)
    return arb(lo) if lo == hi else arb(lo).union(arb(hi))


def width(b):
    return float(b.upper() - b.lower()) if b.is_finite() else float("inf")


class TS:
    __slots__ = ("n", "c")

    def __init__(self, n, c):
        self.n, self.c = n, c

    @staticmethod
    def const(n, v):
        return TS(n, {(0, 0): v if isinstance(v, arb) else arb(v)})

    @staticmethod
    def var(n, v, axis):
        c = {(0, 0): v}
        if n >= 1:
            c[(1, 0) if axis == 0 else (0, 1)] = ONE
        return TS(n, c)

    def trunc(self, n):
        return TS(n, {k: v for k, v in self.c.items() if k[0] + k[1] <= n})

    def v(self):
        return self.c.get((0, 0), ZERO)

    def co(self, i, j):
        return self.c.get((i, j), ZERO)

    def __add__(self, o):
        if isinstance(o, TS):
            n = min(self.n, o.n)
            c = {k: v for k, v in self.c.items() if k[0] + k[1] <= n}
            for k, v in o.c.items():
                if k[0] + k[1] <= n:
                    c[k] = c[k] + v if k in c else v
            return TS(n, c)
        c = dict(self.c)
        c[(0, 0)] = c.get((0, 0), ZERO) + o
        return TS(self.n, c)

    __radd__ = __add__

    def __neg__(self):
        return TS(self.n, {k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, TS):
            n = min(self.n, o.n)
            c = {}
            for (i1, j1), v1 in self.c.items():
                d1 = i1 + j1
                if d1 > n:
                    continue
                for (i2, j2), v2 in o.c.items():
                    if d1 + i2 + j2 <= n:
                        k = (i1 + i2, j1 + j2)
                        c[k] = c[k] + v1 * v2 if k in c else v1 * v2
            return TS(n, c)
        return TS(self.n, {k: v * o for k, v in self.c.items()})

    __rmul__ = __mul__

    def _u(self):
        f0 = self.v()
        g0 = ONE / f0
        return f0, g0, TS(self.n, {k: v * g0 for k, v in self.c.items() if k != (0, 0)})

    def recip(self):
        f0, g0, u = self._u()
        r = TS.const(self.n, ONE)
        for _ in range(self.n):
            r = 1 - u * r
        return r * g0

    def log(self):
        f0, g0, u = self._u()
        out = TS.const(self.n, f0.log())
        p = TS.const(self.n, ONE)
        for k in range(1, self.n + 1):
            p = p * u
            out = out + p * (arb((-1) ** (k + 1)) / k)
        return out

    def sqrt(self):
        f0, g0, u = self._u()
        out = TS.const(self.n, ONE)
        p = TS.const(self.n, ONE)
        cf = ONE
        for k in range(1, self.n + 1):
            cf = cf * (arb(1) / 2 - (k - 1)) / k
            p = p * u
            out = out + p * cf
        return out * f0.sqrt()

    def dx(self):
        return TS(self.n - 1, {(i - 1, j): v * i for (i, j), v in self.c.items() if i >= 1})

    def dy(self):
        return TS(self.n - 1, {(i, j - 1): v * j for (i, j), v in self.c.items() if j >= 1})


def op_E(f, x, y):
    return x.trunc(f.n - 1) * f.dx() + y.trunc(f.n - 1) * f.dy()


def op_Th(f, x, y):
    return x.trunc(f.n - 1) * f.dy() - y.trunc(f.n - 1) * f.dx()


def mass_arb(m):
    if isinstance(m, str):
        return arb(m)
    if isinstance(m, tuple):
        return ball(*m)
    return arb(float(m))


class Geometry:
    def __init__(self, m1, m2, m3):
        m1, m2, m3 = (mass_arb(v) for v in (m1, m2, m3))
        self.m = (m1, m2, m3)
        M12 = m1 + m2
        M = M12 + m3
        mu12 = m1 * m2 / M12
        mu3 = m3 * M12 / M
        self.mu12, self.mu3, self.M = mu12, mu3, M
        sq12, sq3 = mu12.sqrt(), mu3.sqrt()
        B13 = m2 / (M12 * sq12)
        B23 = -(m1 / (M12 * sq12))
        A = ONE / sq3
        self.pairs = [(m1 * m2, ONE / (2 * mu12), (ONE / (2 * mu12), ZERO)),
                      (m1 * m3, (A * A + B13 * B13) / 2, ((B13 * B13 - A * A) / 2, A * B13)),
                      (m2 * m3, (A * A + B23 * B23) / 2, ((B23 * B23 - A * A) / 2, A * B23))]
        self.R2 = 2 * mu12 * m1 * m2
        self.C = []
        for k, (_, al, be) in enumerate(self.pairs):
            if k == 0:
                self.C.append((arb(-1), ZERO))
            else:
                nb = (be[0] * be[0] + be[1] * be[1]).sqrt()
                self.C.append((-(be[0] / nb), -(be[1] / nb)))
        self.frames = [(c, (-c[1], c[0])) for c in self.C]

    def r2_of_w(self, p, w0, w1):
        _, al, be = self.pairs[p]
        return be[0] * w0 + be[1] * w1 + al

    def chart_w(self, k, x, y):
        (c0, c1), (e0, e1) = self.frames[k]
        s = x * x + y * y
        inv = (1 + s).recip()
        return s, inv, ((2 * e0) * x + c0 * (1 - s)) * inv, ((2 * e1) * x + c1 * (1 - s)) * inv, (2 * y) * inv

    def V_chart(self, k, x, y):
        s, inv, w0, w1, w2 = self.chart_w(k, x, y)
        V = None
        for p in range(3):
            if p == k:
                continue
            t = self.r2_of_w(p, w0, w1).recip() * self.pairs[p][0]
            V = t if V is None else V + t
        return V, s, inv

    def F_chart(self, k, x, y):
        V, s, inv = self.V_chart(k, x, y)
        ck, ak, _ = self.pairs[k]
        return inv * (ck / (2 * ak)) + V * s * inv * inv

    def U_full(self, k, x, y):
        s, inv, w0, w1, w2 = self.chart_w(k, x, y)
        U = None
        for p in range(3):
            t = self.r2_of_w(p, w0, w1).recip() * self.pairs[p][0]
            U = t if U is None else U + t
        return U, s, inv

    def real_image(self, k, P):
        c, e1 = self.frames[k]
        return (P[0] * e1[0] + P[1] * e1[1]) / (1 + P[0] * c[0] + P[1] * c[1])


def load_tau(path):
    d = json.load(open(path, encoding="utf-8"))
    pcs = d.get("pieces") or [dict(monomials=d["monomials"], coef=d["coef"], shift=0.0,
                                   **({"pole": d["pole"]} if "pole" in d else {}))]
    if len(pcs) != 1 or float(pcs[0].get("shift", 0.0)) != 0.0:
        raise ValueError("only single-piece barriers with zero shift are re-implemented")
    pc = pcs[0]
    mons = [tuple(int(v) for v in mm) for mm in pc["monomials"]]
    return dict(mons=mons, coef=[arb(float(c)) for c in pc["coef"]], coef_f=[float(c) for c in pc["coef"]],
                pole=float(pc["pole"]) if "pole" in pc else None, t0=float(d["t0"]),
                masses=d.get("masses"), Q=tuple(float(v) for v in d["Q"]) if "Q" in d else None,
                kreq=float(d["kreq"]) if "kreq" in d else None)


def P_series(tau, x, y):
    n = x.n
    mi = max(mm[0] for mm in tau["mons"])
    mj = max(mm[1] for mm in tau["mons"])
    XP, YP = [TS.const(n, ONE)], [TS.const(n, ONE)]
    for _ in range(mi):
        XP.append(XP[-1] * x)
    for _ in range(mj):
        YP.append(YP[-1] * y)
    SP = [TS.const(n, ONE)]
    if tau["pole"] is not None:
        xs = x - arb(tau["pole"])
        S = (xs * xs + y * y).recip()
        for _ in range(max(mm[2] for mm in tau["mons"])):
            SP.append(SP[-1] * S)
    P = TS.const(n, ZERO)
    for c, mm in zip(tau["coef"], tau["mons"]):
        t = XP[mm[0]] * YP[mm[1]]
        if len(mm) == 3 and mm[2] > 0:
            t = t * SP[mm[2]]
        P = P + t * c
    return P


def T_series(geo, tau, X, Y, nT):
    n = nT + 2
    xi, eta = TS.var(n, X, 0), TS.var(n, Y, 1)
    P = P_series(tau, xi, eta)
    EP, ThP = op_E(P, xi, eta), op_Th(P, xi, eta)
    E2P, ETP, Th2P = op_E(EP, xi, eta), op_E(ThP, xi, eta), op_Th(ThP, xi, eta)
    xv, yv = xi.trunc(nT + 1), eta.trunc(nT + 1)
    V, _, _ = geo.V_chart(0, xv, yv)
    EV, ThV = op_E(V, xv, yv), op_Th(V, xv, yv)
    x, y = xi.trunc(nT), eta.trunc(nT)
    P, EP, ThP, V = P.trunc(nT), EP.trunc(nT), ThP.trunc(nT), V.trunc(nT)
    s = x * x + y * y
    iq = (1 + s).recip()
    iq2 = iq * iq
    R2 = geo.R2
    F = iq * (R2 / 2) + V * s * iq2
    Psi = (EV + V * (1 - s) * iq * 2 - R2) * iq2
    Psic = ThV * iq2
    iF2 = F.recip() * (ONE / 2)
    pu = -(Psi * iF2)
    pc = Psic * iF2
    tu = 1 - s * (P * 2 + EP)
    tc = s * ThP
    Huu = P * 4 + EP * 4 + E2P
    Huc = -(ThP * 2 + ETP)
    Hcc = Th2P
    T = Huu * tc * tc - Huc * tu * tc * 2 + Hcc * tu * tu + (tu * tu + tc * tc) * (pu * tu + pc * tc)
    return T, tu, F, tc


def mv_combine(c, b, gx, gy, dX, dY):
    e = c + gx * dX + gy * dY
    if e.is_finite() and b.is_finite():
        i = e.intersection(b)
        return i
    return b if b.is_finite() else e


def T_box(geo, tau, X0, X1, Y0, Y1):
    X, Y = ball(X0, X1), ball(Y0, Y1)
    cx, cy = arb(X.mid()), arb(Y.mid())
    Tc, tuc, _, _ = T_series(geo, tau, cx, cy, 0)
    Tb, tub, Fb, tcb = T_series(geo, tau, X, Y, 1)
    dX, dY = X - cx, Y - cy
    T = mv_combine(Tc.v(), Tb.v(), Tb.co(1, 0), Tb.co(0, 1), dX, dY)
    tu = mv_combine(tuc.v(), tub.v(), tub.co(1, 0), tub.co(0, 1), dX, dY)
    g2 = tub.v() * tub.v() + tcb.v() * tcb.v()
    nrm = (Fb.v() * 2).sqrt() * g2 * g2.sqrt()
    return T, tu, nrm


def tau_series(tau, x, y):
    s = x * x + y * y
    return s.log() * (-(ONE / 2)) + s * P_series(tau, x, y)


def tau_box(tau, X, Y):
    s = X * X + Y * Y
    if not s > 0:
        return arb.nan()
    xi, eta = TS.var(0, X, 0), TS.var(0, Y, 1)
    P = P_series(tau, xi, eta).v()
    naive = -(s.log()) / 2 + s * P
    cx, cy = arb(X.mid()), arb(Y.mid())
    tc = tau_series(tau, TS.var(0, cx, 0), TS.var(0, cy, 1)).v()
    tb = tau_series(tau, TS.var(1, X, 0), TS.var(1, Y, 1))
    return mv_combine(tc, naive, tb.co(1, 0), tb.co(0, 1), X - cx, Y - cy)


def tau_lower(tau, X, Y):
    s = X * X + Y * Y
    if s > 0:
        return tau_box(tau, X, Y).lower()
    P = P_series(tau, TS.var(0, X, 0), TS.var(0, Y, 1)).v()
    return (-(s.upper().log()) / 2 + s * P).lower()


def W_box(geo, k, X0, X1, Y0, Y1):
    x, y = TS.var(2, ball(X0, X1), 0), TS.var(2, ball(Y0, Y1), 1)
    Fs = geo.F_chart(k, x, y)
    return Fs.v() * (Fs.co(2, 0) * 2 + Fs.co(0, 2) * 2) - Fs.co(1, 0) * Fs.co(1, 0) - Fs.co(0, 1) * Fs.co(0, 1)


def arc_setup(geo, k, arc):
    def img(name):
        p = NAMES.index(name)
        return ZERO if p == k else geo.real_image(k, geo.C[p])
    xa, xb = img(arc["points"][0]), img(arc["points"][1])
    if xa < xb:
        a, b = xa, xb
    elif xb < xa:
        a, b = xb, xa
    else:
        raise RuntimeError("arc endpoints not separated")
    xc = img(arc["avoid"])
    if a < xc and xc < b:
        sigma = -1
    elif xc < a or b < xc:
        sigma = 1
    else:
        raise RuntimeError("third collision not separated")
    cen = NAMES[k] in arc["points"]
    pts = []
    for p in range(3):
        if p == k:
            continue
        xp = geo.real_image(k, geo.C[p])
        cp, ap, _ = geo.pairs[p]
        pts.append((xp, cp * (1 + xp * xp) / (2 * ap)))
    ck, ak, _ = geo.pairs[k]
    return dict(a=a, b=b, sigma=sigma, cen=cen, pts=pts, beta_k=ck / (2 * ak))


def N_box(geo, k, st, X, Y):
    s = X * X + Y * Y
    a, b = st["a"], st["b"]
    ab = a * b
    Sp = ZERO
    Sn = ZERO
    for xp, bp in st["pts"]:
        d2 = (X - xp) * (X - xp) + Y * Y
        Sp = Sp + bp / d2
        Sn = Sn + bp * (xp - a) * (xp - b) / (d2 * d2)
    den = st["beta_k"] + s * Sp
    if st["cen"]:
        q = ONE / (1 + s) + s * Sn / den
    else:
        q = s * (1 + ab) / (1 + s) + (st["beta_k"] * ab + s * s * Sn) / den
    return q * st["sigma"]


def hess_box(geo, tau, X0, X1, Y0, Y1):
    T, tu, _, _ = T_series(geo, tau, ball(X0, X1), ball(Y0, Y1), 2)
    Txx, Txy, Tyy = T.co(2, 0) * 2, T.co(1, 1), T.co(0, 2) * 2
    return dict(T=T.v(), Txx=Txx, Txy=Txy, Tyy=Tyy, det=Txx * Tyy - Txy * Txy, tu=tu.v())


def hess_ok(H):
    return H["Txx"] < 0 and H["Tyy"] < 0 and H["det"] > 0 and H["tu"] > 0


def hess_refuted(H):
    return H["Txx"] > 0 or H["Tyy"] > 0 or H["det"] < 0 or H["tu"] < 0


def confirm(test, X0, X1, Y0, Y1, M0, M1, maxdepth, depth=0, stats=None, nm=0, ns=0):
    if stats is None:
        stats = dict(leaves=0, maxd=0, fail=None)
    if test(X0, X1, Y0, Y1, (M0, M1)):
        stats["leaves"] += 1
        stats["maxd"] = max(stats["maxd"], depth)
        return True, stats
    if depth >= maxdepth:
        stats["fail"] = (X0, X1, Y0, Y1, M0, M1)
        return False, stats
    mm = 0.5 * (M0 + M1)
    if nm <= ns and M1 > M0 and mm > M0 and mm < M1 and test(X0, X1, Y0, Y1, (mm, mm)):
        parts = [(X0, X1, Y0, Y1, M0, mm), (X0, X1, Y0, Y1, mm, M1)]
        nm2, ns2 = nm + 1, ns
    else:
        xm, ym = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
        parts = [(X0, xm, Y0, ym, M0, M1), (xm, X1, Y0, ym, M0, M1), (X0, xm, ym, Y1, M0, M1), (xm, X1, ym, Y1, M0, M1)]
        nm2, ns2 = nm, ns + 1
    for p in parts:
        ok, stats = confirm(test, *p, maxdepth, depth + 1, stats, nm2, ns2)
        if not ok:
            return False, stats
    return True, stats


GEO_CACHE = {}


def geo_for(m1, m2, m3):
    key = (m1, m2, m3)
    if key not in GEO_CACHE:
        if len(GEO_CACHE) > 4096:
            GEO_CACHE.clear()
        GEO_CACHE[key] = Geometry(m1, m2, m3)
    return GEO_CACHE[key]


def masskey(M):
    return (M[0], M[1]) if M[0] != M[1] else M[0]


class Tally:
    def __init__(self, name):
        self.name = name
        self.n = self.fail = self.nover = self.overlap_bad = self.subdiv = 0
        self.ratios = []
        self.maxd = 0
        self.fails = []
        self.tags = {}

    def add(self, ok, stats, tag, ratio=None, overlap=None, info=None):
        self.n += 1
        self.tags[tag] = self.tags.get(tag, 0) + 1
        if not ok:
            self.fail += 1
            self.fails.append((tag, info, stats.get("fail")))
        if stats["leaves"] > 1:
            self.subdiv += 1
        self.maxd = max(self.maxd, stats["maxd"])
        if ratio is not None and np.isfinite(ratio):
            self.ratios.append(ratio)
        if overlap is not None:
            self.nover += 1
            if not overlap:
                self.overlap_bad += 1

    def line(self):
        head = (f"{self.name}: {self.n} boxes ({', '.join(f'{k} {v}' for k, v in self.tags.items())}); "
                f"Arb confirms the acceptance inequality on {self.n - self.fail}, FAILURES {self.fail}; "
                f"{self.subdiv} needed subdivision (max depth {self.maxd})")
        if not self.ratios:
            return head
        r = np.array(self.ratios)
        return (head + f"; numpy enclosure and Arb ball overlap on {self.nover - self.overlap_bad} of {self.nover}; "
                f"width ratio Arb/numpy (whole box, no subdivision) median {np.median(r):.3f}, "
                f"min {np.min(r):.3f}, max {np.max(r):.3f}")


def npz(stage):
    p = os.path.join(HERE, f"samples_{stage}.npz")
    z = np.load(p, allow_pickle=False)
    groups = {}
    for key in z.files:
        head, f = key.rsplit("|", 1)
        groups.setdefault(head, {})[f] = z[key]
    return groups


def scalar(a):
    return a.item() if hasattr(a, "item") else a


def ratio_overlap(arbv, lo, hi):
    lo, hi = float(lo), float(hi)
    if not (np.isfinite(lo) and np.isfinite(hi)) or not arbv.is_finite():
        return None, None
    w = hi - lo
    return (width(arbv) / w if w > 0 else np.inf), arbv.overlaps(ball(lo, hi))


def B_test(geo_of, tau, kreq):
    kq = arb(kreq)

    def test(X0, X1, Y0, Y1, M):
        T, tu, nrm = T_box(geo_of(M), tau, X0, X1, Y0, Y1)
        return T < 0 and tu > 0 and (-T - kq * nrm) >= 0
    return test


def run_B():
    say("== Stage B ((II') at the five triples): T < 0, tau_u > 0, -T >= kreq sqrt(2F)|grad tau|^3 on proved boxes")
    g = npz("B")
    tot = []
    for tag in TRIPLES:
        t = time.time()
        d = g[f"B|{tag}"]
        tau = load_tau(os.path.join(CERT, f"barrier_{tag}.json"))
        ms = tag.split("_")
        geo = Geometry(*ms)
        kreq = float(scalar(d["kreq"]))
        assert kreq == tau["kreq"]
        test = B_test(lambda M: geo, tau, kreq)
        ty = Tally(f"B {tag} (II') proved boxes, of {int(scalar(d['nproved']))}")
        tyu = Tally(f"B {tag} tau_u")
        for q in range(d["X0"].size):
            X0, X1, Y0, Y1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1"))
            T, tu, nrm = T_box(geo, tau, X0, X1, Y0, Y1)
            r, o = ratio_overlap(T, d["Tlo"][q], d["Thi"][q])
            ru, ou = ratio_overlap(tu, d["tulo"][q], d["tuhi"][q])
            ok, st = confirm(test, X0, X1, Y0, Y1, 0.0, 0.0, 8)
            ty.add(ok, st, str(d["tag"][q]), r, o, (X0, X1, Y0, Y1))
            tyu.ratios.append(ru) if ru is not None else None
            if ou is not None:
                tyu.nover += 1
                tyu.overlap_bad += 0 if ou else 1
        say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
        ru = np.array(tyu.ratios)
        say(f"    tau_u: numpy/Arb overlap on {tyu.nover - tyu.overlap_bad} of {tyu.nover}; width ratio median "
            f"{np.median(ru):.3f}, min {ru.min():.3f}, max {ru.max():.3f}")
        tot.append(ty)
        t = time.time()
        d = g[f"Bd|{tag}"]
        td = Tally(f"B {tag} discarded boxes (tau < t0), of {int(scalar(d['ndisc']))}")
        t0 = arb(tau["t0"])

        def dtest(X0, X1, Y0, Y1, M):
            return tau_box(tau, ball(X0, X1), ball(Y0, Y1)) < t0
        for q in range(d["X0"].size):
            X0, X1, Y0, Y1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1"))
            tv = tau_box(tau, ball(X0, X1), ball(Y0, Y1))
            r, o = ratio_overlap(tv, d["taulo"][q], d["tauhi"][q])
            ok, st = confirm(dtest, X0, X1, Y0, Y1, 0.0, 0.0, 6)
            td.add(ok, st, str(d["tag"][q]), r, o)
        say("  " + td.line() + f" ({time.time() - t:.1f} s)")
        tot.append(td)
    return tot


def run_C():
    say("== Stage C ((I) at the five triples): Q = F Lap F - |grad F|^2 > 0 on proved boxes; set-aside boxes lie in D")
    g = npz("C")
    tot = []
    for tag in TRIPLES:
        geo = Geometry(*tag.split("_"))
        tau = load_tau(os.path.join(CERT, f"barrier_{tag}.json"))
        for k in range(3):
            key = f"C|{tag}|{k}"
            if key not in g:
                continue
            t = time.time()
            d = g[key]
            ty = Tally(f"C {tag} chart {NAMES[k]}, of {int(scalar(d['nproved']))}")

            def test(X0, X1, Y0, Y1, M, k=k):
                return W_box(geo, k, X0, X1, Y0, Y1) > 0
            best = None
            for q in range(d["X0"].size):
                X0, X1, Y0, Y1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1"))
                Wb = W_box(geo, k, X0, X1, Y0, Y1)
                r, o = ratio_overlap(Wb, d["Qlo"][q], d["Qhi"][q])
                ok, st = confirm(test, X0, X1, Y0, Y1, 0.0, 0.0, 8)
                ty.add(ok, st, str(d["tag"][q]), r, o, (X0, X1, Y0, Y1))
                if best is None or float(d["Qlo"][q]) < best[0]:
                    best = (float(d["Qlo"][q]), X0, X1, Y0, Y1, Wb)
            say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
            _, X0, X1, Y0, Y1, Wb = best
            _, _, w0, w1, w2 = geo.chart_w(k, TS.var(0, ball(X0, X1), 0), TS.var(0, ball(Y0, Y1), 1))
            say(f"    smallest numpy Q.lo {best[0]:.3e} (Arb over the whole box [{float(Wb.lower()):.3e}, "
                f"{float(Wb.upper()):.3e}]) on the box [{X0:.6f}, {X1:.6f}] x [{Y0:.6f}, {Y1:.6f}], shape "
                f"w = ({float(w0.v().mid()):+.4f}, {float(w1.v().mid()):+.4f}, {float(w2.v().mid()):+.4f})")
            tot.append(ty)
        for k in range(3):
            key = f"Cd|{tag}|{k}"
            if key not in g:
                continue
            d = g[key]
            ty = Tally(f"C {tag} chart {NAMES[k]} set aside as inside D, of {int(scalar(d['nins']))}")
            for q in range(d["X0"].size):
                X0, X1, Y0, Y1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1"))
                ok, st = confirm(lambda a, b, c, e, M, k=k: in_D_test(geo, tau, k, a, b, c, e), X0, X1, Y0, Y1, 0.0, 0.0,
                                 4)
                ty.add(ok, st, "random")
            say("  " + ty.line())
            tot.append(ty)
    return tot


def in_D_test(geo, tau, k, X0, X1, Y0, Y1):
    x, y = TS.var(0, ball(X0, X1), 0), TS.var(0, ball(Y0, Y1), 1)
    s, inv, w0, w1, w2 = geo.chart_w(k, x, y)
    den = 1 - w0.v()
    if not den > 0:
        return False
    X = -(w1.v() / den)
    Y = w2.v() / den
    L = tau["Q"]
    if not (X > L[0] and X < L[1] and Y > L[2] and Y < L[3]):
        return False
    return tau_lower(tau, X, Y) > tau["t0"]


def run_E():
    say("== Stage E (no stutters, Lemma S): sigma s N > 0 (or sigma N > 0 when the chart centre is an endpoint)")
    g = npz("E")
    tot = []
    for tag in TRIPLES:
        t = time.time()
        geo = Geometry(*tag.split("_"))
        data = json.load(open(os.path.join(CERT, f"stutter_{tag}.json"), encoding="utf-8"))
        ty = Tally(f"E {tag}")
        setup_agree = 0
        nsetup = 0
        for ia, arc in enumerate(data["arcs"]):
            for lower in (0, 1):
                for k in range(3):
                    d = g[f"E|{tag}|{ia}|{lower}|{k}"]
                    st = arc_setup(geo, k, arc)
                    nsetup += 1
                    na, nb = d["a"], d["b"]
                    if (st["a"].overlaps(ball(*na)) and st["b"].overlaps(ball(*nb)) and st["sigma"] == float(d["sigma"])
                            and int(st["cen"]) == int(d["cen"])):
                        setup_agree += 1

                    def test(X0, X1, Y0, Y1, M, k=k, st=st):
                        return N_box(geo, k, st, ball(X0, X1), ball(Y0, Y1)) > 0
                    for q in range(d["X0"].size):
                        X0, X1, Y0, Y1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1"))
                        Nb = N_box(geo, k, st, ball(X0, X1), ball(Y0, Y1))
                        r, o = ratio_overlap(Nb, d["Qlo"][q], d["Qhi"][q])
                        ok, sts = confirm(test, X0, X1, Y0, Y1, 0.0, 0.0, 10)
                        ty.add(ok, sts, str(d["tag"][q]), r, o, (ia, lower, k, X0, X1, Y0, Y1))
        say("  " + ty.line() + f"; arc endpoints a, b, sigma and the centre-on-circle flag recomputed in Arb agree with "
            f"the checker's in {setup_agree} of {nsetup} (arc, half, chart) cases ({time.time() - t:.1f} s)")
        tot.append(ty)
    return tot


def run_F():
    say("== Stage F (family (1,1,m), m an interval): (II') and (I) on leaves of the checker's search, mass sub-intervals")
    g = npz("F")
    tot = []
    fdir = os.path.join(CERT, "family")
    ents = json.load(open(os.path.join(fdir, "manifest.json"), encoding="utf-8"))["entries"]
    for key in sorted((k for k in g if k.startswith("F|")), key=lambda s: int(s.split("|")[1])):
        ie = int(key.split("|")[1])
        t = time.time()
        d = g[key]
        e = ents[ie]
        tau = load_tau(os.path.join(fdir, str(d["tau"])))
        kreq = float(scalar(d["kreq"]))
        mint = d["mint"]
        test = B_test(lambda M: geo_for("1", "1", masskey(M)), tau, kreq)
        ty = Tally(f"F entry {ie} m in [{e['m'][0]}, {e['m'][1]}], sub-interval [{mint[0]:.9g}, {mint[1]:.9g}], "
                   f"{e['tau']}, (II') of {int(scalar(d['nproved']))} leaves in {int(scalar(d['cells']))} root cells")
        for q in range(d["X0"].size):
            X0, X1, Y0, Y1, M0, M1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
            T, tu, nrm = T_box(geo_for("1", "1", (M0, M1)), tau, X0, X1, Y0, Y1)
            r, o = ratio_overlap(T, d["Tlo"][q], d["Thi"][q])
            ok, st = confirm(test, X0, X1, Y0, Y1, M0, M1, 16)
            ty.add(ok, st, str(d["tag"][q]), r, o, (X0, X1, Y0, Y1, M0, M1))
        say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
        tot.append(ty)
        t = time.time()
        d = g[f"FI|{ie}"]
        k = int(scalar(d["k"]))
        ty = Tally(f"F entry {ie} (I) chart {NAMES[k]}, of {int(scalar(d['nproved']))} leaves in {int(scalar(d['cells']))} root cells")

        def testI(X0, X1, Y0, Y1, M, k=k):
            return W_box(geo_for("1", "1", masskey(M)), k, X0, X1, Y0, Y1) > 0
        for q in range(d["X0"].size):
            X0, X1, Y0, Y1, M0, M1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
            Wb = W_box(geo_for("1", "1", (M0, M1)), k, X0, X1, Y0, Y1)
            r, o = ratio_overlap(Wb, d["Qlo"][q], d["Qhi"][q])
            ok, st = confirm(testI, X0, X1, Y0, Y1, M0, M1, 16)
            ty.add(ok, st, str(d["tag"][q]), r, o, (X0, X1, Y0, Y1, M0, M1))
        say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
        tot.append(ty)
    return tot


def run_G():
    say("== Stage G (band [m*, 0.567]): centre Hessian on B0, (II') with kreq = 0 off B0, (I)")
    g = npz("G")
    tot = []
    bdir = os.path.join(CERT, "band")
    man = json.load(open(os.path.join(bdir, "manifest.json"), encoding="utf-8"))
    tau = load_tau(os.path.join(bdir, man["entry"]["tau"]))
    t = time.time()
    d = g["Gc"]
    ty = Tally(f"G centre box B0: Hess_zeta T negative definite and tau_u > 0, of {int(scalar(d['nproved']))} pieces")
    rat = {k: [] for k in ("Txx", "Txy", "Tyy", "det", "tu")}
    worst = dict(Txx=-np.inf, Tyy=-np.inf, det=np.inf)

    def testH(X0, X1, Y0, Y1, M):
        return hess_ok(hess_box(geo_for("1", "1", masskey(M)), tau, X0, X1, Y0, Y1))
    for q in range(d["X0"].size):
        X0, X1, Y0, Y1, M0, M1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
        H = hess_box(geo_for("1", "1", (M0, M1)), tau, X0, X1, Y0, Y1)
        ovs = []
        for k2 in rat:
            r, o = ratio_overlap(H[k2], d[f"{k2}lo"][q], d[f"{k2}hi"][q])
            if r is not None:
                rat[k2].append(r)
                ovs.append(o)
        worst["Txx"] = max(worst["Txx"], float(H["Txx"].upper()))
        worst["Tyy"] = max(worst["Tyy"], float(H["Tyy"].upper()))
        worst["det"] = min(worst["det"], float(H["det"].lower()))
        ok, st = confirm(testH, X0, X1, Y0, Y1, M0, M1, 6)
        ty.add(ok, st, str(d["tag"][q]), float(np.median([rat[k2][-1] for k2 in rat])), all(ovs))
    say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
    say("    per entry width ratio Arb/numpy, median: " + ", ".join(f"{k2} {np.median(v):.3f}" for k2, v in rat.items())
        + f"; Arb bounds on the sampled pieces: T_xixi <= {worst['Txx']:.4f}, T_etaeta <= {worst['Tyy']:.4f}, "
        f"det >= {worst['det']:.4f}")
    tot.append(ty)
    t = time.time()
    d = g["G"]
    test = B_test(lambda M: geo_for("1", "1", masskey(M)), tau, float(scalar(d["kreq"])))
    ty = Tally(f"G (II') off B0, kreq {float(scalar(d['kreq']))}, of {int(scalar(d['nproved']))} proved leaves")
    for q in range(d["X0"].size):
        X0, X1, Y0, Y1, M0, M1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
        T, tu, nrm = T_box(geo_for("1", "1", (M0, M1)), tau, X0, X1, Y0, Y1)
        r, o = ratio_overlap(T, d["Tlo"][q], d["Thi"][q])
        ok, st = confirm(test, X0, X1, Y0, Y1, M0, M1, 16)
        ty.add(ok, st, str(d["tag"][q]), r, o, (X0, X1, Y0, Y1, M0, M1))
    say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
    tot.append(ty)
    for key in sorted(k for k in g if k.startswith("GI|")):
        t = time.time()
        k = int(key.split("|")[1])
        d = g[key]
        ty = Tally(f"G (I) chart {NAMES[k]}, of {int(scalar(d['nproved']))} proved leaves")

        def testI(X0, X1, Y0, Y1, M, k=k):
            return W_box(geo_for("1", "1", masskey(M)), k, X0, X1, Y0, Y1) > 0
        for q in range(d["X0"].size):
            X0, X1, Y0, Y1, M0, M1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
            Wb = W_box(geo_for("1", "1", (M0, M1)), k, X0, X1, Y0, Y1)
            r, o = ratio_overlap(Wb, d["Qlo"][q], d["Qhi"][q])
            ok, st = confirm(testI, X0, X1, Y0, Y1, M0, M1, 16)
            ty.add(ok, st, str(d["tag"][q]), r, o, (X0, X1, Y0, Y1, M0, M1))
        say("  " + ty.line() + f" ({time.time() - t:.1f} s)")
        tot.append(ty)
    return tot


def self_tests():
    say("== Self-tests of the re-implemented formulas at random points (Arb, no interval checker involved)")
    rnd = random.Random(7)
    worst = dict(r2=0.0, T=0.0, tu=0.0, N=0.0, K=0.0, T0=0.0)
    for tag in TRIPLES + ["1_1_0.56639", "1_1_3.0"]:
        geo = Geometry(*tag.split("_"))
        m1, m2, m3 = geo.m
        for _ in range(5):
            q1 = (arb(rnd.uniform(-1, 1)), arb(rnd.uniform(-1, 1)))
            q2 = (arb(rnd.uniform(-1, 1)), arb(rnd.uniform(-1, 1)))
            q3 = (arb(rnd.uniform(-1, 1)), arb(rnd.uniform(-1, 1)))
            qs = [q1, q2, q3]
            G0 = ((m1 * q1[0] + m2 * q2[0] + m3 * q3[0]) / geo.M, (m1 * q1[1] + m2 * q2[1] + m3 * q3[1]) / geo.M)
            qs = [(q[0] - G0[0], q[1] - G0[1]) for q in qs]
            I = sum((mm * (q[0] * q[0] + q[1] * q[1]) for mm, q in zip(geo.m, qs)), ZERO)
            sc = I.sqrt()
            qs = [(q[0] / sc, q[1] / sc) for q in qs]
            z1 = tuple(geo.mu12.sqrt() * (qs[1][i] - qs[0][i]) for i in range(2))
            c12 = tuple((m1 * qs[0][i] + m2 * qs[1][i]) / (m1 + m2) for i in range(2))
            z2 = tuple(geo.mu3.sqrt() * (qs[2][i] - c12[i]) for i in range(2))
            w1 = z1[0] ** 2 + z1[1] ** 2 - z2[0] ** 2 - z2[1] ** 2
            w2 = 2 * (z1[0] * z2[0] + z1[1] * z2[1])
            for p, (i, j) in enumerate(((0, 1), (0, 2), (1, 2))):
                direct = (qs[i][0] - qs[j][0]) ** 2 + (qs[i][1] - qs[j][1]) ** 2
                aff = geo.r2_of_w(p, w1, w2)
                worst["r2"] = max(worst["r2"], abs(float((direct - aff).mid())))
                assert direct.overlaps(aff)
        tau = load_tau(os.path.join(CERT, f"barrier_{tag}.json")) if tag in TRIPLES else \
            load_tau(os.path.join(CERT, "band", "B1.json"))
        for _ in range(6):
            x, y = arb(rnd.uniform(-0.9, 0.9)), arb(rnd.uniform(0.05, 0.9))
            T, tu, _, _ = T_series(geo, tau, x, y, 0)
            xi, eta = TS.var(2, x, 0), TS.var(2, y, 1)
            ta = tau_series(tau, xi, eta)
            U, s, inv = geo.U_full(0, xi, eta)
            phi = (U * 2).log() * (ONE / 2) - (1 + s).log()
            tx, ty_ = ta.co(1, 0), ta.co(0, 1)
            txx, txy, tyy = ta.co(2, 0) * 2, ta.co(1, 1), ta.co(0, 2) * 2
            vx, vy = -ty_, tx
            hE = txx * vx * vx + 2 * txy * vx * vy + tyy * vy * vy
            gp = phi.co(1, 0) * tx + phi.co(0, 1) * ty_
            sv = x * x + y * y
            Tdir = sv * (hE + (vx * vx + vy * vy) * gp)
            tudir = -(x * tx + y * ty_)
            worst["T"] = max(worst["T"], abs(float((Tdir - T.v()).mid())))
            worst["tu"] = max(worst["tu"], abs(float((tudir - tu.v()).mid())))
            assert Tdir.overlaps(T.v()) and tudir.overlaps(tu.v())
            for k in range(3):
                Fk = geo.F_chart(k, xi, eta)
                Uk, sk, _ = geo.U_full(k, xi, eta)
                phk = (Uk * 2).log() * (ONE / 2) - (1 + sk).log()
                Kdir = -(phk.co(0, 0) * (-2)).exp() * (phk.co(2, 0) * 2 + phk.co(0, 2) * 2)
                Wv = Fk.v() * (Fk.co(2, 0) * 2 + Fk.co(0, 2) * 2) - Fk.co(1, 0) ** 2 - Fk.co(0, 1) ** 2
                Kw = -(sv * Wv) / (4 * Fk.v() ** 3)
                worst["K"] = max(worst["K"], abs(float((Kdir - Kw).mid())))
                assert Kdir.overlaps(Kw)
                data = json.load(open(os.path.join(CERT, f"stutter_{tag}.json"), encoding="utf-8")) \
                    if tag in TRIPLES else None
                arcs = data["arcs"] if data else [dict(points=["C12", "C13"], avoid="C23")]
                for arc in arcs:
                    st = arc_setup(geo, k, arc)
                    a, b = st["a"], st["b"]
                    ReP = x * x - y * y - (a + b) * x + a * b
                    Ndir = 2 + phk.co(1, 0) * (2 * x - a - b) - phk.co(0, 1) / y * ReP
                    Nc = N_box(geo, k, st, x, y) * st["sigma"]
                    if not st["cen"]:
                        Nc = Nc / sv
                    worst["N"] = max(worst["N"], abs(float((Ndir - Nc).mid())))
                    assert Ndir.overlaps(Nc)
        mm = geo.m[2]
        T0, _, _, _ = T_series(geo, tau, ZERO, ZERO, 1)
        exact = -(8 * mm * mm - mm - 2) / (mm + 2)
        if tag.startswith("1_1_"):
            worst["T0"] = max(worst["T0"], abs(float((T0.v() - exact).mid())))
            assert T0.v().overlaps(exact)
            assert T0.co(1, 0).contains(0) and T0.co(0, 1).contains(0)
    say(f"  r_ij^2 = alpha + beta.w (Jacobi/Hopf, from random body positions) vs direct |q_i - q_j|^2: max |diff| "
        f"{worst['r2']:.2e}, balls overlap: True")
    say(f"  T of eq. (T) (operators E, Theta on Taylor jets) vs s Hess_g tau(v,v) by the conformal Hessian formula "
        f"with phi = log(2U)/2 - log(1+s), U from all three r_ij^2 (no F, no Psi): max |diff| {worst['T']:.2e}; "
        f"tau_u vs -E tau: {worst['tu']:.2e}")
    say(f"  K = -e^(-2 phi) Lap phi vs -s Q / (4 F^3) in every chart: max |diff| {worst['K']:.2e}")
    say(f"  closed form of N (weights lambda_k) vs N = 2 + phi_xi (2 xi - a - b) - phi_eta Re Pi / eta in every chart and "
        f"arc: max |diff| {worst['N']:.2e}")
    say(f"  masses (1,1,m): T(0) = -(8m^2 - m - 2)/(m + 2) (Lemma centre11 (i)) and grad T(0) = 0 (ii) at the five "
        f"triples' and m = 0.56639, 3.0: max |diff| {worst['T0']:.2e}")


def find_violation(viol, X0, X1, Y0, Y1, maxdepth=5):
    frontier = [(X0, X1, Y0, Y1, 0)]
    while frontier:
        X0, X1, Y0, Y1, d = frontier.pop(0)
        if viol(X0, X1, Y0, Y1):
            return (X0, X1, Y0, Y1, d)
        if d < maxdepth:
            xm, ym = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
            frontier += [(X0, xm, Y0, ym, d + 1), (xm, X1, Y0, ym, d + 1), (X0, xm, ym, Y1, d + 1),
                         (xm, X1, ym, Y1, d + 1)]
    return None


def mutation_box(name, tau, geo, bx, num, M=(0.0, 0.0)):
    test = B_test(lambda MM: geo, tau, 0.0)
    acc, _ = confirm(test, *bx, M[0], M[1], 6)
    t0 = arb(tau["t0"])

    def viol(X0, X1, Y0, Y1):
        T, tu, _ = T_box(geo, tau, X0, X1, Y0, Y1)
        return (T > 0 or tu < 0) and tau_box(tau, ball(X0, X1), ball(Y0, Y1)) >= t0
    T, _, _ = T_box(geo, tau, *bx)
    v = find_violation(viol, *bx)
    good = (not acc) and v is not None
    vt = ""
    if v is not None:
        Tv, tuv, _ = T_box(geo, tau, *v[:4])
        tv = tau_box(tau, ball(v[0], v[1]), ball(v[2], v[3]))
        vt = (f"; certified violation on the sub-box [{v[0]:.6f}, {v[1]:.6f}] x [{v[2]:.6f}, {v[3]:.6f}] (depth {v[4]}): "
              f"T in [{float(Tv.lower()):+.4e}, {float(Tv.upper()):+.4e}], tau - t0 >= {float((tv - t0).lower()):+.3e}")
    say(f"    {name}, box [{bx[0]:.6f}, {bx[1]:.6f}] x [{bx[2]:.6f}, {bx[3]:.6f}]: Arb T over the whole box in "
        f"[{float(T.lower()):+.4e}, {float(T.upper()):+.4e}] (numpy {num}); acceptance T < 0, tau_u > 0 confirmed with "
        f"subdivision to depth 6: {acc}{vt} -> {'REJECTED' if good else 'NOT REJECTED'}")
    return good


def box_from_centre(Q, n0, cx, cy, side):
    x0, x1, y0, y1 = Q
    gx, gy = np.linspace(x0, x1, n0 + 1), np.linspace(y0, y1, n0 + 1)
    dlev = int(round(np.log2((x1 - x0) / n0 / side)))
    out = []
    for g, c in ((gx, cx), (gy, cy)):
        h = (g[-1] - g[0]) / n0 / 2 ** dlev
        idx = int(np.floor((c - g[0]) / h))
        root = idx >> dlev
        lo, hi = g[root], g[root + 1]
        for lev in range(dlev):
            bit = (idx >> (dlev - 1 - lev)) & 1
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if bit else (lo, mid)
        out += [float(lo), float(hi)]
    return out


def controls():
    say("== Negative controls (each must FAIL in Arb, with a certified sign violation)")
    res = []
    tag = "1_1_2"
    tau = load_tau(os.path.join(CERT, f"barrier_{tag}.json"))
    tau0 = dict(tau, coef=[ZERO for _ in tau["coef"]])
    geo = Geometry(*tag.split("_"))
    d = npz("B")[f"B|{tag}"]
    test = B_test(lambda M: geo, tau0, tau["kreq"])
    npass = ncert = 0
    lim = arb("1.12") ** 2
    for q in range(d["X0"].size):
        X0, X1, Y0, Y1 = (float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1"))
        ok, _ = confirm(test, X0, X1, Y0, Y1, 0.0, 0.0, 3)
        T, tu, _ = T_box(geo, tau0, X0, X1, Y0, Y1)
        npass += ok
        inside = bool(max(X0 * X0, X1 * X1) + max(Y0 * Y0, Y1 * Y1) < lim)
        ncert += bool(T > 0) and inside
    good = npass < d["X0"].size and ncert > 0
    say(f"  c1 corrupted tau at (1,1,2): P = 0 (round circles, sigma_0 the circle |zeta| = 1.12 as in the paper's "
        f"source-checker control) on the {d['X0'].size} sampled (II') boxes: Arb confirms the acceptance on {npass}, "
        f"certifies T > 0 on {ncert} boxes inside the disc |zeta| < 1.12 -> {'REJECTED' if good else 'NOT REJECTED'}")
    res.append(good)
    taup = dict(tau, coef=[c * arb("1.01") if mm == (2, 0) else c for c, mm in zip(tau["coef"], tau["mons"])])
    taup["coef"] = [c + (arb("0.3") if mm == (0, 2) else 0) for c, mm in zip(taup["coef"], tau["mons"])]
    test = B_test(lambda M: geo, taup, tau["kreq"])
    npass = nviol = 0
    for q in range(d["X0"].size):
        bx = [float(d[c][q]) for c in ("X0", "X1", "Y0", "Y1")]
        npass += confirm(test, *bx, 0.0, 0.0, 3)[0]
        T, tu, _ = T_box(geo, taup, *bx)
        nviol += bool((T > 0 or tu < 0) and tau_box(taup, ball(bx[0], bx[1]), ball(bx[2], bx[3])) >= tau["t0"])
    good = npass < d["X0"].size and nviol > 0
    say(f"  c2 corrupted tau at (1,1,2): coefficient of eta^2 raised by 0.3 (and of xi^2 by 1%): Arb confirms the "
        f"acceptance on {npass} of {d['X0'].size} sampled boxes; certified violations (T > 0 or tau_u < 0 on a box with "
        f"tau >= t0) on {nviol} -> {'REJECTED' if good else 'NOT REJECTED'}")
    res.append(good)
    bdir = os.path.join(CERT, "band")
    taub = load_tau(os.path.join(bdir, "B1.json"))
    gc = npz("G")["Gc"]
    tb = dict(taub, coef=[c + (arb("0.3") if mm == (2, 0) else 0) for c, mm in zip(taub["coef"], taub["mons"])])
    nok = 0
    for q in range(gc["X0"].size):
        X0, X1, Y0, Y1, M0, M1 = (float(gc[c][q]) for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
        nok += hess_ok(hess_box(geo_for("1", "1", (M0, M1)), tb, X0, X1, Y0, Y1))
    good = nok < gc["X0"].size
    say(f"  c3 corrupted tau at the band (own corruption, same as mutation g1): p20 + 0.3 in B1.json: Hessian test "
        f"passes on {nok} of {gc['X0'].size} sampled B0 pieces -> {'REJECTED' if good else 'NOT REJECTED'}")
    res.append(good)
    st = dict(arc_setup(Geometry(*tag.split("_")), 1, dict(points=["C12", "C13"], avoid="C23")))
    st["sigma"] = -st["sigma"]
    dE = npz("E")[f"E|{tag}|0|0|1"]
    nneg = sum(bool(N_box(geo, 1, st, ball(dE["X0"][q], dE["X1"][q]), ball(dE["Y0"][q], dE["Y1"][q])) < 0)
               for q in range(dE["X0"].size))
    good = nneg == dE["X0"].size
    say(f"  c4 stutter family with the wrong side (sigma flipped, arc C12-C13 of (1,1,2), chart C13): N certified "
        f"negative on {nneg} of {dE['X0'].size} boxes -> {'REJECTED' if good else 'NOT REJECTED'}")
    res.append(good)
    say("  failing-mutation boxes (box and mass from the checker's own counterexample, mutated certificate):")
    m1c = load_tau(os.path.join(MUT, "certificates", "m1_coef_perturbed", "barrier_1_0.5_0.45.json"))
    res.append(mutation_box("m1 (one coefficient perturbed, (1,0.5,0.45))", m1c, Geometry("1", "0.5", "0.45"),
                            box_from_centre(m1c["Q"], 64, -0.698633, -0.523633, 0.00273), "[+1.1468e-02, +2.7778e-02]"))
    m6c = load_tau(os.path.join(MUT, "certificates", "m6_pole_term_removed", "barrier_1_0.2_0.19.json"))
    res.append(mutation_box("m6 (pole terms removed, (1,0.2,0.19))", m6c, Geometry("1", "0.2", "0.19"),
                            box_from_centre(m6c["Q"], 64, -0.394473, -0.513086, 0.012), "[+3.1910e-02, +5.2230e-01]"))
    f4 = load_tau(os.path.join(MUT, "family", "certificates", "f4_tau_corrupted", "A057.json"))
    res.append(mutation_box("f4 (eta^2 coefficient of A057 times 1.3, m in [0.567, 0.568])", f4,
                            geo_for("1", "1", (0.567, 0.5680000000000001)),
                            box_from_centre((-1.6, 1.6, -2.0, 2.0), 64, -0.43749999999999994, -1.046875, 0.025),
                            "[+2.2177e-02, +1.1713e+00]", (0.567, 0.5680000000000001)))
    a057 = load_tau(os.path.join(CERT, "family", "A057.json"))
    res.append(mutation_box("f6 (manifest reaching below m*; A057 at the mid mass 0.566 of the failing piece)", a057,
                            geo_for("1", "1", 0.5660000000000001),
                            box_from_centre((-1.6, 1.6, -2.0, 2.0), 64, 0.0031250000000000028, -0.12109375, 0.00625),
                            "[+2.7795e-04, +1.2104e-03] at m = 0.566"))
    for name, path, pt, num in (("g1", os.path.join(MUT, "band", "certificates", "g1_p20_plus_0.3", "B1.json"),
                                 (-0.025000000000000022, -0.03125), "T_etaeta +0.3211, det -0.6706"),
                                ("g2", os.path.join(MUT, "band", "certificates", "g2_A057", "A057.json"),
                                 (-0.03750000000000003, 0.015625), "T_etaeta +0.0165, det -0.0273")):
        tg = load_tau(path)
        H = hess_box(geo_for("1", "1", 0.566695), tg, pt[0], pt[0], pt[1], pt[1])
        good = hess_refuted(H)
        say(f"    {name}: point {pt}, mass 0.566695: Arb T_xixi [{float(H['Txx'].lower()):+.4f}, "
            f"{float(H['Txx'].upper()):+.4f}], T_etaeta [{float(H['Tyy'].lower()):+.4f}, {float(H['Tyy'].upper()):+.4f}]"
            f", det [{float(H['det'].lower()):+.4f}, {float(H['det'].upper()):+.4f}] (numpy {num}) -> "
            f"{'not negative definite, certified: REJECTED' if good else 'NOT REJECTED'}")
        res.append(good)
    return res


def main():
    ctx.prec = PREC
    stages = sys.argv[1] if len(sys.argv) > 1 else "SBCEFGX"
    say(f"Arb cross-check of the waist certificate: python-flint {flint.__version__} (pinned {FLINT_PIN}), "
        f"Arb precision {ctx.prec} bits, python {platform.python_version()}, numpy {np.__version__} (file I/O only), "
        f"{platform.platform()}; stages {stages}")
    if flint.__version__ != FLINT_PIN:
        say(f"WARNING: python-flint {flint.__version__} is not the pinned {FLINT_PIN}")
    allt = []
    ctl = []
    for s in stages:
        t = time.time()
        if s == "S":
            self_tests()
        elif s == "B":
            allt += run_B()
        elif s == "C":
            allt += run_C()
        elif s == "E":
            allt += run_E()
        elif s == "F":
            allt += run_F()
        elif s == "G":
            allt += run_G()
        elif s == "X":
            ctl = controls()
        say(f"   ({s} done in {time.time() - t:.1f} s)")
    n = sum(t.n for t in allt)
    nf = sum(t.fail for t in allt)
    nob = sum(t.overlap_bad for t in allt)
    for t in allt:
        for f in t.fails[:3]:
            say(f"  FAILURE in {t.name}: {f}")
    say(f"SUMMARY: {n} sampled accepted boxes in {len(allt)} groups; Arb confirms {n - nf}, failures {nf}; numpy/Arb "
        f"enclosures disjoint on {nob}; negative controls rejected {sum(ctl)} of {len(ctl)}; "
        f"total {time.time() - T_START:.1f} s")
    say("ARB CROSSCHECK " + ("PASS" if nf == 0 and nob == 0 and all(ctl) else "FAIL"))


if __name__ == "__main__":
    main()
