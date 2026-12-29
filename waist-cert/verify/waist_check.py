import hashlib
import inspect
import json
import math
import os
import platform
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
INF = np.inf
NAMES = ["C12", "C13", "C23"]
PAPER_TRIPLES = [("1", "1", "0.57"), ("1", "1", "0.6"), ("1", "1", "2"), ("1", "0.5", "0.45"), ("1", "0.2", "0.19")]
B_SEARCH = dict(n0=64, maxdepth=16, max_rest=3_000_000)
C_SEARCH = dict(n0=64, maxdepth=14, max_rest=400_000)
RING_N = 4096
CODE_DISCARDED, CODE_PROVED, CODE_OPEN, CODE_OUTSIDE, CODE_IN_D = 0, 1, 2, 3, 4


class CertError(Exception):
    pass


def _down(x):
    return np.nextafter(x, -INF)


def _up(x):
    return np.nextafter(x, INF)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, float)
        self.hi = np.asarray(lo if hi is None else hi, float)

    @staticmethod
    def dec(x):
        return Iv(_down(float(x)), _up(float(x)))

    def __add__(self, o):
        o = _iv(o)
        return Iv(_down(self.lo + o.lo), _up(self.hi + o.hi))

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        o = _iv(o)
        return Iv(_down(self.lo - o.hi), _up(self.hi - o.lo))

    def __rsub__(self, o):
        return _iv(o) - self

    def __mul__(self, o):
        o = _iv(o)
        p = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return Iv(_down(np.minimum.reduce(p)), _up(np.maximum.reduce(p)))

    __rmul__ = __mul__

    def recip(self):
        bad = (self.lo <= 0) & (self.hi >= 0)
        lo = np.where(bad, -INF, _down(1.0 / np.where(bad, 1.0, self.hi)))
        hi = np.where(bad, INF, _up(1.0 / np.where(bad, 1.0, self.lo)))
        return Iv(lo, hi)

    def __truediv__(self, o):
        return self * _iv(o).recip()

    def __rtruediv__(self, o):
        return _iv(o) * self.recip()

    def sq(self):
        a, b = self.lo * self.lo, self.hi * self.hi
        zero = (self.lo <= 0) & (self.hi >= 0)
        return Iv(np.where(zero, 0.0, _down(np.minimum(a, b))), _up(np.maximum(a, b)))

    def sqrt(self):
        return Iv(_down(np.sqrt(np.maximum(self.lo, 0.0))), _up(np.sqrt(self.hi)))

    def strictly_pos(self):
        return bool(np.all(self.lo > 0))

    def strictly_neg(self):
        return bool(np.all(self.hi < 0))

    def f(self):
        return (float(np.min(self.lo)), float(np.max(self.hi)))


def _iv(x):
    return x if isinstance(x, Iv) else Iv(x)


LN2 = Iv.dec(0.6931471805599453)


def _log_point(a):
    pos = a > 0
    mant, ex = np.frexp(np.where(pos, a, 1.0))
    mant, ex = 2.0 * mant, ex - 1.0
    z = (Iv(mant) - 1.0) / (Iv(mant) + 1.0)
    z2 = z.sq()
    term, s = z, z
    for n in range(1, 24):
        term = term * z2
        s = s + term / Iv(float(2 * n + 1))
    tail_hi = _up(_up(term.hi * z2.hi) / _down(2 * 24 + 1.0) / _down(1.0 - z2.hi))
    s = Iv(s.lo, _up(s.hi + tail_hi))
    out = s * 2.0 + LN2 * Iv(ex)
    return Iv(np.where(pos, out.lo, -INF), np.where(pos, out.hi, -INF))


def iv_log(x):
    return Iv(_log_point(x.lo).lo, _log_point(x.hi).hi)


class Jet:
    __slots__ = ("v", "x", "y", "xx", "xy", "yy")

    def __init__(self, v, x, y, xx, xy, yy):
        self.v, self.x, self.y, self.xx, self.xy, self.yy = v, x, y, xx, xy, yy

    def __add__(self, o):
        if not isinstance(o, Jet):
            return Jet(self.v + o, self.x, self.y, self.xx, self.xy, self.yy)
        return Jet(self.v + o.v, self.x + o.x, self.y + o.y, self.xx + o.xx, self.xy + o.xy, self.yy + o.yy)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.x, -self.y, -self.xx, -self.xy, -self.yy)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            o = _iv(o)
            return Jet(self.v * o, self.x * o, self.y * o, self.xx * o, self.xy * o, self.yy * o)
        f, g = self, o
        return Jet(f.v * g.v, f.x * g.v + f.v * g.x, f.y * g.v + f.v * g.y,
                   f.xx * g.v + 2.0 * (f.x * g.x) + f.v * g.xx,
                   f.xy * g.v + f.x * g.y + f.y * g.x + f.v * g.xy,
                   f.yy * g.v + 2.0 * (f.y * g.y) + f.v * g.yy)

    __rmul__ = __mul__

    def recip(self):
        h = self.v.recip()
        h2 = h.sq()
        h3 = h2 * h
        return Jet(h, -(self.x * h2), -(self.y * h2),
                   2.0 * (self.x.sq() * h3) - self.xx * h2,
                   2.0 * (self.x * self.y * h3) - self.xy * h2,
                   2.0 * (self.y.sq() * h3) - self.yy * h2)


class D1:
    __slots__ = ("v", "gx", "gy")

    def __init__(self, v, gx, gy):
        self.v, self.gx, self.gy = v, gx, gy

    def __add__(self, o):
        if isinstance(o, D1):
            return D1(self.v + o.v, self.gx + o.gx, self.gy + o.gy)
        return D1(self.v + o, self.gx, self.gy)

    __radd__ = __add__

    def __neg__(self):
        return D1(-self.v, -self.gx, -self.gy)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, D1):
            return D1(self.v * o.v, self.gx * o.v + self.v * o.gx, self.gy * o.v + self.v * o.gy)
        o = _iv(o)
        return D1(self.v * o, self.gx * o, self.gy * o)

    __rmul__ = __mul__

    def sq(self):
        return D1(self.v.sq(), 2.0 * (self.v * self.gx), 2.0 * (self.v * self.gy))

    def recip(self):
        h = self.v.recip()
        h2 = h.sq()
        return D1(h, -(self.gx * h2), -(self.gy * h2))


def masses_iv(m):
    return tuple(Iv(_down(float(x[0])), _up(float(x[1]))) if isinstance(x, tuple) else Iv.dec(x) for x in m)


def coeffs(m):
    m1, m2, m3 = masses_iv(m)
    M12 = m1 + m2
    M = M12 + m3
    mu12 = m1 * m2 / M12
    mu3 = m3 * M12 / M
    A = mu3.sqrt().recip()
    s12 = mu12.sqrt()
    out = [(m1 * m2, (2.0 * mu12).recip(), ((2.0 * mu12).recip(), Iv(0.0)))]
    for c, B in ((m1 * m3, m2 / (M12 * s12)), (m2 * m3, -(m1 / (M12 * s12)))):
        out.append((c, (A.sq() + B.sq()) * 0.5, ((B.sq() - A.sq()) * 0.5, A * B)))
    return out


def frames(co):
    out = []
    for k, (_, a, b) in enumerate(co):
        if k == 0:
            c = (Iv(-1.0), Iv(0.0))
        else:
            nb = (b[0].sq() + b[1].sq()).sqrt()
            c = (-(b[0] / nb), -(b[1] / nb))
        out.append((c, (-c[1], c[0])))
    return out


def base_jets(X0, X1, Y0, Y1):
    shape = X0.shape
    z, o = Iv(np.zeros(shape)), Iv(np.ones(shape))
    xi = Jet(Iv(X0, X1), o, z, z, z, z)
    eta = Jet(Iv(Y0, Y1), z, o, z, z, z)
    return xi, eta, z


def chart_w_V(co, fr, k, xi, eta):
    r2 = Jet(xi.v.sq() + eta.v.sq(), 2.0 * xi.v, 2.0 * eta.v, Iv(np.full(xi.v.lo.shape, 2.0)), xi.xy,
             Iv(np.full(xi.v.lo.shape, 2.0)))
    inv = (r2 + 1.0).recip()
    (c0, c1), (e10, e11) = fr[k]
    one_m = 1.0 - r2
    w0 = (2.0 * xi * e10 + one_m * c0) * inv
    w1 = (2.0 * xi * e11 + one_m * c1) * inv
    w2 = 2.0 * eta * inv
    V = None
    for p, (cp, ap, bp) in enumerate(co):
        if p == k:
            continue
        t = (w0 * bp[0] + w1 * bp[1] + ap).recip() * cp
        V = t if V is None else V + t
    return r2, inv, (w0, w1, w2), V


def _powers(b, n):
    out = [Iv(np.ones(b.lo.shape))]
    s = b.sq()
    for e in range(1, n + 1):
        out.append(b if e == 1 else (out[e - 2] * s if e % 2 == 0 else out[e - 1] * b))
    return out


def _is_rational(tau):
    return len(tau["monomials"][0]) == 3


def _pole_s(tau, X, Y):
    Xs = X - Iv(float(tau["pole"]))
    return Xs, (Xs.sq() + Y.sq()).recip()


def P_value(tau, X, Y):
    mons = tau["monomials"]
    XP, YP = _powers(X, max(mm[0] for mm in mons)), _powers(Y, max(mm[1] for mm in mons))
    if _is_rational(tau):
        _, sv = _pole_s(tau, X, Y)
        SP = _powers(sv, max(mm[2] for mm in mons))
    P = None
    for c, mm in zip(tau["coef"], mons):
        t = XP[mm[0]] * YP[mm[1]]
        if len(mm) == 3 and mm[2] > 0:
            t = t * SP[mm[2]]
        t = t * Iv(float(c))
        P = t if P is None else P + t
    return P


def tau_value(tau, X, Y):
    r2 = X.sq() + Y.sq()
    lg = iv_log(r2)
    return Iv(-lg.hi * 0.5, -lg.lo * 0.5) + r2 * P_value(tau, X, Y)


def _leibniz(f, g, order):
    out = {}
    for a in range(order + 1):
        for b in range(order + 1 - a):
            acc = None
            for i in range(a + 1):
                for j in range(b + 1):
                    t = (f[(i, j)] * g[(a - i, b - j)]) * float(math.comb(a, i) * math.comb(b, j))
                    acc = t if acc is None else acc + t
            out[(a, b)] = acc
    return out


def _s_jet(tau, X, Y, order):
    Xs, s = _pole_s(tau, X, Y)
    s2 = s.sq()
    s3 = s2 * s
    s4 = s2.sq()
    j = {(0, 0): s}
    if order >= 1:
        j[(1, 0)] = -(2.0 * (Xs * s2))
        j[(0, 1)] = -(2.0 * (Y * s2))
    if order >= 2:
        j[(2, 0)] = 8.0 * (Xs.sq() * s3) - 2.0 * s2
        j[(1, 1)] = 8.0 * (Xs * Y * s3)
        j[(0, 2)] = 8.0 * (Y.sq() * s3) - 2.0 * s2
    if order >= 3:
        j[(3, 0)] = 24.0 * (Xs * s3) - 48.0 * (Xs.sq() * Xs * s4)
        j[(2, 1)] = 8.0 * (Y * s3) - 48.0 * (Xs.sq() * Y * s4)
        j[(1, 2)] = 8.0 * (Xs * s3) - 48.0 * (Xs * Y.sq() * s4)
        j[(0, 3)] = 24.0 * (Y * s3) - 48.0 * (Y.sq() * Y * s4)
    return j


def poly_derivs(tau, X, Y, order):
    mons = tau["monomials"]
    XP, YP = _powers(X, max(mm[0] for mm in mons)), _powers(Y, max(mm[1] for mm in mons))
    zero = Iv(np.zeros(X.lo.shape))
    kmax = max(mm[2] for mm in mons) if _is_rational(tau) else 0
    groups = {}
    for c, mm in zip(tau["coef"], mons):
        groups.setdefault(mm[2] if len(mm) == 3 else 0, []).append((float(c), mm[0], mm[1]))
    polys = {}
    for k, terms in groups.items():
        pd = {}
        for da in range(order + 1):
            for db in range(order + 1 - da):
                acc = zero
                for c, i, j in terms:
                    if i < da or j < db:
                        continue
                    f = math.factorial(i) // math.factorial(i - da) * (math.factorial(j) // math.factorial(j - db))
                    acc = acc + (XP[i - da] * YP[j - db]) * (Iv(c) * Iv(float(f)))
                pd[(da, db)] = acc
        polys[k] = pd
    if kmax == 0:
        return polys[0]
    sj = _s_jet(tau, X, Y, order)
    spow = {1: sj}
    for k in range(2, kmax + 1):
        spow[k] = _leibniz(spow[k - 1], sj, order)
    out = None
    for k, pd in polys.items():
        term = pd if k == 0 else _leibniz(pd, spow[k], order)
        out = term if out is None else {key: out[key] + term[key] for key in out}
    return out


def T_formula(x, y, p, px, py, pxx, pxy, pyy, Vv, Vx, Vy, c12, a12):
    r2 = x.sq() + y.sq()
    q = r2 + 1.0
    iq = q.recip()
    iq2 = iq.sq()
    F = iq * (c12 / (2.0 * a12)) + Vv * r2 * iq2
    Psi = (x * Vx + y * Vy + 2.0 * (Vv * (1.0 - r2) * iq) - c12 / a12) * iq2
    Psic = (x * Vy - y * Vx) * iq2
    iF = F.recip() * 0.5
    pu = -(Psi * iF)
    pc = Psic * iF
    EP = x * px + y * py
    AP = x * py - y * px
    xy = x * y
    E2P = x.sq() * pxx + 2.0 * (xy * pxy) + y.sq() * pyy + EP
    A2P = y.sq() * pxx - 2.0 * (xy * pxy) + x.sq() * pyy - EP
    EAP = AP + xy * (pyy - pxx) + (x.sq() - y.sq()) * pxy
    huu = 4.0 * p + 4.0 * EP + E2P
    huc = -(2.0 * AP + EAP)
    hcc = A2P
    hc = r2 * AP
    tu = 1.0 - r2 * (2.0 * p + EP)
    T = huu * hc.sq() - 2.0 * (huc * tu * hc) + hcc * tu.sq() + (tu.sq() + hc.sq()) * (pu * tu + pc * hc)
    return T, tu, F, hc


def _ingredients(co, fr, tau, X0, X1, Y0, Y1, order):
    xi, eta, _ = base_jets(X0, X1, Y0, Y1)
    _, _, _, Vj = chart_w_V(co, fr, 0, xi, eta)
    return xi.v, eta.v, poly_derivs(tau, xi.v, eta.v, order), Vj


def T_and_tu(co, fr, tau, X0, X1, Y0, Y1):
    c12, a12, _ = co[0]
    cx, cy = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
    x, y, Pd, Vj = _ingredients(co, fr, tau, cx, cx, cy, cy, 2)
    Tc, tuc, _, _ = T_formula(x, y, Pd[(0, 0)], Pd[(1, 0)], Pd[(0, 1)], Pd[(2, 0)], Pd[(1, 1)], Pd[(0, 2)],
                              Vj.v, Vj.x, Vj.y, c12, a12)
    x, y, Pd, Vj = _ingredients(co, fr, tau, X0, X1, Y0, Y1, 3)
    o, z = Iv(np.ones(X0.shape)), Iv(np.zeros(X0.shape))

    def d1(a, b, c):
        return D1(Pd[a], Pd[b], Pd[c])
    Tb, tub, Fb, hcb = T_formula(D1(x, o, z), D1(y, z, o), d1((0, 0), (1, 0), (0, 1)), d1((1, 0), (2, 0), (1, 1)),
                                 d1((0, 1), (1, 1), (0, 2)), d1((2, 0), (3, 0), (2, 1)), d1((1, 1), (2, 1), (1, 2)),
                                 d1((0, 2), (1, 2), (0, 3)), D1(Vj.v, Vj.x, Vj.y), D1(Vj.x, Vj.xx, Vj.xy),
                                 D1(Vj.y, Vj.xy, Vj.yy), c12, a12)
    dX = Iv((Iv(X0) - Iv(cx)).lo, (Iv(X1) - Iv(cx)).hi)
    dY = Iv((Iv(Y0) - Iv(cy)).lo, (Iv(Y1) - Iv(cy)).hi)

    def mv(c, b):
        e = c + b.gx * dX + b.gy * dY
        lo = np.where(np.isnan(e.lo), -INF, e.lo)
        hi = np.where(np.isnan(e.hi), INF, e.hi)
        return Iv(np.maximum(lo, b.v.lo), np.minimum(hi, b.v.hi))
    T = mv(Tc, Tb)
    tu = mv(tuc, tub)
    g2 = tub.v.sq() + hcb.v.sq()
    norm = (Fb.v * 2.0).sqrt() * g2 * g2.sqrt()
    return T, tu, norm


def tau_mv(tau, X0, X1, Y0, Y1):
    naive = tau_value(tau, Iv(X0, X1), Iv(Y0, Y1))
    cx, cy = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
    tc = tau_value(tau, Iv(cx), Iv(cy))
    X, Y = Iv(X0, X1), Iv(Y0, Y1)
    Pd = poly_derivs(tau, X, Y, 1)
    r2 = X.sq() + Y.sq()
    ir2 = r2.recip()
    gx = -(X * ir2) + 2.0 * (X * Pd[(0, 0)]) + r2 * Pd[(1, 0)]
    gy = -(Y * ir2) + 2.0 * (Y * Pd[(0, 0)]) + r2 * Pd[(0, 1)]
    dX = Iv((Iv(X0) - Iv(cx)).lo, (Iv(X1) - Iv(cx)).hi)
    dY = Iv((Iv(Y0) - Iv(cy)).lo, (Iv(Y1) - Iv(cy)).hi)
    e = tc + gx * dX + gy * dY
    fin = np.isfinite(e.lo) & np.isfinite(e.hi) & (r2.lo > 0)
    lo = np.where(fin, np.maximum(e.lo, naive.lo), naive.lo)
    hi = np.where(fin, np.minimum(e.hi, naive.hi), naive.hi)
    return Iv(lo, hi)


def piece_tau_mv(pc, X0, X1, Y0, Y1):
    return tau_mv(pc, X0, X1, Y0, Y1) + Iv(float(pc["shift"]))


def barrier_search(m, tau, Q, kreq, n0, maxdepth, max_rest):
    co = coeffs(m)
    fr = frames(co)
    t0 = float(tau["t0"])
    pcs = tau["pieces"]
    npc = len(pcs)
    x0, x1, y0, y1 = Q
    gx, gy = np.linspace(x0, x1, n0 + 1), np.linspace(y0, y1, n0 + 1)
    X0, Y0 = np.meshgrid(gx[:-1], gy[:-1], indexing="ij")
    X1, Y1 = np.meshgrid(gx[1:], gy[1:], indexing="ij")
    I0, J0 = np.meshgrid(np.arange(n0, dtype=np.int64), np.arange(n0, dtype=np.int64), indexing="ij")
    X0, Y0, X1, Y1, I0, J0 = X0.ravel(), Y0.ravel(), X1.ravel(), Y1.ravel(), I0.ravel(), J0.ravel()
    leaves = []
    proved = discarded = 0
    maxT = maxT_D = -INF
    mink = mink_D = mintu = INF
    worst_at = None
    act_count = [0] * npc
    worst_piece = [(-INF, INF)] * npc
    depth = 0
    failed = None
    counter = []
    per_depth = []
    while X0.size:
        tvs = [piece_tau_mv(pc, X0, X1, Y0, Y1) for pc in pcs]
        tauhi = np.minimum.reduce([tv.hi for tv in tvs])
        taulo_all = np.minimum.reduce([tv.lo for tv in tvs])
        out = tauhi < t0
        discarded += int(out.sum())
        leaves.append((np.full(int(out.sum()), depth, np.uint8), I0[out], J0[out],
                       np.full(int(out.sum()), CODE_DISCARDED, np.uint8)))
        keep = ~out
        X0, X1, Y0, Y1, I0, J0 = X0[keep], X1[keep], Y0[keep], Y1[keep], I0[keep], J0[keep]
        tauhi = tauhi[keep]
        taulo = taulo_all[keep]
        good = np.ones(X0.size, bool)
        Thi = np.full(X0.size, -INF)
        for ip, (pc, tv) in enumerate(zip(pcs, tvs)):
            act = ~(tv.lo[keep] > tauhi)
            others = [tvs[q].lo[keep] for q in range(npc) if q != ip]
            sure = tv.hi[keep] < (np.minimum.reduce(others) if others else np.full(X0.size, INF))
            idx = np.where(act)[0]
            CH = 200000
            for s in range(0, idx.size, CH):
                sl = idx[s:s + CH]
                T, tu, nrm = T_and_tu(co, fr, pc, X0[sl], X1[sl], Y0[sl], Y1[sl])
                gd = (T.hi < 0) & (tu.lo > 0) & (-T.hi >= kreq * nrm.hi)
                good[sl[~gd]] = False
                Thi[sl] = np.where(np.isnan(T.hi), INF, np.maximum(Thi[sl], T.hi))
                bad = sure[sl] & (taulo[sl] >= t0) & ((T.lo > 0) | (tu.hi < 0))
                if bad.any():
                    for q in np.where(bad)[0][:5]:
                        g = sl[q]
                        counter.append((ip, float(0.5 * (X0[g] + X1[g])), float(0.5 * (Y0[g] + Y1[g])),
                                        float(X1[g] - X0[g]), (float(T.lo[q]), float(T.hi[q])),
                                        (float(tu.lo[q]), float(tu.hi[q])), float(taulo[g] - t0)))
                if gd.any():
                    j = int(np.argmax(np.where(gd, T.hi, -INF)))
                    if float(T.hi[j]) > maxT:
                        worst_at = (ip, float(0.5 * (X0[sl][j] + X1[sl][j])), float(0.5 * (Y0[sl][j] + Y1[sl][j])),
                                    float(X1[sl][j] - X0[sl][j]))
                    maxT = max(maxT, float(T.hi[gd].max()))
                    mintu = min(mintu, float(tu.lo[gd].min()))
                    kk = -T.hi[gd] / nrm.hi[gd]
                    mink = min(mink, float(kk.min()))
                    worst_piece[ip] = (max(worst_piece[ip][0], float(T.hi[gd].max())),
                                       min(worst_piece[ip][1], float(kk.min())))
                    ind = gd & (taulo[sl] >= t0)
                    if ind.any():
                        maxT_D = max(maxT_D, float(T.hi[ind].max()))
                        mink_D = min(mink_D, float((-T.hi[ind] / nrm.hi[ind]).min()))
            act_count[ip] += int((act & good).sum())
        proved += int(good.sum())
        leaves.append((np.full(int(good.sum()), depth, np.uint8), I0[good], J0[good],
                       np.full(int(good.sum()), CODE_PROVED, np.uint8)))
        rest = ~good
        per_depth.append((depth, int(out.sum()), int(good.sum()), int(rest.sum())))
        if not rest.any():
            break
        if counter or depth >= maxdepth or rest.sum() > max_rest:
            failed = (X0[rest], X1[rest], Y0[rest], Y1[rest], Thi[rest])
            leaves.append((np.full(int(rest.sum()), depth, np.uint8), I0[rest], J0[rest],
                           np.full(int(rest.sum()), CODE_OPEN, np.uint8)))
            break
        X0, X1, Y0, Y1 = X0[rest], X1[rest], Y0[rest], Y1[rest]
        I0, J0 = I0[rest], J0[rest]
        Xm, Ym = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
        X0, X1, Y0, Y1 = (np.concatenate([X0, Xm, X0, Xm]), np.concatenate([Xm, X1, Xm, X1]),
                          np.concatenate([Y0, Y0, Ym, Ym]), np.concatenate([Ym, Ym, Y1, Y1]))
        I0, J0 = (np.concatenate([2 * I0, 2 * I0 + 1, 2 * I0, 2 * I0 + 1]),
                  np.concatenate([2 * J0, 2 * J0, 2 * J0 + 1, 2 * J0 + 1]))
        depth += 1
    res = dict(ok=failed is None, worst_at=worst_at, proved=proved, discarded=discarded, depth=depth, maxT=maxT,
               mink=mink, mintu=mintu, maxT_D=maxT_D, mink_D=mink_D, per_depth=per_depth, act_count=act_count,
               worst_piece=worst_piece, counter=counter)
    if failed is not None:
        fx = 0.5 * (failed[0] + failed[1])
        fy = 0.5 * (failed[2] + failed[3])
        res["failed_n"] = int(fx.size)
        res["failed_x"] = (float(fx.min()), float(fx.max()))
        res["failed_y"] = (float(fy.min()), float(fy.max()))
        o = np.argsort(-failed[4])[:5]
        res["failed_sample"] = [(float(fx[q]), float(fy[q]), float(failed[4][q])) for q in o]
    cat = [np.concatenate([lv[c] for lv in leaves]) for c in range(4)]
    return res, dict(d=cat[0], i=cat[1].astype(np.uint32), j=cat[2].astype(np.uint32), code=cat[3])


def evaluate_Q(co, fr, k, X0, X1, Y0, Y1):
    xi, eta, z = base_jets(X0, X1, Y0, Y1)
    r2, inv, w, V = chart_w_V(co, fr, k, xi, eta)
    _, ak, _ = co[k]
    own = inv * (co[k][0] / (2.0 * ak))
    F = own + V * r2 * inv * inv
    Q = F.v * (F.xx + F.yy) - F.x.sq() - F.y.sq()
    return (w[0].v, w[1].v, w[2].v), Q


def outside_cell(fr, k, w):
    ck = fr[k][0]
    res = np.zeros(w[0].lo.shape, bool)
    for p in range(3):
        if p == k:
            continue
        cp = fr[p][0]
        d = w[0] * (ck[0] - cp[0]) + w[1] * (ck[1] - cp[1])
        res |= d.hi < 0
    return res


def inside_D(tau, w, L):
    den = 1.0 - w[0]
    ok = den.lo > 0
    X = -(w[1] / den)
    Y = w[2] / den
    fin = np.isfinite(X.lo) & np.isfinite(X.hi) & np.isfinite(Y.lo) & np.isfinite(Y.hi)
    insq = ok & fin & (X.lo > L[0]) & (X.hi < L[1]) & (Y.lo > L[2]) & (Y.hi < L[3])
    Xs = Iv(np.where(insq, X.lo, 0.5), np.where(insq, X.hi, 0.5))
    Ys = Iv(np.where(insq, Y.lo, 0.5), np.where(insq, Y.hi, 0.5))
    res = insq
    for pc in tau["pieces"]:
        tv = piece_tau_mv(pc, Xs.lo, Xs.hi, Ys.lo, Ys.hi)
        res = res & (tv.lo > float(tau["t0"]))
    return res


def exact_grid(lo, hi, n):
    k = np.arange(n + 1, dtype=np.float64)
    g = (lo * (n - k) + hi * k) / n
    g[0], g[-1] = lo, hi
    if not np.all(np.diff(g) > 0):
        raise RuntimeError("root grid not strictly increasing")
    return g


def root_grid(gx, gy):
    I0, J0 = np.meshgrid(np.arange(gx.size - 1, dtype=np.int64), np.arange(gy.size - 1, dtype=np.int64), indexing="ij")
    I0, J0 = I0.ravel(), J0.ravel()
    return gx[I0], gx[I0 + 1], gy[J0], gy[J0 + 1], I0, J0


def ring_boxes(Lk, n):
    t = exact_grid(-Lk, Lk, n)
    a, b = t[:-1], t[1:]
    X0 = np.concatenate([a, a, np.full(n, t[0]), np.full(n, t[-2])])
    X1 = np.concatenate([b, b, np.full(n, t[1]), np.full(n, t[-1])])
    Y0 = np.concatenate([np.full(n, t[0]), np.full(n, t[-2]), a, a])
    Y1 = np.concatenate([np.full(n, t[1]), np.full(n, t[-1]), b, b])
    return X0, X1, Y0, Y1


def split_children(X0, X1, Y0, Y1, I0, J0):
    Xm, Ym = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
    return (np.concatenate([X0, Xm, X0, Xm]), np.concatenate([Xm, X1, Xm, X1]),
            np.concatenate([Y0, Y0, Ym, Ym]), np.concatenate([Ym, Ym, Y1, Y1]),
            np.concatenate([2 * I0, 2 * I0 + 1, 2 * I0, 2 * I0 + 1]),
            np.concatenate([2 * J0, 2 * J0, 2 * J0 + 1, 2 * J0 + 1]))


def leaf_arrays(leaves):
    return ([np.concatenate([np.full(lv[1].size, lv[0], np.int64) for lv in leaves])]
            + [np.concatenate([lv[c] for lv in leaves]) for c in (1, 2)]
            + [np.concatenate([np.full(lv[1].size, lv[3], np.uint8) for lv in leaves])])


def check_I(m, tau, L, n0, maxdepth, max_rest, log):
    co = coeffs(m)
    fr = frames(co)
    allok = True
    total = 0
    minQ = INF
    fails = []
    for k in range(3):
        Lk = 1.0
        while True:
            w, _ = evaluate_Q(co, fr, k, *ring_boxes(Lk, 256))
            if np.all(outside_cell(fr, k, w)):
                break
            Lk *= 1.5
            if Lk > 1e3:
                raise RuntimeError("cell not bounded")
        X0, X1, Y0, Y1, I0, J0 = root_grid(exact_grid(-Lk, Lk, n0), exact_grid(-Lk, Lk, n0))
        proved = sk_cell = sk_D = 0
        failed = []
        failed_n = n_pos = 0
        depth = 0
        leaves = []
        while X0.size:
            w, Q = evaluate_Q(co, fr, k, X0, X1, Y0, Y1)
            out = outside_cell(fr, k, w)
            ins = ~out & inside_D(tau, w, L)
            good = ~out & ~ins & (Q.lo > 0)
            sk_cell += int(out.sum())
            sk_D += int(ins.sum())
            proved += int(good.sum())
            for sel, cd in ((out, CODE_OUTSIDE), (ins, CODE_IN_D), (good, CODE_PROVED)):
                leaves.append((depth, I0[sel], J0[sel], cd))
            if good.any():
                minQ = min(minQ, float(Q.lo[good].min()))
            rest = ~(out | ins | good)
            if not rest.any():
                break
            if depth >= maxdepth or rest.sum() > max_rest:
                xm, ym = 0.5 * (X0[rest] + X1[rest]), 0.5 * (Y0[rest] + Y1[rest])
                pos = Q.hi[rest] < 0
                n_pos = int(pos.sum())
                sel = np.where(pos)[0][:3] if n_pos else np.arange(min(3, int(rest.sum())))
                failed = [(float(xm[q]), float(ym[q]), float(Q.lo[rest][q]), float(Q.hi[rest][q])) for q in sel]
                failed_n = int(rest.sum())
                break
            X0, X1, Y0, Y1, I0, J0 = split_children(X0[rest], X1[rest], Y0[rest], Y1[rest], I0[rest], J0[rest])
            depth += 1
        ok = not failed
        part = ""
        if ok:
            p = check_partition(*leaf_arrays(leaves), n0, n0, (CODE_OUTSIDE, CODE_IN_D, CODE_PROVED))
            part = (f"; the {p['leaves']} leaves partition the {n0} x {n0} root grid of the square exactly (integer "
                    f"check): {p['ok']}")
            if not p["ok"]:
                ok = False
                fails.append(f"chart of {NAMES[k]}: cover is not a partition of the square [-{Lk:.3g}, {Lk:.3g}]^2: "
                             f"{'; '.join(p['probs'])}; uncovered, e.g. (depth, i, j) {p['gaps']}")
        allok &= ok
        total += proved
        if failed:
            fails.append(f"chart of {NAMES[k]}: {failed_n} boxes neither outside the cell, nor inside D, nor with Q > 0, "
                         f"{n_pos} of them with Q.hi < 0 (K > 0 certified on the whole box)")
        log(f"  (I) chart of {NAMES[k]} (half-side {Lk:.3g}): Q > 0 on {proved} boxes, {sk_cell} outside "
            f"the cell, {sk_D} inside D (tau > t0, interval), depth {depth}; "
            f"{'all covered' if not failed else f'{failed_n} boxes not proved, {n_pos} with K > 0 certified (Q.hi < 0); e.g. (xi, eta, Q.lo, Q.hi) {failed}'}"
            f"{part}")
    return allok, total, minQ, fails


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1]


def equator_point(spec, fr):
    if isinstance(spec, str):
        return ("col", NAMES.index(spec))
    k = NAMES.index(spec["beyond"])
    tgt = NAMES.index(spec["toward"])
    c, e1 = fr[k]
    sg = dot(e1, fr[tgt][0])
    if sg.strictly_pos():
        sign = 1.0
    elif sg.strictly_neg():
        sign = -1.0
    else:
        raise RuntimeError("direction undecided")
    t = Iv.dec(spec["tan"]) * sign
    nrm = (1.0 + t.sq()).sqrt()
    return ("pt", ((c[0] + t * e1[0]) / nrm, (c[1] + t * e1[1]) / nrm))


def chart_image(pt, k, fr):
    if pt[0] == "col":
        if pt[1] == k:
            return None
        p = fr[pt[1]][0]
    else:
        p = pt[1]
    c, e1 = fr[k]
    den = 1.0 + dot(p, c)
    if not den.strictly_pos():
        raise RuntimeError("point at the antipode of the chart centre")
    return dot(p, e1) / den


def arc_in_chart(arc, k, fr):
    A = equator_point(arc["points"][0], fr)
    B = equator_point(arc["points"][1], fr)
    za, zb = chart_image(A, k, fr), chart_image(B, k, fr)
    zero = Iv(0.0)
    za = zero if za is None else za
    zb = zero if zb is None else zb
    if (za - zb).strictly_neg():
        a, b = za, zb
    elif (zb - za).strictly_neg():
        a, b = zb, za
    else:
        raise RuntimeError("endpoints not separated")
    ref_name = arc.get("avoid") or arc.get("contains")
    ref = NAMES.index(ref_name)
    zr = zero if ref == k else chart_image(("col", ref), k, fr)
    inside = (a - zr).strictly_neg() and (zr - b).strictly_neg()
    outside = (zr - a).strictly_neg() or (b - zr).strictly_neg()
    if inside == outside:
        raise RuntimeError("reference collision not separated from the endpoints")
    ref_in_bounded = inside
    arc_is_bounded = (not ref_in_bounded) if arc.get("avoid") else ref_in_bounded
    sigma = 1.0 if arc_is_bounded else -1.0
    centre_on_circle = (A[0] == "col" and A[1] == k) or (B[0] == "col" and B[1] == k)
    return a, b, sigma, centre_on_circle


def box_w(fr, k, X, Y):
    c, e1 = fr[k]
    s = X.sq() + Y.sq()
    inv = (1.0 + s).recip()
    one_m = 1.0 - s
    w0 = (2.0 * X * e1[0] + one_m * c[0]) * inv
    w1 = (2.0 * X * e1[1] + one_m * c[1]) * inv
    w2 = 2.0 * Y * inv
    return w0, w1, w2


def F_parts(co, fr, k, X, Y):
    c, e1 = fr[k]
    s = X.sq() + Y.sq()
    q = 1.0 + s
    iq = q.recip()
    iq2 = iq.sq()
    V = Vx = Vs = None
    for p, (cp, ap, bp) in enumerate(co):
        if p == k:
            continue
        b1 = dot(bp, e1)
        b2 = dot(bp, c)
        D = ap + (2.0 * X * b1 + (1.0 - s) * b2) * iq
        iD2 = D.recip().sq()
        t = cp / D
        tx = -(cp * 2.0 * b1 * iq * iD2)
        ts = cp * (2.0 * X * b1 + 2.0 * b2) * iq2 * iD2
        V, Vx, Vs = (t, tx, ts) if V is None else (V + t, Vx + tx, Vs + ts)
    ck, ak, _ = co[k]
    beta0 = ck / (2.0 * ak)
    F = beta0 * iq + V * s * iq2
    Fx = Vx * s * iq2
    Fs = -(beta0 * iq2) + Vs * s * iq2 + V * (1.0 - s) * iq2 * iq
    return s, F, Fx, Fs


def Q_box(co, fr, k, X, Y, a, b, sigma, centre_on_circle):
    s, F, Fx, Fs = F_parts(co, fr, k, X, Y)
    ab = a * b
    Bk = ((2.0 * X - a - b) * Fx + 2.0 * Fs * (s - ab)) / (2.0 * F)
    if centre_on_circle:
        Q = 1.0 + Bk
    else:
        Q = s + ab + s * Bk
    return Q * sigma


def cell_square(co, fr, k):
    Lk = 1.0
    while True:
        X0, X1, Y0, Y1 = ring_boxes(Lk, 256)
        w = box_w(fr, k, Iv(X0, X1), Iv(Y0, Y1))
        if np.all(outside_cell(fr, k, w)):
            return Lk
        Lk *= 1.5
        if Lk > 1e3:
            raise RuntimeError("cell not bounded")


def check_arc_chart(co, fr, k, arc, lower, n0=64, maxdepth=18, max_rest=2_000_000):
    a, b, sigma, cen = arc_in_chart(arc, k, fr)
    Lk = cell_square(co, fr, k)
    ny = n0 // 2
    gy = exact_grid(-Lk, 0.0, ny) if lower else exact_grid(0.0, Lk, ny)
    X0, X1, Y0, Y1, I0, J0 = root_grid(exact_grid(-Lk, Lk, n0), gy)
    proved = skipped = 0
    minQ = INF
    centreQ = None
    depth = 0
    failed = None
    leaves = []
    while X0.size:
        X, Y = Iv(X0, X1), Iv(Y0, Y1)
        out = outside_cell(fr, k, box_w(fr, k, X, Y))
        Q = Q_box(co, fr, k, X, Y, a, b, sigma, cen)
        good = ~out & (Q.lo > 0)
        skipped += int(out.sum())
        proved += int(good.sum())
        leaves.append((depth, I0[out], J0[out], CODE_OUTSIDE))
        leaves.append((depth, I0[good], J0[good], CODE_PROVED))
        if good.any():
            minQ = min(minQ, float(Q.lo[good].min()))
            atc = good & (X0 <= 0) & (X1 >= 0) & ((Y1 >= 0) if lower else (Y0 <= 0))
            if atc.any():
                cq = (float(Q.lo[atc].min()), float(Q.hi[atc].max()), float((X1 - X0)[atc].max()))
                centreQ = cq if centreQ is None or cq[2] < centreQ[2] else centreQ
        rest = ~(out | good)
        if not rest.any():
            break
        if depth >= maxdepth or rest.sum() > max_rest:
            xm, ym = 0.5 * (X0[rest] + X1[rest]), 0.5 * (Y0[rest] + Y1[rest])
            failed = dict(n=int(rest.sum()), xi=(float(xm.min()), float(xm.max())),
                          eta=(float(ym.min()), float(ym.max())), Qhi=float(Q.hi[rest].max()),
                          Qlo=float(Q.lo[rest].min()), neg=int((Q.hi[rest] < 0).sum()),
                          sample=[(float(u), float(v), float(q)) for u, v, q in zip(xm[:4], ym[:4], Q.hi[rest][:4])])
            break
        X0, X1, Y0, Y1, I0, J0 = split_children(X0[rest], X1[rest], Y0[rest], Y1[rest], I0[rest], J0[rest])
        depth += 1
    part = None
    if failed is None:
        part = check_partition(*leaf_arrays(leaves), n0, ny, (CODE_OUTSIDE, CODE_PROVED))
        if not part["ok"]:
            raise RuntimeError(f"cover is not a partition of the half-square: {'; '.join(part['probs'])}; uncovered, "
                               f"e.g. (depth, i, j) {part['gaps']}")
    return dict(ok=failed is None, a=a.f(), b=b.f(), sigma=sigma, centre_on_circle=cen, L=Lk, proved=proved,
                skipped=skipped, depth=depth, minQ=minQ, centreQ=centreQ, failed=failed, part=part)


def md5_file(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def md5_source(funcs):
    return hashlib.md5("".join(inspect.getsource(f) for f in funcs).encode("utf-8")).hexdigest()


def triple_tag(t):
    return "_".join(t)


def load(path):
    try:
        tau = json.load(open(path, encoding="utf-8"))
    except (OSError, ValueError) as e:
        raise CertError(f"{os.path.basename(path)}: not readable as JSON ({e})")
    if not isinstance(tau, dict):
        raise CertError(f"{os.path.basename(path)}: not a JSON object")
    if "pieces" not in tau:
        if "monomials" not in tau or "coef" not in tau:
            raise CertError(f"{os.path.basename(path)}: no pieces and no monomials/coef")
        tau["pieces"] = [dict(shift=0.0, monomials=tau["monomials"], coef=tau["coef"],
                              **({"pole": tau["pole"]} if "pole" in tau else {}))]
    if not isinstance(tau["pieces"], list) or not tau["pieces"]:
        raise CertError(f"{os.path.basename(path)}: pieces must be a non-empty list")
    for ip, pc in enumerate(tau["pieces"]):
        where = f"{os.path.basename(path)} piece {ip}"
        try:
            pc["monomials"] = [tuple(int(v) for v in mm) for mm in pc["monomials"]]
            pc["coef"] = [float(v) for v in pc["coef"]]
            pc["shift"] = float(pc.get("shift", 0.0))
        except (KeyError, TypeError, ValueError) as e:
            raise CertError(f"{where}: malformed ({e})")
        if not pc["monomials"] or len({len(mm) for mm in pc["monomials"]}) != 1 or len(pc["monomials"][0]) not in (2, 3):
            raise CertError(f"{where}: monomials must all be pairs (i, j) or all triples (i, j, k)")
        if len(pc["monomials"][0]) == 3:
            if "pole" not in pc:
                raise CertError(f"{where}: rational monomials need a pole")
            pc["pole"] = float(pc["pole"])
            if not math.isfinite(pc["pole"]):
                raise CertError(f"{where}: pole not finite")
        if len(pc["coef"]) != len(pc["monomials"]):
            raise CertError(f"{where}: {len(pc['coef'])} coefficients for {len(pc['monomials'])} monomials")
        if not all(v >= 0 for mm in pc["monomials"] for v in mm):
            raise CertError(f"{where}: negative exponent")
        if not all(math.isfinite(v) for v in pc["coef"]) or not math.isfinite(pc["shift"]):
            raise CertError(f"{where}: coefficient or shift not finite")
    try:
        tau["t0"] = float(tau["t0"])
        tau["masses"] = [float(v) for v in tau["masses"]]
    except (KeyError, TypeError, ValueError) as e:
        raise CertError(f"{os.path.basename(path)}: t0 or masses malformed ({e})")
    if not math.isfinite(tau["t0"]) or len(tau["masses"]) != 3:
        raise CertError(f"{os.path.basename(path)}: t0 not finite or not three masses")
    if "Q" in tau:
        try:
            tau["Q"] = tuple(float(v) for v in tau["Q"])
            tau["kreq"] = float(tau["kreq"])
        except (KeyError, TypeError, ValueError) as e:
            raise CertError(f"{os.path.basename(path)}: Q or kreq malformed ({e})")
    return tau


def load_stutter(path):
    try:
        data = json.load(open(path, encoding="utf-8"))
        data["masses"] = [float(v) for v in data["masses"]]
        arcs = data["arcs"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise CertError(f"{os.path.basename(path)}: malformed ({e})")
    if not isinstance(arcs, list) or not arcs:
        raise CertError(f"{os.path.basename(path)}: arcs must be a non-empty list")
    for arc in arcs:
        if not isinstance(arc, dict) or "points" not in arc or len(arc["points"]) != 2 or \
                not (("avoid" in arc) ^ ("contains" in arc)):
            raise CertError(f"{os.path.basename(path)}: an arc needs two points and exactly one of avoid/contains")
    return data


def exact_masses_facts(dec, log):
    m = [Fraction(v) for v in dec]
    M = sum(m)
    ok = all(v > 0 for v in m)
    ends = []
    for (i, j, k), name in zip(((0, 1, 2), (0, 2, 1), (1, 2, 0)), NAMES):
        lhs = m[k] ** 2 * (m[i] + m[j]) ** 3
        rhs = m[i] ** 2 * m[j] ** 2 * M
        mu = m[i] * m[j] / (m[i] + m[j])
        V0 = m[k] ** 2 * (m[i] + m[j]) ** 2 / M
        kappa2 = (1 - V0 / (mu * m[i] * m[j])) / (4 * mu * m[i] * m[j])
        same_sign = (kappa2 < 0) == (lhs > rhs)
        ends.append((name, lhs > rhs, kappa2, same_sign))
        ok &= lhs > rhs and same_sign
    log(f"    exact (rational) facts: masses > 0: {all(v > 0 for v in m)}; no waist at any end, "
        f"m_k^2 (m_i + m_j)^3 > m_i^2 m_j^2 M: "
        + ", ".join(f"{n} {'yes' if w else 'NO'} (kappa_2 = {float(kp):+.6f})" for n, w, kp, _ in ends))
    return ok, ends


def stage_A(certdir, log):
    t = time.time()
    fails = []
    code = os.path.abspath(__file__)
    log(f"STAGE A: inputs and facts about masses and collisions; code md5 {md5_file(code)} ({os.path.basename(code)}), "
        f"stage source md5 {md5_source([stage_A, load, load_stutter, exact_masses_facts, coeffs, frames, masses_iv])}")
    hp = os.path.join(certdir, "HEADER.json")
    try:
        header = json.load(open(hp, encoding="utf-8"))
        entries = header["files"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        return None, [f"A: header {hp} unreadable ({e})"]
    log(f"  header {os.path.relpath(hp, ROOT)}: md5 {md5_file(hp)}, sha256 {sha256_file(hp)}, {len(entries)} files")
    for e in entries:
        p = os.path.join(certdir, e["file"])
        if not os.path.exists(p):
            fails.append(f"A: {e['file']} listed in the header is missing")
            continue
        h = sha256_file(p)
        good = h == e["sha256"]
        log(f"    {e['file']}: md5 {md5_file(p)}, sha256 {h} {'= header' if good else '!= header ' + e['sha256']}")
        if not good:
            fails.append(f"A: sha256 of {e['file']} is {h}, header says {e['sha256']}")
    if fails:
        return None, fails
    certs = {}
    for tr in PAPER_TRIPLES:
        tag = triple_tag(tr)
        bar = [e for e in entries if e.get("kind") == "barrier" and tuple(e.get("triple", ())) == tr]
        stu = [e for e in entries if e.get("kind") == "stutter" and tuple(e.get("triple", ())) == tr]
        if len(bar) != 1 or len(stu) != 1:
            fails.append(f"A: triple {tag}: the header lists {len(bar)} barrier and {len(stu)} stutter certificates, "
                         f"exactly one of each is required")
            continue
        try:
            tau = load(os.path.join(certdir, bar[0]["file"]))
            stut = load_stutter(os.path.join(certdir, stu[0]["file"]))
        except CertError as ce:
            fails.append(f"A: triple {tag}: {ce}")
            continue
        if "Q" not in tau:
            fails.append(f"A: triple {tag}: barrier certificate has no rectangle Q")
            continue
        log(f"  triple ({', '.join(tr)}): barrier {bar[0]['file']}, stutter {stu[0]['file']}")
        for name, mm in (("barrier", tau["masses"]), ("stutter", stut["masses"])):
            for v, d in zip(mm, tr):
                fd = Fraction(d)
                enclosed = Fraction(float(_down(v))) <= fd <= Fraction(float(_up(v)))
                if v != float(d) or not enclosed:
                    fails.append(f"A: triple {tag}: the {name} certificate has masses {tuple(mm)}, not the paper's "
                                 f"triple ({', '.join(tr)})")
                    break
        log(f"    masses in both certificates are the doubles nearest to ({', '.join(tr)}); each interval "
            f"[prev double, next double] used by the checker contains the decimal value exactly")
        ok, _ = exact_masses_facts(tr, log)
        if not ok:
            fails.append(f"A: triple {tag}: a waist (kappa_2 >= 0) at some end")
        x0, x1, y0, y1 = tau["Q"]
        qok = all(math.isfinite(v) for v in tau["Q"]) and x0 < 0 < x1 and y0 < 0 < y1
        kok = math.isfinite(tau["kreq"]) and tau["kreq"] >= 0
        log(f"    barrier: {len(tau['pieces'])} piece(s), {[len(pc['coef']) for pc in tau['pieces']]} terms, "
            f"poles {[pc['pole'] for pc in tau['pieces'] if 'pole' in pc]}, t0 = {tau['t0']:.17g}; "
            f"Q = [{x0}, {x1}] x [{y0}, {y1}] contains C12 = 0 in its interior: {qok}; kreq = {tau['kreq']} >= 0: {kok}")
        if not qok:
            fails.append(f"A: triple {tag}: Q is not a rectangle with 0 in its interior")
        if not kok:
            fails.append(f"A: triple {tag}: kreq must be finite and >= 0")
        m = tuple(tau["masses"])
        co = coeffs(m)
        fr = frames(co)
        cols = []
        for kk in (1, 2):
            c = fr[kk][0]
            cols.append(-(c[1] / (1.0 - c[0])))
        sides = (cols[0].strictly_pos() and cols[1].strictly_neg()) or (cols[0].strictly_neg() and cols[1].strictly_pos())
        bal = [sum((co[k][0] * co[k][2][i] for k in range(3)), Iv(0.0)) for i in range(2)]
        bal_ok = all(float(b.lo) <= 0 <= float(b.hi) for b in bal)
        wpos = all((co[k][0] * co[k][1]).strictly_pos() for k in range(3))
        log(f"    collisions in the chart about C12 (interval): C13 at xi in {cols[0].f()}, C23 at xi in {cols[1].f()}, "
            f"eta = 0; on opposite sides of C12: {sides}")
        log(f"    Sum m_i m_j b_ij = ({bal[0].f()}, {bal[1].f()}) contains 0 and the weights m_i m_j a_ij > 0: "
            f"{bal_ok and wpos} (the origin lies inside the triangle of the collisions, so every equator arc is "
            f"shorter than pi)")
        for pc in tau["pieces"]:
            if "pole" in pc:
                log(f"    pole of P at xi = {pc['pole']!r}, eta = 0; C23 enclosure {cols[1].f()} contains it: "
                    f"{float(cols[1].lo) <= pc['pole'] <= float(cols[1].hi)} (only 'pole outside Q' is required, stage D)")
        if not sides:
            fails.append(f"A: triple {tag}: C13 and C23 not certified on opposite sides of C12")
        if not (bal_ok and wpos):
            fails.append(f"A: triple {tag}: the balance Sum m_i m_j b_ij = 0 is not certified")
        certs[tag] = dict(triple=tr, tau=tau, stutter=stut, bar_file=os.path.join(certdir, bar[0]["file"]),
                          stu_file=os.path.join(certdir, stu[0]["file"]), cols=cols)
    extra = [e["file"] for e in entries if tuple(e.get("triple", ())) not in PAPER_TRIPLES]
    if extra:
        fails.append(f"A: header lists files for triples outside the claim: {extra}")
    log(f"STAGE A {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return certs, fails


def stage_B(cert, rundir, log):
    t = time.time()
    tau, tag = cert["tau"], triple_tag(cert["triple"])
    m = tuple(tau["masses"])
    log(f"STAGE B ({', '.join(cert['triple'])}): (II') barrier; code md5 {md5_file(os.path.abspath(__file__))}, stage "
        f"source md5 {md5_source([stage_B, barrier_search, T_and_tu, T_formula, poly_derivs, _s_jet, _leibniz, tau_mv, tau_value, iv_log, _log_point])}; "
        f"input {os.path.basename(cert['bar_file'])} md5 {md5_file(cert['bar_file'])}")
    log(f"  tau = min_i (-log|zeta| + shift_i + |zeta|^2 P_i), {len(tau['pieces'])} piece(s), t0 = {tau['t0']:.17g}, "
        f"Q = {list(tau['Q'])}, search {B_SEARCH}")
    r, leaves = barrier_search(m, tau, tau["Q"], tau["kreq"], **B_SEARCH)
    os.makedirs(rundir, exist_ok=True)
    cover = os.path.join(rundir, f"cover_{tag}.npz")
    np.savez_compressed(cover, n0=B_SEARCH["n0"], Q=np.array(tau["Q"]), **leaves)
    log(f"    acceptance rule for a box not discarded (min_i tau_i.hi >= t0): every piece i not certified inactive "
        f"(tau_i.lo > min_j tau_j.hi) has T_i.hi < 0, d_u tau_i.lo > 0 and -T_i.hi >= {tau['kreq']} * "
        f"(sqrt(2F) |grad tau_i|^3).hi")
    log(f"  (II') {'PROVED' if r['ok'] else 'NOT PROVED'}; {r['proved']} boxes proved, {r['discarded']} discarded "
        f"(tau < t0), depth {r['depth']}, {time.time() - t:.1f} s")
    log(f"    certified bounds on the proved boxes: T <= {r['maxT']:.4e}, d_u tau >= {r['mintu']:.4f}, "
        f"k_g / r^2 = -T / (sqrt(2F) |grad tau|^3) >= {r['mink']:.4e}; on the boxes lying wholly in D "
        f"(tau.lo >= t0): T <= {r['maxT_D']:.4e}, k_g / r^2 >= {r['mink_D']:.4e}")
    log(f"    worst box (piece, centre xi, eta, side): {r['worst_at']}")
    log(f"    per piece: boxes on which it had to be checked {r['act_count']}; (max T.hi, min k) {r['worst_piece']}")
    log(f"    per level (depth, discarded, proved, open): {r['per_depth']}")
    log(f"    cover written: {os.path.relpath(cover, ROOT)} ({leaves['d'].size} leaves), md5 {md5_file(cover)}")
    fails = []
    if not r["ok"]:
        msg = f"B ({tag}): (II') not proved, {r['failed_n']} open boxes at xi in {r['failed_x']}, eta in {r['failed_y']}"
        if r["counter"]:
            c = r["counter"][0]
            msg += (f"; certified counterexample: box centre ({c[1]:.6f}, {c[2]:.6f}), side {c[3]:.3g}, lies in "
                    f"{{tau >= t0}} (tau.lo - t0 = {c[6]:+.3e}) and has T in [{c[4][0]:+.4e}, {c[4][1]:+.4e}], "
                    f"d_u tau in [{c[5][0]:+.4f}, {c[5][1]:+.4f}]")
        else:
            msg += f"; largest (xi, eta, T.hi) {r['failed_sample'][:3]}"
        fails.append(msg)
        log("    " + msg)
    log(f"STAGE B ({', '.join(cert['triple'])}) {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails


def stage_C(cert, log):
    t = time.time()
    tau, tag = cert["tau"], triple_tag(cert["triple"])
    m = tuple(tau["masses"])
    log(f"STAGE C ({', '.join(cert['triple'])}): (I) K < 0 outside sigma_0; code md5 {md5_file(os.path.abspath(__file__))}, "
        f"stage source md5 {md5_source([stage_C, check_I, evaluate_Q, outside_cell, inside_D, chart_w_V, piece_tau_mv, exact_grid, root_grid, ring_boxes, split_children, leaf_arrays, check_partition])}; "
        f"input {os.path.basename(cert['bar_file'])} md5 {md5_file(cert['bar_file'])}")
    ok, n, minQ, f = check_I(m, tau, tau["Q"], log=log, **C_SEARCH)
    log(f"  (I) K < 0 on P minus D: {'PROVED' if ok else 'NOT PROVED'} ({n} boxes, min Q.lo {minQ:.3e}, "
        f"{time.time() - t:.1f} s)")
    fails = [f"C ({tag}): (I) not proved: " + "; ".join(f)] if not ok else []
    log(f"STAGE C ({', '.join(cert['triple'])}) {'PASS' if ok else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails


def check_partition(d, i, j, code, n0, ny0=None, codes=(CODE_DISCARDED, CODE_PROVED)):
    ny0 = n0 if ny0 is None else ny0
    d = d.astype(np.int64)
    i = i.astype(np.int64)
    j = j.astype(np.int64)
    Dm = int(d.max()) if d.size else 0
    W = max(n0, ny0) << Dm
    probs = []
    inrange = (i < (n0 << d)) & (j < (ny0 << d))
    if not inrange.all():
        probs.append(f"{int((~inrange).sum())} leaves outside the grid")
    bad_code = ~np.isin(code, list(codes))
    if bad_code.any():
        probs.append(f"{int(bad_code.sum())} leaves neither proved nor discarded (open)")

    def key(dd, ii, jj):
        return (dd * W + ii) * W + jj
    keys = np.sort(key(d, i, j))
    dup = int(keys.size - np.unique(keys).size)
    if dup:
        probs.append(f"{dup} duplicate leaves")
    anc = []
    for lev in range(1, Dm + 1):
        sel = d >= lev
        anc.append(key(d[sel] - lev, i[sel] >> lev, j[sel] >> lev))
    internal = np.unique(np.concatenate(anc)) if anc else np.zeros(0, np.int64)
    overl = int(np.isin(keys, internal).sum())
    if overl:
        probs.append(f"{overl} leaves contain other leaves (overlap)")
    nodes = np.union1d(keys, internal)
    ri, rj = np.meshgrid(np.arange(n0, dtype=np.int64), np.arange(ny0, dtype=np.int64), indexing="ij")
    roots = key(np.zeros(n0 * ny0, np.int64), ri.ravel(), rj.ravel())
    miss_roots = roots[~np.isin(roots, nodes)]
    idd = internal // (W * W)
    iii = (internal // W) % W
    ijj = internal % W
    ch = [key(idd + 1, 2 * iii + a, 2 * ijj + b) for a in (0, 1) for b in (0, 1)]
    cha = np.concatenate(ch)
    miss = cha[~np.isin(cha, nodes)]
    gaps = np.concatenate([miss_roots, miss])
    cnt = np.bincount(d, minlength=Dm + 1)
    area = sum(int(cnt[k]) * 4 ** (Dm - k) for k in range(Dm + 1))
    total = n0 * ny0 * 4 ** Dm
    if gaps.size:
        probs.append(f"{gaps.size} gaps (tree nodes with no leaf and no children)")
    if area != total:
        probs.append(f"leaf area {area} != area of Q {total} (units of the finest box)")
    gap_desc = []
    for g in gaps[:3]:
        gd, gi, gj = int(g // (W * W)), int((g // W) % W), int(g % W)
        gap_desc.append((gd, gi, gj))
    return dict(ok=not probs, probs=probs, leaves=int(keys.size), internal=int(internal.size), depth=Dm, area=area,
                total=total, gaps=gap_desc)


def stage_D(cert, rundir, log):
    t = time.time()
    tau, tag = cert["tau"], triple_tag(cert["triple"])
    m = tuple(tau["masses"])
    cover = os.path.join(rundir, f"cover_{tag}.npz")
    fails = []
    has_cover = os.path.exists(cover)
    log(f"STAGE D ({', '.join(cert['triple'])}): coverage of Q, boundary ring, other collisions; code md5 "
        f"{md5_file(os.path.abspath(__file__))}, stage source md5 {md5_source([stage_D, check_partition, tau_value, iv_log, _log_point, P_value])}; "
        f"inputs {os.path.basename(cert['bar_file'])} md5 {md5_file(cert['bar_file'])}, "
        f"{os.path.relpath(cover, ROOT)} md5 {md5_file(cover) if has_cover else 'MISSING'}")
    x0, x1, y0, y1 = tau["Q"]
    t0 = tau["t0"]
    pcs = tau["pieces"]
    if not has_cover:
        fails.append(f"D ({tag}): no cover file {os.path.relpath(cover, ROOT)} (stage B not run)")
    else:
        z = np.load(cover)
        n0 = int(z["n0"])
        same_Q = tuple(float(v) for v in z["Q"]) == tuple(tau["Q"])
        p = check_partition(z["d"], z["i"], z["j"], z["code"], n0)
        nd = int((z["code"] == CODE_DISCARDED).sum())
        npr = int((z["code"] == CODE_PROVED).sum())
        log(f"  cover of Q: {p['leaves']} leaves ({npr} proved, {nd} discarded) on a {n0} x {n0} grid of Q, depth <= "
            f"{p['depth']}, {p['internal']} internal nodes; cover made for this Q: {same_Q}; exact partition of Q "
            f"(every node has 0 or 4 children, no leaf is a node, leaf area = area of Q = {p['total']}): {p['ok']}")
        if not same_Q:
            fails.append(f"D ({tag}): the cover file was made for Q = {list(z['Q'])}, the certificate has {list(tau['Q'])}")
        if not p["ok"]:
            ex = []
            for gd, gi, gj in p["gaps"]:
                hx, hy = (x1 - x0) / (n0 << gd), (y1 - y0) / (n0 << gd)
                ex.append(f"depth {gd} box [{x0 + gi * hx:.6f}, {x0 + (gi + 1) * hx:.6f}] x "
                          f"[{y0 + gj * hy:.6f}, {y0 + (gj + 1) * hy:.6f}]")
            fails.append(f"D ({tag}): cover is not a partition of Q: {'; '.join(p['probs'])}"
                         + (f"; uncovered, e.g. {ex}" if ex else ""))
    nb = RING_N
    ex, ey = np.linspace(x0, x1, nb + 1), np.linspace(y0, y1, nb + 1)
    hx, hy = (x1 - x0) / nb, (y1 - y0) / nb
    rx0 = np.concatenate([ex[:-1], ex[:-1], np.full(nb, x0), np.full(nb, x1 - hx)])
    ry0 = np.concatenate([np.full(nb, y0), np.full(nb, y1 - hy), ey[:-1], ey[:-1]])
    rx1 = np.concatenate([ex[1:], ex[1:], np.full(nb, x0 + hx), np.full(nb, x1)])
    ry1 = np.concatenate([np.full(nb, y0 + hy), np.full(nb, y1), ey[1:], ey[1:]])
    ring_hi = None
    for pc in pcs:
        rv = tau_value(pc, Iv(rx0, rx1), Iv(ry0, ry1)) + Iv(float(pc["shift"]))
        ring_hi = rv.hi if ring_hi is None else np.minimum(ring_hi, rv.hi)
    ring_ok = bool(np.all(ring_hi < t0))
    nbad = int((~(ring_hi < t0)).sum())
    log(f"  boundary ring of Q ({4 * nb} boxes of width {hx:.3g} x {hy:.3g} along the four sides): min_i tau_i < t0 on "
        f"all: {ring_ok}; max over the ring of min_i tau_i.hi {float(ring_hi.max()):.6f} vs t0 {t0:.6f}")
    if not ring_ok:
        w = int(np.argmax(np.where(ring_hi < t0, -INF, ring_hi)))
        fails.append(f"D ({tag}): boundary ring of Q: {nbad} of {4 * nb} ring boxes not certified tau < t0, e.g. box "
                     f"[{rx0[w]:.5f}, {rx1[w]:.5f}] x [{ry0[w]:.5f}, {ry1[w]:.5f}] with tau.hi = {ring_hi[w]:.5f} >= "
                     f"t0 = {t0:.5f} (so {{tau >= t0}} may reach the boundary of Q)")
    poles = [float(pc["pole"]) for pc in pcs if "pole" in pc]
    poles_out = all(pp < x0 or pp > x1 for pp in poles)
    log(f"  poles of the rational P_i at xi = {poles}, eta = 0: all outside the closed Q: {poles_out}")
    if not poles_out:
        fails.append(f"D ({tag}): a pole of P lies in Q")
    cols = cert["cols"]
    col_out = (all(float(c.lo) > x1 or float(c.hi) < x0 for c in cols)
               and min(float(c.hi) for c in cols) < 0 < max(float(c.lo) for c in cols))
    log(f"  C13, C23 at xi in {[c.f() for c in cols]}, eta = 0: outside the closed Q, one on each side of 0 (so D "
        f"contains no other collision, and D misses arc 3, the real axis beyond them): {col_out}")
    if not col_out:
        fails.append(f"D ({tag}): another collision lies in Q (C13, C23 at {[c.f() for c in cols]}, Q = {list(tau['Q'])})")
    log(f"STAGE D ({', '.join(cert['triple'])}) {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails


def _iv_has(iv, x):
    return Fraction(float(iv.lo)) <= x <= Fraction(float(iv.hi))


def _iv_has_root(iv, sgn, sq):
    lo, hi = Fraction(float(iv.lo)), Fraction(float(iv.hi))
    above = (lo <= 0 or lo * lo <= sq) if sgn >= 0 else (lo < 0 and lo * lo >= sq)
    below = (hi > 0 and hi * hi >= sq) if sgn > 0 else (hi >= 0 or hi * hi <= sq)
    return above and below


def r2_exact(dec, co):
    m1, m2, m3 = (Fraction(v) for v in dec)
    M12 = m1 + m2
    M = M12 + m3
    mu12 = m1 * m2 / M12
    mu3 = m3 * M12 / M
    q = [(-m2 / M12, -m3 / M), (m1 / M12, -m3 / M), (Fraction(0), M12 / M)]
    rot = w3_zero = inside = True
    rows = []
    for k, (i, j) in enumerate(((0, 1), (0, 2), (1, 2))):
        c1, c2 = q[j][0] - q[i][0], q[j][1] - q[i][1]
        dx = (c1, Fraction(0), c2, Fraction(0))
        dy = (Fraction(0), c1, Fraction(0), c2)
        G = [[dx[r] * dx[c] + dy[r] * dy[c] for c in range(4)] for r in range(4)]
        rot &= (G[0][0] == G[1][1] and G[2][2] == G[3][3] and G[0][2] == G[1][3] and G[0][1] == 0 and G[2][3] == 0
                and G[0][3] == -G[1][2])
        A, B, C, D = G[0][0], G[2][2], G[0][2], G[1][2]
        a = A / (2 * mu12) + B / (2 * mu3)
        b1 = A / (2 * mu12) - B / (2 * mu3)
        b2sq = C * C / (mu12 * mu3)
        b3sq = D * D / (mu12 * mu3)
        w3_zero &= b3sq == 0
        mm = [m1, m2, m3]
        cw, ca, (cb1, cb2) = co[k]
        inside &= (_iv_has(cw, mm[i] * mm[j]) and _iv_has(ca, a) and _iv_has(cb1, b1)
                   and _iv_has_root(cb2, (C > 0) - (C < 0), b2sq))
        rows.append((NAMES[k], b3sq))
    return rot, w3_zero, inside, rows


def stage_E(cert, log):
    t = time.time()
    tag = cert["triple"]
    data = cert["stutter"]
    m = tuple(data["masses"])
    co = coeffs(m)
    fr = frames(co)
    log(f"STAGE E ({', '.join(tag)}): (III) no stutters, circle barriers of Lemma S; code md5 "
        f"{md5_file(os.path.abspath(__file__))}, stage source md5 {md5_source([stage_E, r2_exact, check_arc_chart, arc_in_chart, equator_point, chart_image, Q_box, F_parts, box_w, cell_square, exact_grid, root_grid, ring_boxes, split_children, leaf_arrays, check_partition])}; "
        f"input {os.path.basename(cert['stu_file'])} md5 {md5_file(cert['stu_file'])}")
    rot, w3_zero, inside, rows = r2_exact(tag, co)
    log(f"  r_ij^2 in exact rationals from the decimal masses and the Jacobi vectors (u1 = q2 - q1, u2 = q3 - centre of "
        f"mass of 1, 2): r_ij^2 = A|u1|^2 + B|u2|^2 + 2C Re(u1 conj u2) + 2D Im(u1 conj u2), a function of w: {rot}; "
        f"w3-coefficient D / sqrt(mu12 mu3) of r12^2, r13^2, r23^2 zero (squares {[str(r[1]) for r in rows]}): "
        f"{w3_zero}; the intervals m_i m_j, a_ij, b_ij used by the charts contain the exact values: {inside}; so "
        f"w3 -> -w3 is an isometry of g fixing the equator pointwise and exchanging the hemispheres")
    fails = []
    if not (rot and w3_zero and inside):
        fails.append(f"E ({'_'.join(tag)}): exact recomputation of r_ij^2: function of w {rot}, no w3 term {w3_zero}, "
                     f"chart coefficients enclose the exact values {inside}")
    pairs = []
    for arc in data["arcs"]:
        pts = arc["points"]
        lemma_form = all(isinstance(p, str) and p in NAMES for p in pts) and pts[0] != pts[1] and \
            arc.get("avoid") in NAMES and arc["avoid"] not in pts
        if lemma_form:
            pairs.append(frozenset(pts))
        ta = time.time()
        per = []
        for lower in (False, True):
            for k in range(3):
                try:
                    r = check_arc_chart(co, fr, k, arc, lower)
                except RuntimeError as e:
                    r = dict(ok=False, error=str(e))
                per.append((lower, k, r))
                half = "eta <= 0 (w3 <= 0)" if lower else "eta >= 0 (w3 >= 0)"
                if "error" in r:
                    log(f"    chart {NAMES[k]}, {half}: not certified: {r['error']}")
                    continue
                note = "Q = sigma (1 + B)" if r["centre_on_circle"] else "Q = sigma (s + a b + s B)"
                line = (f"    chart {NAMES[k]}, {half}: a in [{r['a'][0]:+.12f}, {r['a'][1]:+.12f}], b in "
                        f"[{r['b'][0]:+.12f}, {r['b'][1]:+.12f}], sigma {r['sigma']:+.0f}, {note}; ")
                if r["ok"]:
                    line += (f"Q > 0 on {r['proved']} boxes ({r['skipped']} outside the cell), depth {r['depth']}, "
                             f"min Q {r['minQ']:.4e}; the {r['part']['leaves']} leaves partition the root grid of the "
                             f"half-square exactly (integer check): {r['part']['ok']}")
                    if r["centreQ"] is not None:
                        line += f"; at the collision (side <= {r['centreQ'][2]:.2e}) Q in [{r['centreQ'][0]:.6f}, {r['centreQ'][1]:.6f}]"
                else:
                    f = r["failed"]
                    line += (f"NOT PROVED: {f['n']} open boxes ({f['neg']} with Q.hi < 0) at depth {r['depth']}, xi in "
                             f"[{f['xi'][0]:+.4f}, {f['xi'][1]:+.4f}], eta in [{f['eta'][0]:.4f}, {f['eta'][1]:.4f}], "
                             f"Q.lo min {f['Qlo']:+.3e}, Q.hi max {f['Qhi']:+.3e}")
                log(line)
        ok = all(r["ok"] for _, _, r in per)
        log(f"  {arc.get('name', arc['points'])}: {'PROVED' if ok else 'NOT PROVED'} on both halves of all three charts; "
            f"an arc of the equator between two collisions avoiding the third (Lemma S form): {lemma_form} "
            f"({time.time() - ta:.1f} s)")
        if not ok:
            bad = [(('lower' if lo else 'upper'), NAMES[k], r.get('error') or
                    f"{r['failed']['n']} open boxes, Q.lo min {r['failed']['Qlo']:+.3e}, {r['failed']['neg']} with Q.hi < 0 "
                    f"at xi in [{r['failed']['xi'][0]:+.3f}, {r['failed']['xi'][1]:+.3f}], eta in "
                    f"[{r['failed']['eta'][0]:.3f}, {r['failed']['eta'][1]:.3f}]")
                   for lo, k, r in per if not r["ok"]]
            fails.append(f"E ({'_'.join(tag)}): {arc.get('name', arc['points'])}: circle family not convex towards "
                         f"the arc (interval check): {bad[:2]}")
        if not lemma_form:
            fails.append(f"E ({'_'.join(tag)}): {arc.get('name', arc['points'])}: not an equator arc between two "
                         f"collisions avoiding the third, so Lemma S does not apply to it")
    need = {frozenset(("C12", "C13")), frozenset(("C12", "C23")), frozenset(("C13", "C23"))}
    if set(pairs) != need or len(pairs) != 3:
        fails.append(f"E ({'_'.join(tag)}): the certificate does not consist of exactly the three arcs C12-C13, "
                     f"C12-C23, C13-C23")
    log(f"  hemisphere w3 > 0: checked directly; hemisphere w3 < 0: follows from w3 -> -w3 (an isometry fixing each arc, "
        f"mapping a stutter arc in the lower hemisphere to one in the upper), and is also checked directly above "
        f"(Q depends on xi and |zeta|^2 only, so the two halves give the same enclosures)")
    log(f"STAGE E ({', '.join(tag)}) {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails


def main():
    args = sys.argv[1:]
    if len(args) < 2:
        print("usage: python verify/waist_check.py <certificate_dir> <run_dir> [--stages ABCDE] "
              "[--triples 1_1_2,1_0.5_0.45]")
        sys.exit(2)
    certdir, rundir = os.path.abspath(args[0]), os.path.abspath(args[1])
    stages = "ABCDE"
    sel = None
    if "--stages" in args:
        stages = args[args.index("--stages") + 1].upper()
    if "--triples" in args:
        sel = args[args.index("--triples") + 1].split(",")
    t = time.time()
    print(f"waist certificate checker: python {platform.python_version()} numpy {np.__version__} {platform.platform()}; "
          f"certificates {certdir}; run dir {rundir}; stages {stages}; triples {sel or 'all five'}", flush=True)

    def log(s):
        print(s, flush=True)
    certs, fails = stage_A(certdir, log)
    if fails:
        for f in fails:
            log("  " + f)
        log(f"CHECK ALL FAIL stage A: {fails[0]} ({time.time() - t:.1f} s)")
        sys.exit(1)
    tags = [triple_tag(tr) for tr in PAPER_TRIPLES]
    if sel:
        unknown = [s for s in sel if s not in tags]
        if unknown:
            log(f"CHECK ALL FAIL: unknown triples {unknown}")
            sys.exit(2)
        tags = [tg for tg in tags if tg in sel]
    for st in "BCDE":
        if st not in stages:
            continue
        for tg in tags:
            if st == "B":
                fails += stage_B(certs[tg], rundir, log)
            elif st == "C":
                fails += stage_C(certs[tg], log)
            elif st == "D":
                fails += stage_D(certs[tg], rundir, log)
            else:
                fails += stage_E(certs[tg], log)
    dt = time.time() - t
    if fails:
        for f in fails:
            log("  FAIL " + f)
        log(f"CHECK ALL FAIL stage {', '.join(sorted({f[0] for f in fails}))}: {fails[0]} ({dt:.1f} s)")
        sys.exit(1)
    if stages == "ABCDE" and sel is None:
        log(f"CHECK ALL PASS ({dt:.1f} s)")
    else:
        log(f"CHECK PARTIAL PASS (stages {stages}, triples {tags}; not a check of the whole claim) ({dt:.1f} s)")


if __name__ == "__main__":
    main()
