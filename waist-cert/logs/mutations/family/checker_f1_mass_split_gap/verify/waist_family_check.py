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
SEARCH_II = dict(n0=64, maxdepth=16, max_rest=3_000_000)
SEARCH_I = dict(n0=64, maxdepth=14, max_rest=400_000)
CODE_DISCARDED, CODE_PROVED, CODE_OUTSIDE, CODE_IN_D = 0, 1, 2, 3
CODE_NAMES = {CODE_DISCARDED: "discarded (tau < t0)", CODE_PROVED: "proved", CODE_OUTSIDE: "outside the cell",
              CODE_IN_D: "inside D"}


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
        a = np.asarray(x, float)
        return Iv(_down(a), _up(a))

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


def masses_iv(m):
    return tuple(Iv(_down(np.asarray(x[0], float)), _up(np.asarray(x[1], float))) if isinstance(x, tuple) else Iv.dec(x)
                 for x in m)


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
    r2 = Jet(xi.v.sq() + eta.v.sq(), 2.0 * xi.v, 2.0 * eta.v, Iv(np.full(xi.v.lo.shape, 2.0)), xi.xy, Iv(np.full(xi.v.lo.shape, 2.0)))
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


def P_value(tau, X, Y):
    mons = tau["monomials"]
    nx = max(i for i, _ in mons)
    ny = max(j for _, j in mons)

    def powers(b, n):
        out = [Iv(np.ones(b.lo.shape))]
        s = b.sq()
        for e in range(1, n + 1):
            out.append(b if e == 1 else (out[e - 2] * s if e % 2 == 0 else out[e - 1] * b))
        return out
    XP, YP = powers(X, nx), powers(Y, ny)
    P = None
    for c, (i, j) in zip(tau["coef"], mons):
        t = (XP[i] * YP[j]) * Iv(float(c))
        P = t if P is None else P + t
    return P


def tau_value(tau, X, Y):
    r2 = X.sq() + Y.sq()
    lg = iv_log(r2)
    return Iv(-lg.hi * 0.5, -lg.lo * 0.5) + r2 * P_value(tau, X, Y)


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


def poly_derivs(tau, X, Y, order):
    mons = tau["monomials"]
    nx = max(i for i, _ in mons)
    ny = max(j for _, j in mons)

    def powers(b, n):
        out = [Iv(np.ones(b.lo.shape))]
        s = b.sq()
        for e in range(1, n + 1):
            out.append(b if e == 1 else (out[e - 2] * s if e % 2 == 0 else out[e - 1] * b))
        return out
    XP, YP = powers(X, nx), powers(Y, ny)
    out = {}
    for da in range(order + 1):
        for db in range(order + 1 - da):
            acc = Iv(np.zeros(X.lo.shape))
            for c, (i, j) in zip(tau["coef"], mons):
                if i < da or j < db:
                    continue
                f = math.factorial(i) // math.factorial(i - da) * (math.factorial(j) // math.factorial(j - db))
                acc = acc + (XP[i - da] * YP[j - db]) * (Iv(float(c)) * Iv(float(f)))
            out[(da, db)] = acc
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


def coeffs_dm3(m):
    m1, m2, m3 = masses_iv(m)
    M12 = m1 + m2
    M = M12 + m3
    mu12 = m1 * m2 / M12
    mu3 = m3 * M12 / M
    A = mu3.sqrt().recip()
    s12 = mu12.sqrt()
    dmu3 = (M12 / M).sq()
    dA2 = -(dmu3 * mu3.sq().recip())
    dA = -(A * A.sq() * dmu3) * 0.5
    out = [None]
    for dc, B in ((m1, m2 / (M12 * s12)), (m2, -(m1 / (M12 * s12)))):
        out.append((dc, dA2 * 0.5, (-(dA2 * 0.5), dA * B)))
    return out


def Vm_jet(co, cod, fr, X0, X1, Y0, Y1):
    xi, eta, _ = base_jets(X0, X1, Y0, Y1)
    _, _, (w0, w1, _), _ = chart_w_V(co, fr, 0, xi, eta)
    out = None
    for p in (1, 2):
        cp, ap, bp = co[p]
        dc, da, db = cod[p]
        inv = (w0 * bp[0] + w1 * bp[1] + ap).recip()
        dD = w0 * db[0] + w1 * db[1] + da
        t = inv * dc - ((inv * inv) * dD) * cp
        out = t if out is None else out + t
    return out


def T_dm3(mc, fr, tau, X0, X1, Y0, Y1):
    co, cod = mc["co"], mc["cod"]
    c12, a12, _ = co[0]
    X, Y = Iv(X0, X1), Iv(Y0, Y1)
    _, _, Pd, Vj = _ingredients(co, fr, tau, X0, X1, Y0, Y1, 2)
    Vm = Vm_jet(co, cod, fr, X0, X1, Y0, Y1)
    z = Iv(np.zeros(X0.shape))

    def c(a):
        return D1(a, z, z)
    Tm, _, _, _ = T_formula(c(X), c(Y), c(Pd[(0, 0)]), c(Pd[(1, 0)]), c(Pd[(0, 1)]), c(Pd[(2, 0)]), c(Pd[(1, 1)]),
                            c(Pd[(0, 2)]), D1(Vj.v, Vm.v, z), D1(Vj.x, Vm.x, z), D1(Vj.y, Vm.y, z), c12, a12)
    return Tm.gx


def T_mass_centred(mc, fr, tau, X0, X1, Y0, Y1):
    Tc, tuc, nrmc = T_and_tu(mc["co_c"], fr, tau, X0, X1, Y0, Y1)
    e = Tc + T_dm3(mc, fr, tau, X0, X1, Y0, Y1) * mc["dM"]
    lo = np.where(np.isnan(e.lo), -INF, e.lo)
    hi = np.where(np.isnan(e.hi), INF, e.hi)
    return Iv(lo, hi), Tc, nrmc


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
    tv = tau_mv(tau, Xs.lo, Xs.hi, Ys.lo, Ys.hi)
    return insq & (tv.lo > float(tau["t0"]))


def mass_pieces(m, n):
    if not isinstance(m[2], tuple):
        return [m]
    lo, hi = float(m[2][0]), float(m[2][1])
    e = np.linspace(lo, hi, n + 1)
    e[0], e[-1] = lo, hi
    if not np.all(np.diff(e) > 0):
        raise ValueError(f"the {n} mass pieces of [{lo!r}, {hi!r}] are not strictly increasing")
    return [(m[0], m[1], (float(e[q]), float(e[q + 1]))) for q in range(n)]


def root_grid(lo, hi, n):
    g = np.linspace(lo, hi, n + 1)
    if not (g[0] == lo and g[-1] == hi and np.all(np.diff(g) > 0)):
        raise RuntimeError(f"root grid of [{lo!r}, {hi!r}] not strictly increasing with exact end points")
    return g


LEAF_FIELDS = ("SL", "I", "J", "ML", "K", "X0", "X1", "Y0", "Y1", "M0", "M1", "code")
LEAF_TYPES = (np.int8, np.int32, np.int32, np.int8, np.int32) + (np.float64,) * 6


def take(sel, code, *arrs):
    return [a[sel].astype(t) for a, t in zip(arrs, LEAF_TYPES)] + [np.full(int(sel.sum()), code, np.uint8)]


def join_leaves(leaves):
    return {f: np.concatenate([lv[q] for lv in leaves]) if leaves else np.zeros(0) for q, f in enumerate(LEAF_FIELDS)}


def split_space(X0, X1, Y0, Y1, I0, J0):
    Xm, Ym = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1)
    return (np.concatenate([X0, Xm, X0, Xm]), np.concatenate([Xm, X1, Xm, X1]),
            np.concatenate([Y0, Y0, Ym, Ym]), np.concatenate([Ym, Ym, Y1, Y1]),
            np.concatenate([2 * I0, 2 * I0 + 1, 2 * I0, 2 * I0 + 1]),
            np.concatenate([2 * J0, 2 * J0, 2 * J0 + 1, 2 * J0 + 1]))


def refine(ms, sp, X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK):
    a0, a1, b0, b1, c0, c1, l1, l2 = X0[ms], X1[ms], Y0[ms], Y1[ms], M0[ms], M1[ms], SL[ms], ML[ms] + 1
    im, jm, km = I0[ms], J0[ms], KK[ms]
    cm = 0.5 * (c0 + c1)
    sX0, sX1, sY0, sY1, sI, sJ = split_space(X0[sp], X1[sp], Y0[sp], Y1[sp], I0[sp], J0[sp])
    P0, P1, S1, S2, Ks = M0[sp], M1[sp], SL[sp] + 1, ML[sp], KK[sp]
    return (np.concatenate([sX0, a0, a0]), np.concatenate([sX1, a1, a1]),
            np.concatenate([sY0, b0, b0]), np.concatenate([sY1, b1, b1]),
            np.concatenate([P0, P0, P0, P0, c0, cm + 0.25 * (c1 - cm)]), np.concatenate([P1, P1, P1, P1, cm, c1]),
            np.concatenate([S1, S1, S1, S1, l1, l1]), np.concatenate([S2, S2, S2, S2, l2, l2]),
            np.concatenate([sI, im, im]), np.concatenate([sJ, jm, jm]),
            np.concatenate([Ks, Ks, Ks, Ks, 2 * km, 2 * km + 1]))


def dyadic_edges(g, idx, depth):
    root = idx >> depth
    lo, hi = g[root], g[root + 1]
    for lev in range(int(depth.max()) if depth.size else 0):
        sel = depth > lev
        bit = ((idx >> np.where(sel, depth - 1 - lev, 0)) & 1).astype(bool)
        mid = 0.5 * (lo + hi)
        lo = np.where(sel & bit, mid, lo)
        hi = np.where(sel & ~bit, mid, hi)
    return lo, hi


def tiling(SL, I, J, ML, K, nx, ny):
    nSL = np.zeros(nx * ny, np.int64)
    nML = np.zeros(nx * ny, np.int64)
    gi, gj = np.meshgrid(np.arange(nx, dtype=np.int64), np.arange(ny, dtype=np.int64), indexing="ij")
    nI, nJ, nK = gi.ravel(), gj.ravel(), np.zeros(nx * ny, np.int64)
    node = (I >> SL) * ny + (J >> SL)
    gaps, overlaps, rounds = 0, 0, 0
    gap_ex, over_ex = [], []
    while nSL.size:
        rounds += 1
        N = nSL.size
        cnt = np.bincount(node, minlength=N)
        eq = (SL == nSL[node]) & (ML == nML[node])
        heq = np.bincount(node[eq], minlength=N) > 0
        sfin = np.bincount(node[SL > nSL[node]], minlength=N) == cnt
        mfin = np.bincount(node[ML > nML[node]], minlength=N) == cnt
        empty = cnt == 0
        bad = (heq & (cnt > 1)) | (~heq & ~sfin & ~mfin & (cnt > 0))
        gaps += int(empty.sum())
        overlaps += int(bad.sum())
        for q in np.flatnonzero(empty)[:3 - len(gap_ex)] if len(gap_ex) < 3 else []:
            gap_ex.append((int(nSL[q]), int(nI[q]), int(nJ[q]), int(nML[q]), int(nK[q])))
        for q in np.flatnonzero(bad)[:3 - len(over_ex)] if len(over_ex) < 3 else []:
            over_ex.append((int(nSL[q]), int(nI[q]), int(nJ[q]), int(nML[q]), int(nK[q])))
        ss = ~heq & sfin & (cnt > 0)
        sm = ~heq & ~sfin & mfin & (cnt > 0)
        ns, nm = np.flatnonzero(ss), np.flatnonzero(sm)
        base = np.full(N, -1, np.int64)
        base[ns] = 4 * np.arange(ns.size)
        base[nm] = 4 * ns.size + 2 * np.arange(nm.size)
        newSL = np.concatenate([np.repeat(nSL[ns] + 1, 4), np.repeat(nSL[nm], 2)])
        newML = np.concatenate([np.repeat(nML[ns], 4), np.repeat(nML[nm] + 1, 2)])
        newI = np.concatenate([((2 * nI[ns])[:, None] + np.array([0, 0, 1, 1])).ravel(), np.repeat(nI[nm], 2)])
        newJ = np.concatenate([((2 * nJ[ns])[:, None] + np.array([0, 1, 0, 1])).ravel(), np.repeat(nJ[nm], 2)])
        newK = np.concatenate([np.repeat(nK[ns], 4), ((2 * nK[nm])[:, None] + np.array([0, 1])).ravel()])
        move = ss[node] | sm[node]
        SL, I, J, ML, K, node = SL[move], I[move], J[move], ML[move], K[move], node[move]
        insp = ss[node]
        ds = np.where(insp, SL - nSL[node] - 1, 0)
        dm = np.where(insp, 0, ML - nML[node] - 1)
        a = (I >> ds) & 1
        b = (J >> ds) & 1
        c = (K >> dm) & 1
        node = base[node] + np.where(insp, 2 * a + b, c)
        nSL, nML, nI, nJ, nK = newSL, newML, newI, newJ, newK
    return dict(gaps=gaps, overlaps=overlaps, rounds=rounds, gap_ex=gap_ex, over_ex=over_ex)


def exact_volume(lv, dom):
    arrs = [lv[f] for f in ("X0", "X1", "Y0", "Y1", "M0", "M1")]
    allv = np.concatenate(arrs + [np.array(dom, float)])
    nz = allv[allv != 0]
    S = max(0, int(53 - np.frexp(nz)[1].min())) if nz.size else 0
    if S > 900:
        vol = sum((Fraction(b) - Fraction(a)) * (Fraction(d) - Fraction(c)) * (Fraction(f) - Fraction(e))
                  for a, b, c, d, e, f in zip(*(x.tolist() for x in arrs)))
        tot = (Fraction(dom[1]) - Fraction(dom[0])) * (Fraction(dom[3]) - Fraction(dom[2])) * (Fraction(dom[5]) - Fraction(dom[4]))
        return vol == tot, float(vol / tot)
    sc = [np.ldexp(x, S) for x in arrs]
    if not all(np.all(x == np.floor(x)) for x in sc):
        raise RuntimeError("scaled box edges are not integers")
    iv = [list(map(int, x.tolist())) for x in sc]
    vol = sum((b - a) * (d - c) * (f - e) for a, b, c, d, e, f in zip(*iv))
    dd = [int(np.ldexp(float(v), S)) for v in dom]
    tot = (dd[1] - dd[0]) * (dd[3] - dd[2]) * (dd[5] - dd[4])
    return vol == tot, float(Fraction(vol, tot)) if tot else float("nan")


def check_cover(lv, gx, gy, mlo, mhi, codes):
    t = time.time()
    probs = []
    n = int(lv["code"].size)
    nx, ny = gx.size - 1, gy.size - 1
    if n == 0:
        return dict(ok=False, probs=["no leaves"], n=0, t=0.0)
    SL, ML = lv["SL"].astype(np.int64), lv["ML"].astype(np.int64)
    I, J, K = lv["I"].astype(np.int64), lv["J"].astype(np.int64), lv["K"].astype(np.int64)
    inr = (SL >= 0) & (ML >= 0) & (I >= 0) & (J >= 0) & (K >= 0) & (I < (nx << SL)) & (J < (ny << SL)) & (K < (1 << ML))
    if not inr.all():
        probs.append(f"{int((~inr).sum())} leaves with indices outside the root grid")
    badc = ~np.isin(lv["code"], list(codes))
    if badc.any():
        probs.append(f"{int(badc.sum())} leaves neither {' nor '.join(CODE_NAMES[c] for c in codes)}")
    til = tiling(SL[inr], I[inr], J[inr], ML[inr], K[inr], nx, ny)
    if til["gaps"]:
        probs.append(f"{til['gaps']} gaps (nodes with no leaf and no children), e.g. (space depth, i, j, mass depth, k) "
                     f"{til['gap_ex']}")
    if til["overlaps"]:
        probs.append(f"{til['overlaps']} overlaps (a node that is a leaf and also contains another leaf, or that no "
                     f"split decomposes), e.g. {til['over_ex']}")
    x0, x1 = dyadic_edges(gx, I[inr], SL[inr])
    y0, y1 = dyadic_edges(gy, J[inr], SL[inr])
    m0, m1 = dyadic_edges(np.array([mlo, mhi]), K[inr], ML[inr])
    same = ((x0 == lv["X0"][inr]) & (x1 == lv["X1"][inr]) & (y0 == lv["Y0"][inr]) & (y1 == lv["Y1"][inr])
            & (m0 == lv["M0"][inr]) & (m1 == lv["M1"][inr]))
    if not same.all():
        q = int(np.flatnonzero(~same)[0])
        probs.append(f"{int((~same).sum())} leaves whose box x mass interval is not the image of their integer cell, "
                     f"e.g. leaf ({int(SL[inr][q])}, {int(I[inr][q])}, {int(J[inr][q])}, {int(ML[inr][q])}, "
                     f"{int(K[inr][q])}) has box [{float(lv['X0'][inr][q])!r}, {float(lv['X1'][inr][q])!r}] x "
                     f"[{float(lv['Y0'][inr][q])!r}, {float(lv['Y1'][inr][q])!r}] x mass [{float(lv['M0'][inr][q])!r}, "
                     f"{float(lv['M1'][inr][q])!r}], its cell gives [{float(x0[q])!r}, {float(x1[q])!r}] x "
                     f"[{float(y0[q])!r}, {float(y1[q])!r}] x [{float(m0[q])!r}, {float(m1[q])!r}]")
    inside = ((lv["X0"] >= gx[0]) & (lv["X0"] <= lv["X1"]) & (lv["X1"] <= gx[-1]) & (lv["Y0"] >= gy[0])
              & (lv["Y0"] <= lv["Y1"]) & (lv["Y1"] <= gy[-1]) & (lv["M0"] >= mlo) & (lv["M0"] <= lv["M1"])
              & (lv["M1"] <= mhi))
    if not inside.all():
        probs.append(f"{int((~inside).sum())} leaves not inside the domain")
    vol_eq, ratio = exact_volume(lv, (gx[0], gx[-1], gy[0], gy[-1], mlo, mhi))
    if not vol_eq:
        probs.append(f"sum of the exact leaf volumes / volume of the domain = {ratio!r}, not 1")
    return dict(ok=not probs, probs=probs, n=n, rounds=til["rounds"], vol_eq=vol_eq, ratio=ratio,
                depth=int(SL.max()), mdepth=int(ML.max()), t=time.time() - t)


def cover_text(p, what):
    if p["ok"]:
        return (f"{p['n']} leaves partition {what} exactly: integer tiling of the (space, mass) cells (space depth <= "
                f"{p['depth']}, mass depth <= {p['mdepth']}, {p['rounds']} rounds, no gap, no overlap), every box and "
                f"mass interval is the float image of its cell, exact volume sum = volume of the domain; "
                f"{p['t']:.1f} s")
    return f"NOT a partition of {what}: " + "; ".join(p["probs"])


def check_II(m, tau, L, n0=64, maxdepth=16, max_rest=3_000_000, kreq=0.0, log=print):
    co = coeffs(m)
    fr = frames(co)
    t0 = float(tau["t0"])
    is_iv = isinstance(m[2], tuple)
    mlo, mhi = (float(m[2][0]), float(m[2][1])) if is_iv else (float(m[2]), float(m[2]))
    nb = 4096
    x0, x1, y0, y1 = L
    ex, ey = np.linspace(x0, x1, nb + 1), np.linspace(y0, y1, nb + 1)
    hx, hy = (x1 - x0) / nb, (y1 - y0) / nb
    rx0 = np.concatenate([ex[:-1], ex[:-1], np.full(nb, x0), np.full(nb, x1 - hx)])
    ry0 = np.concatenate([np.full(nb, y0), np.full(nb, y1 - hy), ey[:-1], ey[:-1]])
    rx1, ry1 = np.concatenate([ex[1:], ex[1:], np.full(nb, x0 + hx), np.full(nb, x1)]), np.concatenate([np.full(nb, y0 + hy), np.full(nb, y1), ey[1:], ey[1:]])
    ring = tau_value(tau, Iv(rx0, rx1), Iv(ry0, ry1))
    ring_ok = bool(np.all(ring.hi < t0))
    log(f"  boundary ring of the rectangle [{x0}, {x1}] x [{y0}, {y1}] ({4 * nb} boxes): tau < t0 on all: {ring_ok}; "
        f"max tau.hi {float(ring.hi.max()):.6f} vs t0 {t0:.6f}")
    cols = []
    for kk in (1, 2):
        lo_c, hi_c = INF, -INF
        for mp in mass_pieces(m, 64):
            c = frames(coeffs(mp))[kk][0]
            den = 1.0 - c[0]
            xc = -(c[1] / den)
            lo_c, hi_c = min(lo_c, float(xc.lo)), max(hi_c, float(xc.hi))
        cols.append((Iv(lo_c, hi_c), Iv(0.0)))
    col_out = (all(float(cx.lo) > x1 or float(cx.hi) < x0 for cx, _ in cols) and x0 < 0 < x1 and y0 < 0 < y1
               and min(float(cx.hi) for cx, _ in cols) < 0 < max(float(cx.lo) for cx, _ in cols))
    log(f"  C13, C23 in the chart at xi in {[(float(cx.lo), float(cx.hi)) for cx, _ in cols]}: outside the square "
        f"(so D contains no other collision, and D, a star-shaped set in the square, misses arc 3 = the real axis "
        f"beyond them): {col_out}")
    gx, gy = root_grid(x0, x1, n0), root_grid(y0, y1, n0)
    X0, Y0 = np.meshgrid(gx[:-1], gy[:-1], indexing="ij")
    X1, Y1 = np.meshgrid(gx[1:], gy[1:], indexing="ij")
    I0, J0 = np.meshgrid(np.arange(n0, dtype=np.int64), np.arange(n0, dtype=np.int64), indexing="ij")
    X0, Y0, X1, Y1, I0, J0 = X0.ravel(), Y0.ravel(), X1.ravel(), Y1.ravel(), I0.ravel(), J0.ravel()
    M0, M1 = np.full(X0.size, mlo), np.full(X0.size, mhi)
    SL, ML, KK = np.zeros(X0.size, np.int64), np.zeros(X0.size, np.int64), np.zeros(X0.size, np.int64)
    mass_splits = 0
    proved = discarded = 0
    maxT = -INF
    maxT_D = -INF
    mink_D = INF
    worst_at = None
    mink = INF
    mintu = INF
    depth = 0
    failed = None
    counter = None
    per_depth = []
    leaves = []
    while X0.size:
        tv = tau_mv(tau, X0, X1, Y0, Y1)
        out = tv.hi < t0
        discarded += int(out.sum())
        leaves.append(take(out, CODE_DISCARDED, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))
        keep = ~out
        X0, X1, Y0, Y1 = X0[keep], X1[keep], Y0[keep], Y1[keep]
        M0, M1, SL, ML = M0[keep], M1[keep], SL[keep], ML[keep]
        I0, J0, KK = I0[keep], J0[keep], KK[keep]
        tlo = tv.lo[keep]
        good = np.zeros(X0.size, bool)
        msplit = np.zeros(X0.size, bool)
        cex = np.zeros(X0.size, bool)
        Thi = np.full(X0.size, INF)
        CH = 100000
        for s in range(0, X0.size, CH):
            sl = slice(s, s + CH)
            a0, a1 = M0[sl], M1[sl]
            coP = coeffs((m[0], m[1], (a0, a1))) if is_iv else co
            T, tu, nrm = T_and_tu(coP, fr, tau, X0[sl], X1[sl], Y0[sl], Y1[sl])
            indD = tlo[sl] >= t0
            if is_iv:
                mm = 0.5 * (a0 + a1)
                mc = dict(co=coP, co_c=coeffs((m[0], m[1], mm)), cod=coeffs_dm3((m[0], m[1], (a0, a1))),
                          dM=Iv(_down(a0 - mm), _up(a1 - mm)))
                Ta, Tc, nrmc = T_mass_centred(mc, fr, tau, X0[sl], X1[sl], Y0[sl], Y1[sl])
                T = Iv(np.maximum(T.lo, Ta.lo), np.minimum(T.hi, Ta.hi))
            cx = indD & ((T.lo > 0) | (tu.hi < 0))
            if is_iv:
                cx |= indD & (Tc.lo > 0)
            cex[sl] = cx
            if cx.any() and counter is None:
                q = int(np.flatnonzero(cx)[0])
                counter = dict(centre=(float(0.5 * (X0[sl][q] + X1[sl][q])), float(0.5 * (Y0[sl][q] + Y1[sl][q]))),
                               side=float(X1[sl][q] - X0[sl][q]), mass=(float(a0[q]), float(a1[q])),
                               T=(float(T.lo[q]), float(T.hi[q])), tu=(float(tu.lo[q]), float(tu.hi[q])),
                               Tc=(float(Tc.lo[q]), float(Tc.hi[q])) if is_iv else None,
                               mc=float(mm[q]) if is_iv else None, tau_margin=float(tlo[sl][q] - t0),
                               origin=bool(X0[sl][q] <= 0 <= X1[sl][q] and Y0[sl][q] <= 0 <= Y1[sl][q]))
            gd = (T.hi < 0) & (tu.lo > 0) & (-T.hi >= kreq * nrm.hi)
            if is_iv:
                msplit[sl] = ~gd & (Tc.hi < 0) & (tu.lo > 0) & (-Tc.hi >= kreq * nrmc.hi) & (a1 > a0) & (ML[sl] < 24)
            good[sl] = gd
            Thi[sl] = T.hi
            if gd.any():
                j = int(np.argmax(np.where(gd, T.hi, -INF)))
                if float(T.hi[j]) > maxT:
                    worst_at = (float(0.5 * (X0[sl][j] + X1[sl][j])), float(0.5 * (Y0[sl][j] + Y1[sl][j])), float(X1[sl][j] - X0[sl][j]))
                maxT = max(maxT, float(T.hi[gd].max()))
                ind = gd & indD
                if ind.any():
                    maxT_D = max(maxT_D, float(T.hi[ind].max()))
                    mink_D = min(mink_D, float((-T.hi[ind] / nrm.hi[ind]).min()))
                mintu = min(mintu, float(tu.lo[gd].min()))
                kk = -T.hi[gd] / nrm.hi[gd]
                mink = min(mink, float(kk.min()))
        proved += int(good.sum())
        leaves.append(take(good, CODE_PROVED, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))
        rest = ~good
        per_depth.append((depth, int(out.sum()), int(good.sum()), int(rest.sum())))
        if not rest.any():
            break
        sp = rest & ~msplit
        ms = rest & msplit
        if cex.any() or np.any(SL[sp] >= maxdepth) or rest.sum() > max_rest:
            failed = (X0[rest], X1[rest], Y0[rest], Y1[rest], Thi[rest])
            break
        mass_splits += int(ms.sum())
        X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = refine(ms, sp, X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK)
        depth += 1
    ok = ring_ok and col_out and failed is None
    res = dict(ok=ok, ring_ok=ring_ok, col_out=col_out, mass_splits=mass_splits, max_space_level=int(SL.max()) if SL.size else depth, maxT_D=maxT_D, mink_D=mink_D, worst_at=worst_at, proved=proved, discarded=discarded, depth=depth, maxT=maxT, mink=mink, mintu=mintu,
               per_depth=per_depth, counter=counter)
    if failed is not None:
        fx = 0.5 * (failed[0] + failed[1])
        fy = 0.5 * (failed[2] + failed[3])
        res["failed_n"] = int(fx.size)
        r = np.hypot(fx, fy)
        th = np.arctan2(fy, fx)
        res["failed_r"] = (float(r.min()), float(r.max()))
        res["failed_th"] = (float(th.min()), float(th.max()))
        res["failed_sample"] = [(float(a), float(b), float(c)) for a, b, c in zip(fx[:5], fy[:5], failed[4][:5])]
        res["failed_origin"] = bool(np.any((failed[0] <= 0) & (failed[1] >= 0) & (failed[2] <= 0) & (failed[3] >= 0)))
    res["partition"] = None
    if failed is None:
        p = check_cover(join_leaves(leaves), gx, gy, mlo, mhi, (CODE_DISCARDED, CODE_PROVED))
        res["partition"] = p
        res["ok"] = ok and p["ok"]
        log(f"  (II') cover: {cover_text(p, f'rectangle x mass interval [{mlo!r}, {mhi!r}]')}")
    return res


def symmetry_gate(m, tau):
    eq = float(m[0]) == float(m[1])
    even = all(i % 2 == 0 for i, _ in tau["monomials"])
    return eq and even, eq, even


def check_I(m, tau, L, n0=64, maxdepth=14, max_rest=400000, log=print):
    is_iv = isinstance(m[2], tuple)
    mlo, mhi = (float(m[2][0]), float(m[2][1])) if is_iv else (float(m[2]), float(m[2]))
    allok = True
    total = 0
    minQ = INF
    msplits = 0
    parts = []

    def cf(a0, a1):
        c = coeffs((m[0], m[1], (a0, a1))) if is_iv else coeffs(m)
        return c, frames(c)
    sym, _, _ = symmetry_gate(m, tau)
    for k in range(3):
        if k == 2 and sym:
            log("  (I) chart of C23: not run. m1 = m2, so the pairs 13 and 23 have equal c, a, b0 and opposite b1, V is even "
                "in w1, and the reflection w1 -> -w1 (xi -> -xi in the chart about C12: the swap 1 <-> 2 composed with "
                "the mirror image) is an isometry of g exchanging the frames, hence the cells, of C13 and C23; tau is "
                "even in xi, so it fixes D. It maps the cell of C13 minus D onto the cell of C23 minus D")
            continue
        Lk = 1.0
        while True:
            t = np.linspace(-Lk, Lk, 257)
            X0 = np.concatenate([t[:-1], t[:-1], np.full(256, -Lk), np.full(256, Lk - 2 * Lk / 256)])
            Y0 = np.concatenate([np.full(256, -Lk), np.full(256, Lk - 2 * Lk / 256), t[:-1], t[:-1]])
            hh = 2 * Lk / 256
            allout = True
            for mp in mass_pieces(m, 32):
                cp = coeffs(mp)
                fp = frames(cp)
                w, _ = evaluate_Q(cp, fp, k, X0, X0 + hh, Y0, Y0 + hh)
                allout &= bool(np.all(outside_cell(fp, k, w)))
            if allout:
                break
            Lk *= 1.5
            if Lk > 1e3:
                raise RuntimeError("cell not bounded")
        g = root_grid(-Lk, Lk, n0)
        X0, Y0 = np.meshgrid(g[:-1], g[:-1], indexing="ij")
        X1, Y1 = np.meshgrid(g[1:], g[1:], indexing="ij")
        I0, J0 = np.meshgrid(np.arange(n0, dtype=np.int64), np.arange(n0, dtype=np.int64), indexing="ij")
        X0, Y0, X1, Y1, I0, J0 = X0.ravel(), Y0.ravel(), X1.ravel(), Y1.ravel(), I0.ravel(), J0.ravel()
        same_grid = bool(np.array_equal(X1, X0 + 2 * Lk / n0) and np.array_equal(Y1, Y0 + 2 * Lk / n0))
        M0, M1 = np.full(X0.size, mlo), np.full(X0.size, mhi)
        SL, ML, KK = np.zeros(X0.size, np.int64), np.zeros(X0.size, np.int64), np.zeros(X0.size, np.int64)
        proved = sk_cell = sk_D = 0
        failed = []
        failed_n = 0
        depth = 0
        leaves = []
        while X0.size:
            co, fr = cf(M0, M1)
            w, Q = evaluate_Q(co, fr, k, X0, X1, Y0, Y1)
            out = outside_cell(fr, k, w)
            ins = ~out & inside_D(tau, w, L)
            good = ~out & ~ins & (Q.lo > 0)
            sk_cell += int(out.sum())
            sk_D += int(ins.sum())
            proved += int(good.sum())
            for sel, cd in ((out, CODE_OUTSIDE), (ins, CODE_IN_D), (good, CODE_PROVED)):
                leaves.append(take(sel, cd, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))
            if good.any():
                minQ = min(minQ, float(Q.lo[good].min()))
            rest = ~(out | ins | good)
            if not rest.any():
                break
            ms = np.zeros(X0.size, bool)
            if is_iv:
                mm = 0.5 * (M0 + M1)
                cc = coeffs((m[0], m[1], mm))
                fc = frames(cc)
                wc, Qc = evaluate_Q(cc, fc, k, X0, X1, Y0, Y1)
                outc = outside_cell(fc, k, wc)
                resc = outc | inside_D(tau, wc, L) | (Qc.lo > 0)
                ms = rest & resc & (M1 > M0) & (ML < 24)
            sp = rest & ~ms
            if np.any(SL[sp] >= maxdepth) or rest.sum() > max_rest:
                failed = list(zip(X0[rest][:3].tolist(), Y0[rest][:3].tolist(), Q.lo[rest][:3].tolist()))
                failed_n = int(rest.sum())
                break
            msplits += int(ms.sum())
            X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = refine(ms, sp, X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK)
            depth += 1
        ok = not failed
        part = ""
        if ok:
            p = check_cover(join_leaves(leaves), g, g, mlo, mhi, (CODE_OUTSIDE, CODE_IN_D, CODE_PROVED))
            parts.append((NAMES[k], p))
            ok = p["ok"]
            part = (f"; cover: {cover_text(p, f'the square [-{Lk:.3g}, {Lk:.3g}]^2 x mass interval [{mlo!r}, {mhi!r}]')}; "
                    f"root grid identical to check_family's X0 + 2 Lk / n0: {same_grid}")
        allok &= ok
        total += proved
        log(f"  (I) chart of {NAMES[k]} (half-side {Lk:.3g}): Q > 0 on {proved} boxes, {sk_cell} outside "
            f"the cell, {sk_D} inside D (tau > t0, interval), {depth} rounds, {msplits} mass splits so far; "
            f"{'all covered' if not failed else f'{failed_n} boxes not proved, e.g. {failed}'}{part}")
    return allok, total, minQ, parts


def exact_bounds(lo_s, hi_s):
    if not (isinstance(lo_s, str) and isinstance(hi_s, str)):
        raise ValueError("mass endpoints must be decimal strings")
    return float_enclosure(Fraction(lo_s), Fraction(hi_s))


def float_enclosure(lo, hi):
    if not (0 < lo < hi):
        raise ValueError(f"bad mass interval {lo}, {hi}")
    flo = float(lo)
    while Fraction(flo) > lo:
        flo = float(np.nextafter(flo, -INF))
    fhi = float(hi)
    while Fraction(fhi) < hi:
        fhi = float(np.nextafter(fhi, INF))
    return lo, hi, flo, fhi


def load_tau(path):
    raw = open(path, "rb").read()
    tau = json.loads(raw.decode("utf-8"))
    mons = [tuple(int(v) for v in mm) for mm in tau["monomials"]]
    if not mons or not all(len(mm) == 2 and mm[0] >= 0 and mm[1] >= 0 for mm in mons):
        raise ValueError("bad monomials")
    coef = [float(c) for c in tau["coef"]]
    if len(coef) != len(mons) or not all(math.isfinite(c) for c in coef) or not math.isfinite(float(tau["t0"])):
        raise ValueError("bad coefficients or t0")
    return dict(t0=float(tau["t0"]), monomials=mons, coef=coef), hashlib.sha256(raw).hexdigest()


def check_entry(entry, tau, log=print, maxdepth=SEARCH_II["maxdepth"], max_rest=SEARCH_II["max_rest"]):
    lo, hi, flo, fhi = exact_bounds(*entry["m"])
    kreq = float(Fraction(entry["kreq"]))
    if not kreq >= 0:
        raise ValueError("kreq must be >= 0")
    L = tuple(float(v) for v in entry["L"])
    m = (1.0, 1.0, (flo, fhi))
    sym, eq, even = symmetry_gate(m, tau)
    log(f"  m3 in [{entry['m'][0]}, {entry['m'][1]}] (exact decimals, enclosed by [{flo!r}, {fhi!r}]), m1 = m2 = 1; "
        f"tau {entry['tau']}, {len(tau['coef'])} monomials, t0 = {tau['t0']!r}; kreq {entry['kreq']} (= {kreq!r}); "
        f"rectangle {L}; I_split {int(entry.get('I_split', 1))}; C23 by symmetry: {sym} (m1 == m2 as floats: {eq}, "
        f"every xi-exponent of P even: {even})")
    t = time.time()
    r = check_II(m, tau, L, maxdepth=maxdepth, max_rest=max_rest, kreq=kreq, log=log, n0=SEARCH_II["n0"])
    t2 = time.time() - t
    log(f"  (II') {'PROVED' if r['ok'] else 'NOT PROVED'}; {r['proved']} boxes proved, {r['discarded']} discarded, "
        f"{r['depth']} rounds (space level {r['max_space_level']}, {r['mass_splits']} mass splits), {t2:.1f} s; T <= {r['maxT']:.4e}, tau_u >= {r['mintu']:.4f}, k_g/r^2 >= {r['mink']:.4e} "
        f"(acceptance: T.hi < 0, tau_u.lo > 0, -T.hi >= {kreq} (sqrt(2F)|grad tau|^3).hi); on the boxes wholly in D: "
        f"T <= {r['maxT_D']:.4e}, k_g/r^2 >= {r['mink_D']:.4e}")
    log(f"    worst box (xi, eta, side) {r['worst_at']}; per level {r['per_depth']}")
    if r["counter"] is not None:
        c = r["counter"]
        log(f"    certified counterexample, search stopped: box centre {c['centre']}, side {c['side']:.3g}, mass "
            f"[{c['mass'][0]!r}, {c['mass'][1]!r}], certainly in D (tau.lo - t0 = {c['tau_margin']:+.3e}); T over the "
            f"piece in [{c['T'][0]:+.4e}, {c['T'][1]:+.4e}], tau_u in [{c['tu'][0]:+.4f}, {c['tu'][1]:+.4f}], T at the "
            f"mid mass {c['mc']!r} in [{c['Tc'][0]:+.4e}, {c['Tc'][1]:+.4e}]; box contains C12: {c['origin']}")
    if not r["ok"] and "failed_n" in r:
        log(f"    {r['failed_n']} boxes not proved at r in {r['failed_r']}, angle in {r['failed_th']}, "
            f"a failed box contains C12: {r['failed_origin']}; e.g. (xi, eta, T.hi) {r['failed_sample']}")
    okI, nI, minQ = None, 0, None
    tI = 0.0
    nsplit = int(entry.get("I_split", 1))
    if not nsplit >= 1:
        raise ValueError("I_split must be >= 1")
    parts_I = []
    if r["ok"]:
        t = time.time()
        okI, minQ = True, INF
        for j in range(nsplit):
            a, b = lo + (hi - lo) * j / nsplit, lo + (hi - lo) * (j + 1) / nsplit
            _, _, fa, fb = float_enclosure(a, b)
            if nsplit > 1:
                log(f"  (I) on m3 in [{a}, {b}] (exact), enclosed by [{fa!r}, {fb!r}]:")
            okj, nj, qj, pj = check_I((1.0, 1.0, (fa, fb)), tau, L, log=log, **SEARCH_I)
            parts_I += pj
            okI &= okj
            nI += nj
            minQ = min(minQ, qj)
            if not okj:
                break
        tI = time.time() - t
        log(f"  (I) K < 0 outside D: {'PROVED' if okI else 'NOT PROVED'} on {nsplit} equal subinterval(s) "
            f"({nI} boxes, min Q.lo {minQ:.3e}, {tI:.1f} s)")
    pII = r["partition"]
    return dict(tau=entry["tau"], m=list(entry["m"]), kreq=entry["kreq"], L=list(L), I_split=nsplit, ok_II=bool(r["ok"]),
                ok_I=okI, proved=bool(r["ok"] and okI), maxT=r["maxT"], mink=r["mink"], mintu=r["mintu"],
                minQ=minQ, mass_splits=r["mass_splits"], nII=r["proved"], nI=nI, tII=t2, tI=tI,
                failed_origin=r.get("failed_origin"), counter=r["counter"],
                cover_II=None if pII is None else pII["n"], cover_I=sum(p["n"] for _, p in parts_I))


def chain_exact(intervals, lo_s, hi_s):
    lo, hi = Fraction(lo_s), Fraction(hi_s)
    iv = sorted((Fraction(a), Fraction(b), a, b) for a, b in intervals)
    probs = []
    if not lo < hi:
        probs.append(f"claimed range [{lo_s}, {hi_s}] is empty")
    if not iv:
        return False, ["no entries"]
    for a, b, sa, sb in iv:
        if not a < b:
            probs.append(f"entry [{sa}, {sb}] is empty or reversed")
    if iv[0][0] != lo:
        probs.append(f"first entry starts at {iv[0][2]}, the claimed range at {lo_s}")
    for (a0, b0, _, sb0), (a1, b1, sa1, _) in zip(iv, iv[1:]):
        if a1 > b0:
            probs.append(f"gap ({sb0}, {sa1}) = ({b0}, {a1})")
        elif a1 < b0:
            probs.append(f"overlap: an entry starts at {sa1} before the previous one ends at {sb0}")
    if iv[-1][1] != hi:
        probs.append(f"last entry ends at {iv[-1][3]}, the claimed range at {hi_s}")
    return not probs, probs


def md5_file(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def md5_source(funcs):
    return hashlib.md5("".join(inspect.getsource(f) for f in funcs).encode("utf-8")).hexdigest()


ENTRY_KEYS = {"tau", "m", "kreq", "L", "I_split"}


def stage_F0(certdir, log):
    t = time.time()
    fails = []
    code = os.path.abspath(__file__)
    log(f"STAGE F0: inputs; checker {os.path.basename(code)} md5 {md5_file(code)} sha256 {sha256_file(code)}; "
        f"source md5 of the proof functions {md5_source(PROOF_FUNCS)}; search (II') {SEARCH_II}, (I) {SEARCH_I}")
    hp = os.path.join(certdir, "HEADER.json")
    try:
        header = json.load(open(hp, encoding="utf-8"))
        files = header["files"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        return None, [f"F0: header {hp} unreadable ({e})"]
    log(f"  header {os.path.relpath(hp, ROOT)}: md5 {md5_file(hp)}, sha256 {sha256_file(hp)}, {len(files)} files")
    for e in files:
        if not isinstance(e, dict) or not isinstance(e.get("file"), str) or os.path.basename(e["file"]) != e["file"]:
            fails.append(f"F0: header entry {e} is not a plain file name")
            continue
        p = os.path.join(certdir, e["file"])
        if not os.path.exists(p):
            fails.append(f"F0: {e['file']} listed in the header is missing")
            continue
        h = sha256_file(p)
        good = h == e.get("sha256")
        log(f"    {e['file']} ({e.get('kind')}): md5 {md5_file(p)}, sha256 {h} {'= header' if good else '!= header ' + str(e.get('sha256'))}")
        if not good:
            fails.append(f"F0: sha256 of {e['file']} is {h}, header says {e.get('sha256')}")
    if fails:
        return None, fails
    mans = [e["file"] for e in files if e.get("kind") == "manifest"]
    taus_h = [e["file"] for e in files if e.get("kind") == "tau"]
    other = [e["file"] for e in files if e.get("kind") not in ("manifest", "tau")]
    if len(mans) != 1:
        fails.append(f"F0: the header lists {len(mans)} manifests, exactly one is required")
    if other:
        fails.append(f"F0: header files of unknown kind: {other}")
    if fails:
        return None, fails
    try:
        man = json.load(open(os.path.join(certdir, mans[0]), encoding="utf-8"))
        cover = man["cover"]
        ents = man["entries"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        return None, [f"F0: manifest {mans[0]} malformed ({e})"]
    if not (isinstance(cover, list) and len(cover) == 2 and all(isinstance(v, str) for v in cover)):
        fails.append("F0: manifest cover must be two decimal strings")
    if not isinstance(ents, list) or not ents:
        fails.append("F0: manifest has no entries")
    if fails:
        return None, fails
    taus = {}
    for name in taus_h:
        try:
            tau, sha = load_tau(os.path.join(certdir, name))
        except (OSError, ValueError, KeyError, TypeError) as e:
            fails.append(f"F0: tau file {name} malformed ({e})")
            continue
        taus[name] = (tau, sha)
        log(f"    tau {name}: {len(tau['coef'])} monomials {tau['monomials']}, t0 = {tau['t0']!r}; every xi-exponent "
            f"even: {all(i % 2 == 0 for i, _ in tau['monomials'])}")
    for q, e in enumerate(ents):
        where = f"F0: manifest entry {q}"
        try:
            if not isinstance(e, dict):
                raise ValueError("not an object")
            extra = sorted(set(e) - ENTRY_KEYS)
            if extra:
                log(f"    entry {q}: fields {extra} are not inputs of the check and are ignored")
            if e["tau"] not in taus:
                raise ValueError(f"tau {e['tau']!r} is not a tau file of the header")
            if not (isinstance(e["m"], list) and len(e["m"]) == 2 and all(isinstance(v, str) for v in e["m"])):
                raise ValueError("m must be two decimal strings")
            lo, hi = Fraction(e["m"][0]), Fraction(e["m"][1])
            if not 0 < lo < hi:
                raise ValueError("m must satisfy 0 < lo < hi")
            if not isinstance(e["kreq"], str) or not Fraction(e["kreq"]) >= 0:
                raise ValueError("kreq must be a decimal string >= 0")
            L = [float(v) for v in e["L"]]
            if len(L) != 4 or not all(math.isfinite(v) for v in L) or not (L[0] < 0 < L[1] and L[2] < 0 < L[3]):
                raise ValueError("L must be a rectangle [x0, x1, y0, y1] with 0 in its interior")
            if not (isinstance(e.get("I_split", 1), int) and e.get("I_split", 1) >= 1):
                raise ValueError("I_split must be an integer >= 1")
        except (KeyError, TypeError, ValueError, ZeroDivisionError) as ex:
            fails.append(f"{where} malformed ({ex})")
    unused = sorted(set(taus) - {e.get("tau") for e in ents if isinstance(e, dict)})
    log(f"  manifest {mans[0]}: claimed range m3 in [{cover[0]}, {cover[1]}], {len(ents)} entries; tau files used: "
        f"{sorted({e.get('tau') for e in ents if isinstance(e, dict)})}; listed but unused: {unused}")
    log(f"STAGE F0 {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return dict(man=man, taus=taus, manifest=mans[0]), fails


def stage_F1(man, log):
    t = time.time()
    ents = man["entries"]
    ok, probs = chain_exact([e["m"] for e in ents], *man["cover"])
    log(f"STAGE F1: chaining of the mass endpoints, exact rationals; source md5 {md5_source([stage_F1, chain_exact])}")
    srt = sorted(ents, key=lambda e: Fraction(e["m"][0]))
    log(f"  sorted endpoints: {', '.join([srt[0]['m'][0]] + [e['m'][1] for e in srt])}")
    log(f"  [{man['cover'][0]}, {man['cover'][1]}] is the union of the {len(ents)} closed entries, consecutive entries "
        f"sharing exactly one endpoint (no gap, no overlap): {ok}" + ("" if ok else f"; {'; '.join(probs)}"))
    log(f"STAGE F1 {'PASS' if ok else 'FAIL'} ({time.time() - t:.1f} s)")
    return [] if ok else [f"F1: {p}" for p in probs]


def stage_F2(certdir, inp, sel, log):
    man, taus = inp["man"], inp["taus"]
    ents = man["entries"]
    fails = []
    results = []
    log(f"STAGE F2: every selected entry recomputed from scratch, (II') then (I); source md5 "
        f"{md5_source(PROOF_FUNCS)}; entries {'all ' + str(len(ents)) if sel is None else sel}")
    for q, e in enumerate(ents):
        if sel is not None and q not in sel:
            continue
        t = time.time()
        log(f"[entry {q + 1}/{len(ents)}] m3 in [{e['m'][0]}, {e['m'][1]}], tau {e['tau']} (sha256 {taus[e['tau']][1]})")
        try:
            r = check_entry(e, taus[e["tau"]][0], log=log)
        except (ValueError, RuntimeError, ZeroDivisionError) as ex:
            fails.append(f"F2: entry {q} [{e['m'][0]}, {e['m'][1]}]: error {ex}")
            log(f"  entry ERROR: {ex}")
            continue
        results.append((q, r))
        why = []
        if not r["ok_II"]:
            why.append("(II') not proved" + (" (certified counterexample" + (", box contains C12)" if r["counter"]["origin"] else ")") if r["counter"] else "")
                       + (", a failed box contains C12" if r.get("failed_origin") else ""))
        elif not r["ok_I"]:
            why.append("(I) not proved")
        log(f"  entry {q} [{e['m'][0]}, {e['m'][1]}]: {'PROVED' if r['proved'] else 'NOT PROVED: ' + '; '.join(why)} "
            f"({time.time() - t:.1f} s)")
        if not r["proved"]:
            fails.append(f"F2: entry {q} [{e['m'][0]}, {e['m'][1]}]: {'; '.join(why)}")
    if results:
        rs = [r for _, r in results if r["proved"]]
        if rs:
            log(f"  over the {len(rs)} proved entries: k_g/r^2 >= {min(r['mink'] for r in rs):.4e}, T <= "
                f"{max(r['maxT'] for r in rs):.4e}, tau_u >= {min(r['mintu'] for r in rs):.4f}, min Q.lo "
                f"{min(r['minQ'] for r in rs):.3e}; boxes (II') {sum(r['nII'] for r in rs)}, (I) {sum(r['nI'] for r in rs)}; "
                f"leaves checked (II') {sum(r['cover_II'] for r in rs)}, (I) {sum(r['cover_I'] for r in rs)}; "
                f"{sum(r['tII'] + r['tI'] for r in rs) / 60:.1f} min")
        for tn in sorted({r["tau"] for _, r in results}):
            mk = [r for _, r in results if r["tau"] == tn and r["proved"]]
            if mk:
                log(f"  tau {tn}: proved on {len(mk)} entries; kreq {sorted({r['kreq'] for r in mk})}; "
                    f"tau_u >= {min(r['mintu'] for r in mk):.4f}; rectangles {sorted({tuple(r['L']) for r in mk})}")
    log(f"STAGE F2 {'PASS' if not fails else 'FAIL'}")
    return fails


def parse_entries(s, n):
    if s.lower() == "none":
        return []
    out = sorted({int(v) for v in s.split(",")})
    if any(not 0 <= v < n for v in out):
        raise ValueError(f"entry index outside 0..{n - 1}")
    return out


def main():
    args = sys.argv[1:]
    if not args or args[0].startswith("--"):
        print("usage: python verify/waist_family_check.py <family_certificate_dir> [--entries 0,9,17 | none]")
        sys.exit(2)
    certdir = os.path.abspath(args[0])
    t = time.time()
    print(f"stage F, the family (1, 1, m): python {platform.python_version()} numpy {np.__version__} "
          f"{platform.platform()}; certificates {certdir}; arguments {args[1:]}", flush=True)

    def log(s):
        print(s, flush=True)
    inp, fails = stage_F0(certdir, log)
    if fails:
        for f in fails:
            log("  " + f)
        log(f"CHECK F FAIL stage F0: {fails[0]} ({time.time() - t:.1f} s)")
        sys.exit(1)
    man = inp["man"]
    n = len(man["entries"])
    sel = None
    if "--entries" in args:
        try:
            sel = parse_entries(args[args.index("--entries") + 1], n)
        except (IndexError, ValueError) as e:
            log(f"CHECK F FAIL: bad --entries ({e})")
            sys.exit(2)
    fails += stage_F1(man, log)
    fails += stage_F2(certdir, inp, sel, log)
    dt = time.time() - t
    claim = (f"for every m3 in [{man['cover'][0]}, {man['cover'][1]}] and masses (1, 1, m3), (a)-(c) of the family "
             f"proposition with the tau, rectangle and kappa = kreq of an entry containing m3")
    if fails:
        for f in fails:
            log("  FAIL " + f)
        log(f"CHECK F FAIL stage {', '.join(sorted({f.split(':')[0] for f in fails}))}: {fails[0]} ({dt:.1f} s)")
        sys.exit(1)
    if sel is None:
        log(f"CHECK F PASS: {claim}; all {n} entries recomputed ({dt:.1f} s)")
    else:
        log(f"CHECK F PARTIAL PASS (entries {sel} of {n} recomputed; not a check of the whole claim) ({dt:.1f} s)")


PROOF_FUNCS = [Iv, _log_point, iv_log, Jet, D1, masses_iv, coeffs, frames, base_jets, chart_w_V, P_value, tau_value,
               poly_derivs, T_formula, _ingredients, T_and_tu, coeffs_dm3, Vm_jet, T_dm3, T_mass_centred, tau_mv,
               evaluate_Q, outside_cell, inside_D, mass_pieces, root_grid, take, join_leaves, split_space, refine,
               dyadic_edges, tiling, exact_volume, check_cover, check_II, symmetry_gate, check_I, exact_bounds,
               float_enclosure, load_tau, check_entry]


if __name__ == "__main__":
    main()
