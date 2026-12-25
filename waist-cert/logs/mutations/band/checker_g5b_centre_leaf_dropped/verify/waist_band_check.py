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
CODE_DISCARDED, CODE_PROVED, CODE_OUTSIDE, CODE_IN_D, CODE_CENTRE = 0, 1, 2, 3, 4
CODE_NAMES = {CODE_DISCARDED: "discarded (tau < t0)", CODE_PROVED: "proved", CODE_OUTSIDE: "outside the cell",
              CODE_IN_D: "inside D", CODE_CENTRE: "set aside as a root cell of the centre box B0"}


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
            np.concatenate([P0, P0, P0, P0, c0, cm]), np.concatenate([P1, P1, P1, P1, cm, c1]),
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


def check_II(m, tau, L, n0=64, maxdepth=16, max_rest=3_000_000, kreq=0.0, log=print, centre=None):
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
    n_centre = 0
    if centre is not None:
        ci0, ci1, cj0, cj1 = centre
        cen = (I0 >= ci0) & (I0 < ci1) & (J0 >= cj0) & (J0 < cj1)
        n_centre = int(cen.sum())
        leaves.append(take(cen, CODE_CENTRE, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))
        keep = ~cen
        X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = (a[keep] for a in (X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK))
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
               per_depth=per_depth, counter=counter, n_centre=n_centre, gx=gx, gy=gy)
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
        p = check_cover(join_leaves(leaves), gx, gy, mlo, mhi,
                        (CODE_DISCARDED, CODE_PROVED) + (() if centre is None else (CODE_CENTRE,)))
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


def md5_file(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def md5_source(funcs):
    return hashlib.md5("".join(inspect.getsource(f) for f in funcs).encode("utf-8")).hexdigest()




class J2(Jet):
    __slots__ = ()

    def __add__(self, o):
        if not isinstance(o, Jet):
            return J2(self.v + o, self.x, self.y, self.xx, self.xy, self.yy)
        return J2(self.v + o.v, self.x + o.x, self.y + o.y, self.xx + o.xx, self.xy + o.xy, self.yy + o.yy)

    __radd__ = __add__

    def __neg__(self):
        return J2(-self.v, -self.x, -self.y, -self.xx, -self.xy, -self.yy)

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, Jet):
            o = _iv(o)
            return J2(self.v * o, self.x * o, self.y * o, self.xx * o, self.xy * o, self.yy * o)
        f, g = self, o
        return J2(f.v * g.v, f.x * g.v + f.v * g.x, f.y * g.v + f.v * g.y,
                  f.xx * g.v + 2.0 * (f.x * g.x) + f.v * g.xx,
                  f.xy * g.v + f.x * g.y + f.y * g.x + f.v * g.xy,
                  f.yy * g.v + 2.0 * (f.y * g.y) + f.v * g.yy)

    __rmul__ = __mul__

    def recip(self):
        h = self.v.recip()
        h2 = h.sq()
        h3 = h2 * h
        return J2(h, -(self.x * h2), -(self.y * h2),
                  2.0 * (self.x.sq() * h3) - self.xx * h2,
                  2.0 * (self.x * self.y * h3) - self.xy * h2,
                  2.0 * (self.y.sq() * h3) - self.yy * h2)

    def sq(self):
        return J2(self.v.sq(), 2.0 * (self.v * self.x), 2.0 * (self.v * self.y),
                  2.0 * (self.x.sq() + self.v * self.xx), 2.0 * (self.x * self.y + self.v * self.xy),
                  2.0 * (self.y.sq() + self.v * self.yy))


class TJ:
    __slots__ = ("n", "c")

    def __init__(self, n, c):
        self.n, self.c = n, c

    @staticmethod
    def keys(n):
        return [(i, t - i) for t in range(n + 1) for i in range(t, -1, -1)]

    @staticmethod
    def const(n, v, shape):
        c = {k: Iv(np.zeros(shape)) for k in TJ.keys(n)}
        c[(0, 0)] = _iv(v) + Iv(np.zeros(shape))
        return TJ(n, c)

    @staticmethod
    def var(n, v, which):
        t = TJ.const(n, v, v.lo.shape)
        if n >= 1:
            t.c[(1, 0) if which == 0 else (0, 1)] = Iv(np.ones(v.lo.shape))
        return t

    def __add__(self, o):
        if not isinstance(o, TJ):
            c = dict(self.c)
            c[(0, 0)] = c[(0, 0)] + o
            return TJ(self.n, c)
        return TJ(self.n, {k: self.c[k] + o.c[k] for k in self.c})

    __radd__ = __add__

    def __neg__(self):
        return TJ(self.n, {k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, TJ):
            o = _iv(o)
            return TJ(self.n, {k: v * o for k, v in self.c.items()})
        c = {}
        for (i, j) in TJ.keys(self.n):
            acc = None
            for a in range(i + 1):
                for b in range(j + 1):
                    t = self.c[(a, b)] * o.c[(i - a, j - b)]
                    acc = t if acc is None else acc + t
            c[(i, j)] = acc
        return TJ(self.n, c)

    __rmul__ = __mul__

    def recip(self):
        g0 = self.c[(0, 0)].recip()
        g = {(0, 0): g0}
        for (i, j) in TJ.keys(self.n)[1:]:
            acc = None
            for (a, b), gv in g.items():
                if a <= i and b <= j:
                    t = gv * self.c[(i - a, j - b)]
                    acc = t if acc is None else acc + t
            g[(i, j)] = -(acc * g0)
        return TJ(self.n, g)

    def deriv(self, a, b):
        return self.c[(a, b)] * float(math.factorial(a) * math.factorial(b))


def V_taylor(co, fr, X, Y, n):
    xi = TJ.var(n, X, 0)
    r2 = TJ.const(n, X.sq() + Y.sq(), X.lo.shape)
    if n >= 1:
        r2.c[(1, 0)], r2.c[(0, 1)] = 2.0 * X, 2.0 * Y
    if n >= 2:
        r2.c[(2, 0)], r2.c[(0, 2)] = Iv(np.ones(X.lo.shape)), Iv(np.ones(X.lo.shape))
    inv = (r2 + 1.0).recip()
    (c0, c1), (e10, e11) = fr[0]
    one_m = 1.0 - r2
    w0 = (xi * (2.0 * e10) + one_m * c0) * inv
    w1 = (xi * (2.0 * e11) + one_m * c1) * inv
    V = None
    for p in (1, 2):
        cp, ap, bp = co[p]
        t = (w0 * bp[0] + w1 * bp[1] + ap).recip() * cp
        V = t if V is None else V + t
    return V


def centre_hessian(co, fr, tau, X0, X1, Y0, Y1):
    X, Y = Iv(X0, X1), Iv(Y0, Y1)
    Vt = V_taylor(co, fr, X, Y, 3)
    dV = {k: Vt.deriv(*k) for k in TJ.keys(3)}
    Pd = poly_derivs(tau, X, Y, 4)
    o, z = Iv(np.ones(X0.shape)), Iv(np.zeros(X0.shape))

    def j2(d, a, b):
        return J2(d[(a, b)], d[(a + 1, b)], d[(a, b + 1)], d[(a + 2, b)], d[(a + 1, b + 1)], d[(a, b + 2)])
    c12, a12, _ = co[0]
    T, tu, _, _ = T_formula(J2(X, o, z, z, z, z), J2(Y, z, o, z, z, z), j2(Pd, 0, 0), j2(Pd, 1, 0), j2(Pd, 0, 1),
                            j2(Pd, 2, 0), j2(Pd, 1, 1), j2(Pd, 0, 2), j2(dV, 0, 0), j2(dV, 1, 0), j2(dV, 0, 1),
                            c12, a12)
    det = T.xx * T.yy - T.xy.sq()
    return dict(T=T.v, Txx=T.xx, Txy=T.xy, Tyy=T.yy, det=det, tu=tu.v)


def hessian_ok(H):
    return (H["Txx"].hi < 0) & (H["Tyy"].hi < 0) & (H["det"].lo > 0) & (H["tu"].lo > 0)


def hessian_refuted(H):
    return (H["Txx"].lo > 0) | (H["Tyy"].lo > 0) | (H["det"].hi < 0) | (H["tu"].hi < 0)


def check_centre(m, tau, gxc, gyc, mindepth=4, maxdepth=10, max_rest=20_000, log=print):
    mlo, mhi = float(m[2][0]), float(m[2][1])
    nx, ny = gxc.size - 1, gyc.size - 1
    X0, Y0 = np.meshgrid(gxc[:-1], gyc[:-1], indexing="ij")
    X1, Y1 = np.meshgrid(gxc[1:], gyc[1:], indexing="ij")
    I0, J0 = np.meshgrid(np.arange(nx, dtype=np.int64), np.arange(ny, dtype=np.int64), indexing="ij")
    X0, Y0, X1, Y1, I0, J0 = X0.ravel(), Y0.ravel(), X1.ravel(), Y1.ravel(), I0.ravel(), J0.ravel()
    M0, M1 = np.full(X0.size, mlo), np.full(X0.size, mhi)
    SL, ML, KK = np.zeros(X0.size, np.int64), np.zeros(X0.size, np.int64), np.zeros(X0.size, np.int64)
    worst = dict(Txx=-INF, Tyy=-INF, det=INF, tu=INF, Tmax=-INF)
    leaves, per_depth, accepted = [], [], []
    depth = mass_splits = proved = 0
    failed = counter = None
    while X0.size:
        co = coeffs((m[0], m[1], (M0, M1)))
        H = centre_hessian(co, frames(co), tau, X0, X1, Y0, Y1)
        good = hessian_ok(H) & (SL >= mindepth)
        cx, cy, mm = 0.5 * (X0 + X1), 0.5 * (Y0 + Y1), 0.5 * (M0 + M1)
        cop = coeffs((m[0], m[1], (mm, mm)))
        Hp = centre_hessian(cop, frames(cop), tau, cx, cx, cy, cy)
        bad = hessian_refuted(Hp)
        if bad.any():
            q = int(np.flatnonzero(bad)[0])
            counter = dict(point=(float(cx[q]), float(cy[q])), mass=float(mm[q]),
                           **{k: (float(Hp[k].lo[q]), float(Hp[k].hi[q])) for k in ("Txx", "Tyy", "Txy", "det", "tu")})
            failed = int(bad.sum())
            break
        if good.any():
            worst["Txx"] = max(worst["Txx"], float(H["Txx"].hi[good].max()))
            worst["Tyy"] = max(worst["Tyy"], float(H["Tyy"].hi[good].max()))
            worst["det"] = min(worst["det"], float(H["det"].lo[good].min()))
            worst["tu"] = min(worst["tu"], float(H["tu"].lo[good].min()))
            worst["Tmax"] = max(worst["Tmax"], float(H["T"].hi[good].max()))
        proved += int(good.sum())
        leaves.append(take(good & (np.arange(good.size) != int(np.argmax(good))), CODE_PROVED, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))
        accepted.append({k: (H[k].lo[good], H[k].hi[good]) for k in CENTRE_KEYS})
        rest = ~good
        per_depth.append((depth, int(good.sum()), int(rest.sum())))
        if not rest.any():
            break
        Hm = centre_hessian(cop, frames(cop), tau, X0, X1, Y0, Y1)
        ms = rest & (SL >= mindepth) & hessian_ok(Hm) & (M1 > M0) & (ML < 24)
        sp = rest & ~ms
        if np.any(SL[sp] >= maxdepth) or rest.sum() > max_rest:
            failed = int(rest.sum())
            break
        mass_splits += int(ms.sum())
        X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = refine(ms, sp, X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK)
        depth += 1
    res = dict(ok=failed is None, proved=proved, depth=depth, mass_splits=mass_splits, worst=worst,
               per_depth=per_depth, counter=counter, failed_n=failed, partition=None, leaves=leaves,
               accepted={k: tuple(np.concatenate([a[k][q] for a in accepted]) if accepted else np.zeros(0)
                                  for q in (0, 1)) for k in CENTRE_KEYS})
    if failed is None:
        p = check_cover(join_leaves(leaves), gxc, gyc, mlo, mhi, (CODE_PROVED,))
        res["partition"] = p
        res["ok"] = p["ok"]
        log(f"  (c3) cover: {cover_text(p, f'B0 x mass interval [{mlo!r}, {mhi!r}]')}")
    return res


def reread_centre(m, tau, L, centre, lv, accepted, chunk=65_536):
    t = time.time()
    i0, i1, j0, j1 = centre
    n0 = SEARCH_II["n0"]
    gxc = root_grid(L[0], L[1], n0)[i0:i1 + 1]
    gyc = root_grid(L[2], L[3], n0)[j0:j1 + 1]
    mlo, mhi = float(m[2][0]), float(m[2][1])
    n = int(lv["code"].size)
    probs = []
    if n == 0:
        probs.append("no accepted leaves")
    if not np.all(lv["code"] == CODE_PROVED):
        probs.append(f"{int((lv['code'] != CODE_PROVED).sum())} leaves not marked proved")
    if any(accepted[k][q].size != n for k in CENTRE_KEYS for q in (0, 1)):
        probs.append(f"the search recorded {[accepted[k][0].size for k in CENTRE_KEYS]} accepted enclosures for {n} "
                     f"leaves")
    worst = dict(Txx=-INF, Tyy=-INF, det=INF, tu=INF, Tmax=-INF)
    n_ok = n_same = 0
    if not probs:
        for a in range(0, n, chunk):
            b = min(n, a + chunk)
            M0, M1 = lv["M0"][a:b], lv["M1"][a:b]
            co = coeffs((m[0], m[1], (M0, M1)))
            H = centre_hessian(co, frames(co), tau, lv["X0"][a:b], lv["X1"][a:b], lv["Y0"][a:b], lv["Y1"][a:b])
            n_ok += int(hessian_ok(H).sum())
            same = np.ones(b - a, bool)
            for k in CENTRE_KEYS:
                same &= (H[k].lo == accepted[k][0][a:b]) & (H[k].hi == accepted[k][1][a:b])
            n_same += int(same.sum())
            worst["Txx"] = max(worst["Txx"], float(H["Txx"].hi.max()))
            worst["Tyy"] = max(worst["Tyy"], float(H["Tyy"].hi.max()))
            worst["det"] = min(worst["det"], float(H["det"].lo.min()))
            worst["tu"] = min(worst["tu"], float(H["tu"].lo.min()))
            worst["Tmax"] = max(worst["Tmax"], float(H["T"].hi.max()))
        if n_ok != n:
            probs.append(f"Hess T is not certified negative definite (or tau_u > 0) on {n - n_ok} of {n} leaves "
                         f"re-evaluated with their own box and mass interval")
        if n_same != n:
            probs.append(f"on {n - n_same} of {n} leaves the re-evaluated enclosures of {', '.join(CENTRE_KEYS)} "
                         f"differ from the enclosures the search accepted (the search did not evaluate the box and "
                         f"mass interval it recorded)")
    p = check_cover(lv, gxc, gyc, mlo, mhi, (CODE_PROVED,)) if n else None
    if p is not None and not p["ok"]:
        probs.append("the leaves do not partition the B0 re-built from the manifest x mass interval")
    return dict(ok=not probs, probs=probs, n=n, n_ok=n_ok, n_same=n_same, worst=worst, cover=p, gxc=gxc, gyc=gyc,
                t=time.time() - t)


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_add(p, q):
    n = max(len(p), len(q))
    return poly_trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])


def poly_mul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return poly_trim(out)


def poly_eval(p, x):
    return sum(c * x ** i for i, c in enumerate(p))


class RatFn:
    __slots__ = ("n", "d")

    def __init__(self, n, d=(Fraction(1),)):
        self.n, self.d = poly_trim([Fraction(c) for c in n]), poly_trim([Fraction(c) for c in d])
        if self.d == [0]:
            raise ZeroDivisionError("zero denominator")

    @staticmethod
    def of(x):
        return x if isinstance(x, RatFn) else RatFn([Fraction(x)])

    def __add__(self, o):
        o = RatFn.of(o)
        return RatFn(poly_add(poly_mul(self.n, o.d), poly_mul(o.n, self.d)), poly_mul(self.d, o.d))

    __radd__ = __add__

    def __neg__(self):
        return RatFn([-c for c in self.n], self.d)

    def __sub__(self, o):
        return self + (-RatFn.of(o))

    def __rsub__(self, o):
        return RatFn.of(o) - self

    def __mul__(self, o):
        o = RatFn.of(o)
        return RatFn(poly_mul(self.n, o.n), poly_mul(self.d, o.d))

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = RatFn.of(o)
        return RatFn(poly_mul(self.n, o.d), poly_mul(self.d, o.n))

    def __rtruediv__(self, o):
        return RatFn.of(o) / self


def centre_T0_exact(m1, m2):
    m3 = RatFn([0, 1])
    M12 = m1 + m2
    M = m3 + M12
    mu12 = m1 * m2 / M12
    mu3 = m3 * M12 / M
    A2 = 1 / mu3
    out = [(m1 * m2, 1 / (2 * mu12))]
    for c, B2 in ((m1 * m3, m2 * m2 / (M12 * M12 * mu12)), (m2 * m3, m1 * m1 / (M12 * M12 * mu12))):
        out.append((c, (A2 + B2) * Fraction(1, 2), (B2 - A2) * Fraction(1, 2)))
    c12, a12 = out[0]
    w0 = -1
    V0 = RatFn([0])
    for c, a, b0 in out[1:]:
        V0 = V0 + c / (b0 * w0 + a)
    F0 = c12 / (2 * a12)
    Psi0 = 2 * V0 - c12 / a12
    return -Psi0 / (2 * F0)


QSTAR = [Fraction(-2), Fraction(-1), Fraction(8)]


def gate_c1(lo, hi, m1, m2, log):
    T0 = centre_T0_exact(m1, m2)
    ident = poly_add(poly_mul(T0.n, [Fraction(2), Fraction(1)]), poly_mul(QSTAR, T0.d)) == [0]
    qlo, qhi = poly_eval(QSTAR, lo), poly_eval(QSTAR, hi)
    one_pos_root = QSTAR[0] < 0 < QSTAR[2]
    a, b = Fraction("0.56639"), Fraction("0.566392")
    bracket = poly_eval(QSTAR, a) < 0 < poly_eval(QSTAR, b)
    log(f"  T(0, m) is computed by centre_T0_exact, a separate exact rational re-implementation of eq:T at zeta = 0, "
        f"not by the checker's interval formulas (coeffs, chart_w_V, T_formula are not used here): it re-derives the "
        f"pair constants c, a, b0 from m1, m2, m as rational functions of m (B^2 written as m_j^2/(M12^2 mu12)) and "
        f"evaluates eq:T at r2 = 0, w0 = -1, w1 = 0, where tau_u = 1, tau_chi = 0, H_chichi = 0, so T = p_u = "
        f"-Psi/(2F); with m1 = {m1}, m2 = {m2}: numerator {[str(c) for c in T0.n]}, denominator "
        f"{[str(c) for c in T0.d]} (coefficients of 1, m, m^2, ...)")
    log(f"  checked against the closed form T(0, m) = -(8 m^2 - m - 2)/(m + 2) (BAND.md; re-derived independently by "
        f"sympy from the physical body positions in the stage G review, waist-greview/c1_identity.py), as the "
        f"identity T(0, m) (m + 2) = -(8 m^2 - m - 2) of polynomials over Q: {ident}; G3 also checks that the "
        f"checker's interval T at zeta = 0 contains this exact value at both float mass ends")
    log(f"  q(m) = 8 m^2 - m - 2 has q(0) = -2 < 0 < 8 = leading coefficient, so exactly one positive root m* = "
        f"(1 + sqrt 65)/16, and for rational m > 0: T(0, m) <= 0 <=> q(m) >= 0 <=> m >= m*: {one_pos_root}; "
        f"q(0.56639) < 0 < q(0.566392), so 0.56639 < m* < 0.566392: {bracket}")
    log(f"  at the ends of the mass interval: q({lo}) = {qlo} ({'>= 0' if qlo >= 0 else '< 0'}), q({hi}) = {qhi} "
        f"({'>= 0' if qhi >= 0 else '< 0'}); T(0, {lo}) = {-qlo / (lo + 2)}, T(0, {hi}) = {-qhi / (hi + 2)} (exact)")
    ok = ident and one_pos_root and bracket and qhi > 0
    return ok, qlo < 0


def gate_c2(m1, m2, mfl, tau, log):
    eq = m1 == m2
    ex = all(i % 2 == 0 for i, _ in tau["monomials"])
    ey = all(j % 2 == 0 for _, j in tau["monomials"])
    co = coeffs(mfl)

    def same(u, v):
        return bool(np.array_equal(u.lo, v.lo) and np.array_equal(u.hi, v.hi))
    pair = (same(co[1][0], co[2][0]) and same(co[1][1], co[2][1]) and same(co[1][2][0], co[2][2][0])
            and same(co[1][2][1], -co[2][2][1]))
    odd = [list(mm) for mm in tau["monomials"] if mm[0] % 2 or mm[1] % 2]
    log(f"  m1 = m2 (exact rationals {m1}, {m2}): {eq}; every xi-exponent of P even: {ex}; every eta-exponent even: "
        f"{ey}{'' if not odd else f'; odd monomials {odd}'}; the checker's enclosures of the pairs 13 and 23 have "
        f"equal c, a, b0 and opposite b1 (bit for bit): {pair}")
    ok = eq and ex and ey and pair
    log("  hence V depends on zeta only through r2 = |zeta|^2 and w1 = -2 xi/(1 + r2), and xi -> -xi exchanges the two "
        "pair terms: V and P are even in xi and in eta, both reflections are isometries of g fixing tau, T is even in "
        "xi and in eta, and grad_zeta T(0, m) = 0 for every m" if ok else
        "  the reflection argument for grad T(0) = 0 does not apply")
    return ok


def stage_G0(certdir, log):
    t = time.time()
    code = os.path.abspath(__file__)
    log(f"STAGE G0: inputs; checker {os.path.basename(code)} md5 {md5_file(code)} sha256 {sha256_file(code)}; "
        f"source md5 of the proof functions {md5_source(PROOF_FUNCS)}; search (II') {SEARCH_II}, (I) {SEARCH_I}, "
        f"(c3) {SEARCH_C}")
    hp = os.path.join(certdir, "HEADER.json")
    try:
        header = json.load(open(hp, encoding="utf-8"))
        files = header["files"]
    except (OSError, ValueError, KeyError, TypeError) as e:
        return None, [f"G0: header {hp} unreadable ({e})"]
    log(f"  header {os.path.relpath(hp, ROOT)}: md5 {md5_file(hp)}, sha256 {sha256_file(hp)}, {len(files)} files")
    fails = []
    for e in files:
        if not isinstance(e, dict) or not isinstance(e.get("file"), str) or os.path.basename(e["file"]) != e["file"]:
            fails.append(f"G0: header entry {e} is not a plain file name")
            continue
        p = os.path.join(certdir, e["file"])
        if not os.path.exists(p):
            fails.append(f"G0: {e['file']} listed in the header is missing")
            continue
        h = sha256_file(p)
        good = h == e.get("sha256")
        log(f"    {e['file']} ({e.get('kind')}): md5 {md5_file(p)}, sha256 {h} "
            f"{'= header' if good else '!= header ' + str(e.get('sha256'))}")
        if not good:
            fails.append(f"G0: sha256 of {e['file']} is {h}, header says {e.get('sha256')}")
    if fails:
        return None, fails
    mans = [e["file"] for e in files if e.get("kind") == "manifest"]
    taus_h = [e["file"] for e in files if e.get("kind") == "tau"]
    other = [e["file"] for e in files if e.get("kind") not in ("manifest", "tau")]
    if len(mans) != 1 or len(taus_h) != 1 or other:
        return None, [f"G0: the header must list exactly one manifest and one tau file (manifests {mans}, taus "
                      f"{taus_h}, other {other})"]
    try:
        man = json.load(open(os.path.join(certdir, mans[0]), encoding="utf-8"))
        e = man["entry"]
        extra = sorted(set(e) - ENTRY_KEYS)
        if extra:
            log(f"    entry fields {extra} are not inputs of the check and are ignored")
        if e["tau"] != taus_h[0]:
            raise ValueError(f"tau {e['tau']!r} is not the tau file of the header")
        if not (isinstance(man["m12"], list) and len(man["m12"]) == 2 and all(isinstance(v, str) for v in man["m12"])):
            raise ValueError("m12 must be two decimal strings")
        m1, m2 = Fraction(man["m12"][0]), Fraction(man["m12"][1])
        if not (m1 > 0 and m2 > 0 and Fraction(float(m1)) == m1 and Fraction(float(m2)) == m2):
            raise ValueError("m1, m2 must be positive and exact binary floats")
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
        cc = e["centre_cells"]
        n0 = SEARCH_II["n0"]
        if not (isinstance(cc, list) and len(cc) == 4 and all(isinstance(v, int) for v in cc)
                and 0 <= cc[0] < cc[1] <= n0 and 0 <= cc[2] < cc[3] <= n0):
            raise ValueError(f"centre_cells must be integers 0 <= i0 < i1 <= {n0}, 0 <= j0 < j1 <= {n0}")
        if not (isinstance(man["claim"], list) and len(man["claim"]) == 2
                and all(isinstance(v, str) for v in man["claim"])):
            raise ValueError("claim must be two strings")
        tau, sha = load_tau(os.path.join(certdir, taus_h[0]))
    except (OSError, KeyError, TypeError, ValueError, ZeroDivisionError) as ex:
        return None, [f"G0: manifest {mans[0]} or tau file malformed ({ex})"]
    log(f"    tau {taus_h[0]}: {len(tau['coef'])} monomials {[list(mm) for mm in tau['monomials']]}, "
        f"t0 = {tau['t0']!r}")
    log(f"  manifest {mans[0]}: masses (m1, m2) = ({man['m12'][0]}, {man['m12'][1]}), m3 in [{e['m'][0]}, "
        f"{e['m'][1]}], kreq {e['kreq']}, rectangle {L}, I_split {e.get('I_split', 1)}, centre root cells i in "
        f"[{cc[0]}, {cc[1]}), j in [{cc[2]}, {cc[3]}); claimed range [{man['claim'][0]}, {man['claim'][1]}]")
    log(f"STAGE G0 PASS ({time.time() - t:.1f} s)")
    return dict(man=man, tau=tau, sha=sha, m1=m1, m2=m2, lo=lo, hi=hi, L=tuple(L), centre=tuple(cc)), []


def stage_G1(inp, log):
    t = time.time()
    man, lo, hi = inp["man"], inp["lo"], inp["hi"]
    log(f"STAGE G1: (c1) T(0, m) <= 0, exact rational algebra, no floating point; source md5 "
        f"{md5_source([stage_G1, gate_c1, centre_T0_exact, RatFn, poly_trim, poly_add, poly_mul, poly_eval])}")
    ok, below = gate_c1(lo, hi, inp["m1"], inp["m2"], log)
    fails = []
    if not ok:
        fails.append(f"G1: (c1) gate: T(0, m) <= 0 holds for no m in [{man['entry']['m'][0]}, "
                     f"{man['entry']['m'][1]}] (the upper end is below m* = (1 + sqrt 65)/16), or the identity failed")
    else:
        want = ["m*" if below else man["entry"]["m"][0], man["entry"]["m"][1]]
        if man["claim"] != want:
            fails.append(f"G1: manifest claim {man['claim']} is not the range the gate allows, {want}")
        if below:
            log(f"  the centre statement is restricted to m in [m*, {hi}]: for m in [{lo}, m*) T(0, m) > 0 exactly, "
                f"so T > 0 at points next to C12 (T is continuous) and (b') of Lemma 13' fails; nothing in this run "
                f"is a claim for those masses, where the class (12) is realised (Theorem 7)")
    log(f"STAGE G1 {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails, below


def stage_G2(inp, mfl, log):
    t = time.time()
    log(f"STAGE G2: (c2) grad T(0, m) = 0 by symmetry, checked on the input data; source md5 "
        f"{md5_source([stage_G2, gate_c2])}")
    ok = gate_c2(inp["m1"], inp["m2"], mfl, inp["tau"], log)
    log(f"STAGE G2 {'PASS' if ok else 'FAIL'} ({time.time() - t:.1f} s)")
    return [] if ok else ["G2: (c2) gate: m1 != m2, or a monomial of P odd in xi or in eta, or the pair enclosures "
                          "not symmetric"]


def centre_grids(inp):
    i0, i1, j0, j1 = inp["centre"]
    L = inp["L"]
    gx, gy = root_grid(L[0], L[1], SEARCH_II["n0"]), root_grid(L[2], L[3], SEARCH_II["n0"])
    return gx[i0:i1 + 1], gy[j0:j1 + 1]


def stage_G3(inp, mfl, log):
    t = time.time()
    i0, i1, j0, j1 = inp["centre"]
    gxc, gyc = centre_grids(inp)
    log(f"STAGE G3: (c3) Hess_zeta T negative definite and tau_u > 0 on B0 x [{mfl[2][0]!r}, {mfl[2][1]!r}]; B0 = "
        f"[{float(gxc[0])!r}, {float(gxc[-1])!r}] x [{float(gyc[0])!r}, {float(gyc[-1])!r}], the union of the root cells i in [{i0}, {i1}), j in "
        f"[{j0}, {j1}) of the (II') grid; source md5 "
        f"{md5_source([stage_G3, centre_grids, check_centre, reread_centre, centre_T0_at_floats, centre_hessian, V_taylor, TJ, J2, hessian_ok, hessian_refuted])}")
    inside = bool(gxc[0] < 0 < gxc[-1] and gyc[0] < 0 < gyc[-1])
    log(f"  0 in the interior of B0: {inside}")
    if not inside:
        return ["G3: 0 is not in the interior of B0"], None
    r = check_centre(mfl, inp["tau"], gxc, gyc, log=log, **SEARCH_C)
    w = r["worst"]
    log(f"  (c3) {'PROVED' if r['ok'] else 'NOT PROVED'}: {r['proved']} pieces, {r['depth']} rounds, "
        f"{r['mass_splits']} mass splits, per round (round, proved, open) {r['per_depth']}; on every proved piece "
        f"T_xixi <= {w['Txx']:.4f}, T_etaeta <= {w['Tyy']:.4f}, T_xixi T_etaeta - T_xieta^2 >= {w['det']:.4f}, "
        f"tau_u >= {w['tu']:.4f}; T <= {w['Tmax']:.3e} on them (T(0, m) > 0 for m < m* is allowed here)")
    fails = []
    if r["counter"] is not None:
        c = r["counter"]
        log(f"  certified counterexample, search stopped: at the point {c['point']}, mass {c['mass']!r}: T_xixi in "
            f"[{c['Txx'][0]:+.4f}, {c['Txx'][1]:+.4f}], T_etaeta in [{c['Tyy'][0]:+.4f}, {c['Tyy'][1]:+.4f}], "
            f"T_xieta in [{c['Txy'][0]:+.4f}, {c['Txy'][1]:+.4f}], det in [{c['det'][0]:+.4f}, {c['det'][1]:+.4f}], "
            f"tau_u in [{c['tu'][0]:+.4f}, {c['tu'][1]:+.4f}]: the Hessian is certainly not negative definite there")
    if not r["ok"]:
        why = ("certified counterexample" if r["counter"] else
               f"{r['failed_n']} pieces open at the search limits" if r["partition"] is None else
               "the pieces do not partition B0 x mass interval")
        fails.append(f"G3: (c3) not proved on B0 ({why})")
    if not fails:
        rr = reread_centre(mfl, inp["tau"], inp["L"], inp["centre"], join_leaves(r["leaves"]), r["accepted"])
        w = rr["worst"]
        log(f"  (c3) re-read pass, independent of the search's acceptance path: B0 re-built from the manifest "
            f"rectangle and centre cells ([{float(rr['gxc'][0])!r}, {float(rr['gxc'][-1])!r}] x "
            f"[{float(rr['gyc'][0])!r}, {float(rr['gyc'][-1])!r}]); centre_hessian re-evaluated on each of the "
            f"{rr['n']} recorded leaves with the leaf's own box and its own whole mass interval [M0, M1]: negative "
            f"definite and tau_u > 0 on {rr['n_ok']} of {rr['n']} (T_xixi <= {w['Txx']:.4f}, T_etaeta <= "
            f"{w['Tyy']:.4f}, det >= {w['det']:.4f}, tau_u >= {w['tu']:.4f}); enclosures of "
            f"{', '.join(CENTRE_KEYS)} equal, bit for bit, to those the search accepted on {rr['n_same']} of {rr['n']} "
            f"({rr['t']:.1f} s)")
        if rr["cover"] is not None:
            log(f"  (c3) re-read cover: {cover_text(rr['cover'], 'the re-built B0 x mass interval')}")
        for pr in rr["probs"]:
            log(f"  (c3) re-read: {pr}")
        if not rr["ok"]:
            fails.append("G3: (c3) re-read pass failed: " + "; ".join(rr["probs"]))
        x = centre_T0_at_floats(inp, mfl)
        log(f"  cross-check of G1 against the interval code: centre_hessian's enclosure of T at the point zeta = 0 "
            f"for the float masses {mfl[2][0]!r} and {mfl[2][1]!r} contains G1's exact T(0, m) at those masses "
            f"({', '.join(f'{v:.6e} in [{a!r}, {b!r}]' for v, a, b, _ in x)}): {all(ok for *_, ok in x)}")
        if not all(ok for *_, ok in x):
            fails.append("G3: the interval T at zeta = 0 does not contain G1's exact T(0, m)")
    log(f"STAGE G3 {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails, (gxc, gyc, r)


def centre_T0_at_floats(inp, mfl):
    T0 = centre_T0_exact(inp["m1"], inp["m2"])
    out = []
    for mf in mfl[2]:
        q = Fraction(mf)
        v = poly_eval(T0.n, q) / poly_eval(T0.d, q)
        co = coeffs((mfl[0], mfl[1], (np.array([mf]), np.array([mf]))))
        z = np.zeros(1)
        H = centre_hessian(co, frames(co), inp["tau"], z, z, z, z)
        a, b = float(H["T"].lo[0]), float(H["T"].hi[0])
        out.append((float(v), a, b, bool(math.isfinite(a) and math.isfinite(b) and Fraction(a) <= v <= Fraction(b))))
    return out


def stage_G4(inp, mfl, g3, log):
    t = time.time()
    e = inp["man"]["entry"]
    kreq = float(Fraction(e["kreq"]))
    log(f"STAGE G4: (II') on the rectangle with B0 set aside, over the whole mass interval; source md5 "
        f"{md5_source([stage_G4, check_II])}")
    r = check_II(mfl, inp["tau"], inp["L"], kreq=kreq, log=log, centre=inp["centre"], **SEARCH_II)
    gxc, gyc, _ = g3
    i0, i1, j0, j1 = inp["centre"]
    same = bool(np.array_equal(r["gx"][i0:i1 + 1], gxc) and np.array_equal(r["gy"][j0:j1 + 1], gyc)
                and r["n_centre"] == (i1 - i0) * (j1 - j0))
    log(f"  (II') {'PROVED' if r['ok'] else 'NOT PROVED'}; {r['proved']} boxes proved, {r['discarded']} discarded, "
        f"{r['n_centre']} root cells set aside as B0, {r['depth']} rounds (space level {r['max_space_level']}, "
        f"{r['mass_splits']} mass splits), {time.time() - t:.1f} s; T <= {r['maxT']:.4e}, tau_u >= "
        f"{r['mintu']:.4f}, k_g/r^2 >= {r['mink']:.4e} (acceptance: T.hi < 0, tau_u.lo > 0, -T.hi >= {kreq} "
        f"(sqrt(2F)|grad tau|^3).hi); on the boxes wholly in D: T <= {r['maxT_D']:.4e}")
    log(f"    worst box (xi, eta, side) {r['worst_at']}; per level {r['per_depth']}")
    log(f"  the set-aside cells are exactly the root cells of B0 tested in G3 (same float edges, same count): {same}")
    if r["counter"] is not None:
        c = r["counter"]
        log(f"    certified counterexample, search stopped: box centre {c['centre']}, side {c['side']:.3g}, mass "
            f"[{c['mass'][0]!r}, {c['mass'][1]!r}], T in [{c['T'][0]:+.4e}, {c['T'][1]:+.4e}]; box contains C12: "
            f"{c['origin']}")
    if not r["ok"] and "failed_n" in r:
        log(f"    {r['failed_n']} boxes not proved at r in {r['failed_r']}, angle in {r['failed_th']}; e.g. (xi, eta, "
            f"T.hi) {r['failed_sample']}")
    fails = []
    if not r["ok"]:
        part = r["partition"]
        fails.append("G4: (II') not proved on the rectangle minus B0" +
                     (": B0 and the leaves do not partition rectangle x mass interval" if part is not None
                      and not part["ok"] else ""))
    if not same:
        fails.append("G4: the set-aside cells differ from the B0 of G3")
    log(f"STAGE G4 {'PASS' if not fails else 'FAIL'} ({time.time() - t:.1f} s)")
    return fails, r


def stage_G5(inp, log):
    t = time.time()
    e = inp["man"]["entry"]
    lo, hi = inp["lo"], inp["hi"]
    nsplit = int(e.get("I_split", 1))
    log(f"STAGE G5: (I) K < 0 outside D, over the whole mass interval, as in stage F; source md5 "
        f"{md5_source([stage_G5, check_I])}")
    okI, nI, minQ = True, 0, INF
    log("  numpy's RuntimeWarning 'invalid value encountered in multiply' is silenced in G5 only: it comes from "
        "inf * 0 in Iv.__mul__ on boxes where an enclosure is unbounded; the product is NaN, every acceptance "
        "comparison with NaN is False (no acceptance is a negated comparison), so such a box is never accepted, "
        "only refined or left open; values and decisions are the same with or without the warning (fail-safe)")
    for j in range(nsplit):
        a, b = lo + (hi - lo) * j / nsplit, lo + (hi - lo) * (j + 1) / nsplit
        _, _, fa, fb = float_enclosure(a, b)
        if nsplit > 1:
            log(f"  (I) on m3 in [{a}, {b}] (exact), enclosed by [{fa!r}, {fb!r}]:")
        with np.errstate(invalid="ignore"):
            okj, nj, qj, _ = check_I((float(inp["m1"]), float(inp["m2"]), (fa, fb)), inp["tau"], inp["L"], log=log,
                                     **SEARCH_I)
        okI &= okj
        nI += nj
        minQ = min(minQ, qj)
        if not okj:
            break
    log(f"  (I) K < 0 outside D: {'PROVED' if okI else 'NOT PROVED'} ({nI} boxes, min Q.lo {minQ:.3e})")
    log(f"STAGE G5 {'PASS' if okI else 'FAIL'} ({time.time() - t:.1f} s)")
    return [] if okI else ["G5: (I) not proved"]


def main():
    args = sys.argv[1:]
    if len(args) != 1 or args[0].startswith("--"):
        print("usage: python verify/waist_band_check.py <band_certificate_dir>")
        sys.exit(2)
    certdir = os.path.abspath(args[0])
    t = time.time()
    print(f"stage G, the band [m*, 0.567] of the family (1, 1, m): python {platform.python_version()} numpy "
          f"{np.__version__} {platform.platform()}; certificates {certdir}", flush=True)

    def log(s):
        print(s, flush=True)

    def stop(fails):
        for f in fails:
            log("  FAIL " + f)
        log(f"CHECK G FAIL stage {', '.join(sorted({f.split(':')[0] for f in fails}))}: {fails[0]} "
            f"({time.time() - t:.1f} s)")
        sys.exit(1)
    inp, fails = stage_G0(certdir, log)
    if fails:
        stop(fails)
    e = inp["man"]["entry"]
    _, _, flo, fhi = exact_bounds(*e["m"])
    mfl = (float(inp["m1"]), float(inp["m2"]), (flo, fhi))
    log(f"  m3 in [{e['m'][0]}, {e['m'][1]}] (exact decimals) is enclosed by the floats [{flo!r}, {fhi!r}]; G3, G4 "
        f"and G5 are certified on the whole float interval")
    f1, below = stage_G1(inp, log)
    f2 = stage_G2(inp, mfl, log)
    if f1 or f2:
        stop(f1 + f2)
    f3, g3 = stage_G3(inp, mfl, log)
    if f3:
        stop(f3)
    f4, _ = stage_G4(inp, mfl, g3, log)
    if f4:
        stop(f4)
    f5 = stage_G5(inp, log)
    if f5:
        stop(f5)
    m12 = inp["man"]["m12"]
    if below:
        log(f"  NO CLAIM for m3 in [{e['m'][0]}, m*): G3-G5 hold there too, but T(0, m3) > 0 (G1), so T > 0 near C12, "
            f"(b') of Lemma 13' fails and the run proves nothing about those masses; the class (12) is realised "
            f"there (Theorem 7)")
    lo_txt = "m* = (1 + sqrt 65)/16" if below else e["m"][0]
    log(f"CHECK G PASS: for masses ({m12[0]}, {m12[1]}, m3) and every m3 in [{lo_txt}, {e['m'][1]}]: (c1) T(0, m3) "
        f"<= 0, (c2) grad T(0, m3) = 0, (c3) Hess T negative definite and tau_u > 0 on B0, tau < t0 on the boundary "
        f"of the rectangle, T < 0 and tau_u > 0 on every (II') box not discarded, and K < 0 outside D, for the tau "
        f"{e['tau']} (sha256 {inp['sha']}) and the rectangle {list(inp['L'])}; hence (a) and (b') of Lemma 13' and "
        f"(I) of Proposition 12 ({time.time() - t:.1f} s)")


ENTRY_KEYS = {"tau", "m", "kreq", "L", "I_split", "centre_cells"}
SEARCH_C = dict(mindepth=4, maxdepth=10, max_rest=20_000)
CENTRE_KEYS = ("T", "Txx", "Txy", "Tyy", "det", "tu")
PROOF_FUNCS = [Iv, _log_point, iv_log, Jet, D1, masses_iv, coeffs, frames, base_jets, chart_w_V, P_value, tau_value,
               poly_derivs, T_formula, _ingredients, T_and_tu, coeffs_dm3, Vm_jet, T_dm3, T_mass_centred, tau_mv,
               evaluate_Q, outside_cell, inside_D, mass_pieces, root_grid, take, join_leaves, split_space, refine,
               dyadic_edges, tiling, exact_volume, check_cover, check_II, symmetry_gate, check_I, exact_bounds,
               float_enclosure, load_tau, J2, TJ, V_taylor, centre_hessian, hessian_ok, hessian_refuted, check_centre,
               reread_centre, centre_T0_at_floats,
               poly_trim, poly_add, poly_mul, poly_eval, RatFn, centre_T0_exact, gate_c1, gate_c2, centre_grids,
               stage_G0, stage_G1, stage_G2, stage_G3, stage_G4, stage_G5]


if __name__ == "__main__":
    main()
