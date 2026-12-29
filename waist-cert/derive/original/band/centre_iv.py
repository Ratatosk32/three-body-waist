import sys, json, math, time
from fractions import Fraction
from mpmath import iv, mpf

iv.prec = 100


def Z():
    return iv.mpf(0)


class TJ:
    __slots__ = ("n", "c")

    def __init__(self, n, c):
        self.n, self.c = n, c

    @staticmethod
    def const(n, v):
        c = {(i, j): Z() for i in range(n + 1) for j in range(n + 1 - i)}
        c[(0, 0)] = iv.mpf(v)
        return TJ(n, c)

    @staticmethod
    def var(n, v, which):
        t = TJ.const(n, v)
        t.c[(1, 0) if which == 0 else (0, 1)] = iv.mpf(1)
        return t

    def trunc(self, n):
        return TJ(n, {k: v for k, v in self.c.items() if k[0] + k[1] <= n})

    def __add__(self, o):
        if not isinstance(o, TJ):
            c = dict(self.c)
            c[(0, 0)] = c[(0, 0)] + o
            return TJ(self.n, c)
        n = min(self.n, o.n)
        return TJ(n, {k: self.c[k] + o.c[k] for k in self.c if k[0] + k[1] <= n})

    __radd__ = __add__

    def __neg__(self):
        return TJ(self.n, {k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if not isinstance(o, TJ):
            return TJ(self.n, {k: v * o for k, v in self.c.items()})
        n = min(self.n, o.n)
        c = {(i, j): Z() for i in range(n + 1) for j in range(n + 1 - i)}
        for (i, j), a in self.c.items():
            for (k, l), b in o.c.items():
                if i + j + k + l <= n:
                    c[(i + k, j + l)] += a * b
        return TJ(n, c)

    __rmul__ = __mul__

    def recip(self):
        n = self.n
        g0 = 1 / self.c[(0, 0)]
        g = {(0, 0): g0}
        for tot in range(1, n + 1):
            for i in range(tot + 1):
                j = tot - i
                acc = Z()
                for (k, l), gv in g.items():
                    if k <= i and l <= j and (k, l) != (i, j):
                        acc += gv * self.c[(i - k, j - l)]
                g[(i, j)] = -acc * g0
        return TJ(n, g)

    def d(self, which):
        n = self.n - 1
        c = {}
        for i in range(n + 1):
            for j in range(n + 1 - i):
                c[(i, j)] = self.c[(i + 1, j)] * (i + 1) if which == 0 else self.c[(i, j + 1)] * (j + 1)
        return TJ(n, c)


def T_jet(tau, X, Y, m, n=6):
    x, y = TJ.var(n, X, 0), TJ.var(n, Y, 1)
    s = x * x + y * y
    q = s + 1
    qi = q.recip()
    A2 = (2 + m) / (2 * m)
    A = iv.sqrt(A2)
    B = 1 / iv.sqrt(2)
    a = (A2 + B * B) / 2
    b0 = (B * B - A2) / 2
    b1 = A * B
    w0 = (s - 1) * qi
    w1 = x * qi * (-2)
    V = (w0 * b0 + w1 * b1 + a).recip() * m + (w0 * b0 - w1 * b1 + a).recip() * m
    P = TJ.const(n, 0)
    pw = {0: TJ.const(n, 1)}

    def power(base, e, cache):
        if e not in cache:
            cache[e] = power(base, e - 1, cache) * base
        return cache[e]
    px, py = {0: TJ.const(n, 1)}, {0: TJ.const(n, 1)}
    for cf, (i, j) in zip(tau["coef"], tau["monomials"]):
        fr = Fraction(cf)
        P = P + power(x, i, px) * power(y, j, py) * (iv.mpf(fr.numerator) / iv.mpf(fr.denominator))

    def E(f):
        return x * f.d(0) + y * f.d(1)

    def Th(f):
        return x * f.d(1) - y * f.d(0)
    F = qi * iv.mpf("0.5") + V * s * qi * qi
    Psi = (E(V) + V * 2 * (1 - s) * qi - 1) * qi * qi
    Psic = Th(V) * qi * qi
    Fi = (F * 2).recip()
    pu = -(Psi * Fi)
    pc = Psic * Fi
    EP, TP = E(P), Th(P)
    tu = 1 - s * (P * 2 + EP)
    tc = s * TP
    Huu = P * 4 + EP * 4 + E(EP)
    Huc = -(TP * 2 + E(TP))
    Hcc = Th(TP)
    T = Huu * tc * tc - Huc * tu * tc * 2 + Hcc * tu * tu + (tu * tu + tc * tc) * (pu * tu + pc * tc)
    return T, tu


def ivq(lo, hi):
    lo, hi = Fraction(lo), Fraction(hi)
    a = (iv.mpf(lo.numerator) / iv.mpf(lo.denominator)).a
    b = (iv.mpf(hi.numerator) / iv.mpf(hi.denominator)).b
    return iv.mpf([a, b])


def centre_check(tau, bx, by, mlo, mhi, nsub, nm, log=print):
    worst = dict(Txx=-math.inf, Tyy=-math.inf, det=math.inf, tu=math.inf)
    ok = True
    for im in range(nm):
        m = ivq(Fraction(mlo) + (Fraction(mhi) - Fraction(mlo)) * im / nm, Fraction(mlo) + (Fraction(mhi) - Fraction(mlo)) * (im + 1) / nm)
        for a in range(nsub):
            for b in range(nsub):
                X = ivq(-bx + 2 * bx * Fraction(a, nsub), -bx + 2 * bx * Fraction(a + 1, nsub))
                Y = ivq(-by + 2 * by * Fraction(b, nsub), -by + 2 * by * Fraction(b + 1, nsub))
                T, tu = T_jet(tau, X, Y, m)
                Txx, Txy, Tyy = T.c[(2, 0)] * 2, T.c[(1, 1)], T.c[(0, 2)] * 2
                det = Txx * Tyy - Txy * Txy
                good = Txx.b < 0 and Tyy.b < 0 and det.a > 0 and tu.c[(0, 0)].a > 0
                ok = ok and bool(good)
                worst["Txx"] = max(worst["Txx"], float(Txx.b))
                worst["Tyy"] = max(worst["Tyy"], float(Tyy.b))
                worst["det"] = min(worst["det"], float(det.a))
                worst["tu"] = min(worst["tu"], float(tu.c[(0, 0)].a))
    return ok, worst


def point_test(tau):
    import numpy as np
    from fitlib import T_of
    mons = [tuple(v) for v in tau["monomials"]]
    worst = 0.0
    for (X, Y, m3) in [(0.3, -0.2, 0.5665), (0.01, 0.02, 0.567), (-1.1, 0.7, 0.5664)]:
        T, tu = T_jet(tau, iv.mpf(X), iv.mpf(Y), iv.mpf(m3), n=6)
        h = 1e-4
        f = lambda dx, dy: float(T_of((1.0, 1.0, m3), np.array(tau["coef"]), mons, np.array([X + dx]), np.array([Y + dy]))["T"][0])
        ref = [f(0, 0), (f(h, 0) - 2 * f(0, 0) + f(-h, 0)) / h ** 2, (f(0, h) - 2 * f(0, 0) + f(0, -h)) / h ** 2,
               (f(h, h) - f(h, -h) - f(-h, h) + f(-h, -h)) / (4 * h * h)]
        got = [float(T.c[(0, 0)].mid), 2 * float(T.c[(2, 0)].mid), 2 * float(T.c[(0, 2)].mid), float(T.c[(1, 1)].mid)]
        print("  point", (X, Y, m3), "T, Txx, Tyy, Txy  jet:", ["%.7f" % v for v in got], " float/FD:", ["%.7f" % v for v in ref])


if __name__ == "__main__":
    tau = json.load(open(sys.argv[1]))
    bx, by = Fraction(sys.argv[2]), Fraction(sys.argv[3])
    mlo, mhi = sys.argv[4], sys.argv[5]
    nsub, nm = int(sys.argv[6]), int(sys.argv[7])
    print("tau", sys.argv[1], "centre box +-", bx, "x +-", by, "m3 in [", mlo, ",", mhi, "]", nsub, "x", nsub, "sub-boxes,", nm, "mass pieces")
    point_test(tau)
    t = time.time()
    ok, worst = centre_check(tau, bx, by, mlo, mhi, nsub, nm)
    print("  Hessian of T negative definite on the whole centre box x mass interval (mpmath iv, prototype):", ok)
    print("  T_xixi <= %.5f, T_etaeta <= %.5f, det >= %.5f, tau_u >= %.5f  (%.1f s)" % (worst["Txx"], worst["Tyy"], worst["det"], worst["tu"], time.time() - t))
