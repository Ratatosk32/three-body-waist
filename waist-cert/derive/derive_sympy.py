import sympy as sp

x, y = sp.symbols("xi eta", real=True)
u, chi = sp.symbols("u chi", real=True)
rho = sp.symbols("rho", positive=True)
phi = sp.Function("phi")(x, y)
tau = sp.Function("tau")(x, y)

lam = sp.exp(2 * phi)
g = sp.Matrix([[lam, 0], [0, lam]])
ginv = g.inv()
X = [x, y]
Gam = [[[sum(ginv[k, l] * (sp.diff(g[l, i], X[j]) + sp.diff(g[l, j], X[i]) - sp.diff(g[i, j], X[l])) / 2
             for l in range(2)) for j in range(2)] for i in range(2)] for k in range(2)]
Hess = sp.Matrix(2, 2, lambda i, j: sp.diff(tau, X[i], X[j]) - sum(Gam[k][i][j] * sp.diff(tau, X[k]) for k in range(2)))
tx, ty = sp.diff(tau, x), sp.diff(tau, y)
v = sp.Matrix([-ty, tx])
hess_vv = sp.expand((v.T * Hess * v)[0])
formula = (sp.diff(tau, x, 2) * ty ** 2 - 2 * sp.diff(tau, x, y) * tx * ty + sp.diff(tau, y, 2) * tx ** 2
           + (tx ** 2 + ty ** 2) * (sp.diff(phi, x) * tx + sp.diff(phi, y) * ty))
print("1. Hess_g tau(v,v) from Christoffel symbols minus the conformal formula S:", sp.simplify(hess_vv - formula))

F = sp.Function("F")(x, y)
r2 = x ** 2 + y ** 2
Sz = formula.subs(tau, -sp.log(r2) / 2).subs(phi, sp.log(2 * F / r2) / 2).doit()
target = -(x * sp.diff(F, x) + y * sp.diff(F, y)) / (2 * F * r2 ** 2)
print("2. tau = -log|zeta|: S - ( -(zeta.grad F) / (2 F |zeta|^4) ) =", sp.simplify(Sz - target))

Uf = sp.Function("U")
rr = sp.tan(rho / 2)
Fpol = rr ** 2 * Uf(rho, chi) / (1 + rr ** 2) ** 2
rFr_over_F = sp.diff(Fpol, rho) / sp.diff(rr, rho) * rr / Fpol
condC = sp.sin(rho) * (2 * sp.cot(rho) + sp.diff(sp.log(Uf(rho, chi)), rho))
d3 = sp.simplify(sp.expand_trig(sp.simplify(rFr_over_F - condC)))
print("3. r F_r / F - sin(rho) (2 cot rho + d_rho log U) =", sp.simplify(sp.fu(d3)),
      "; at 7 sample rho:", max(abs(sp.N(d3.subs(rho, sp.Rational(k, 5)))) for k in range(1, 8)))

c, a = sp.symbols("c a", positive=True)
xs, ys = sp.exp(-u) * sp.cos(chi), sp.exp(-u) * sp.sin(chi)


def S_cyl(Pexpr, Vexpr, cv, av):
    R2 = sp.exp(-2 * u)
    taucyl = u + R2 * Pexpr(xs, ys)
    Fz = cv / (2 * av * (1 + R2)) + Vexpr(xs, ys) * R2 / (1 + R2) ** 2
    psicyl = sp.log(2 * Fz) / 2
    tu_, tc_ = sp.diff(taucyl, u), sp.diff(taucyl, chi)
    return (sp.diff(taucyl, u, 2) * tc_ ** 2 - 2 * sp.diff(taucyl, u, chi) * tu_ * tc_ + sp.diff(taucyl, chi, 2) * tu_ ** 2
            + (tu_ ** 2 + tc_ ** 2) * (sp.diff(psicyl, u) * tu_ + sp.diff(psicyl, chi) * tc_))


p, px, py, pxx, pxy, pyy = sp.symbols("p p_x p_y p_xx p_xy p_yy")
Vv, Vx, Vy = sp.symbols("V V_x V_y")
EP = x * px + y * py
AP = x * py - y * px
E2P = x * x * pxx + 2 * x * y * pxy + y * y * pyy + EP
A2P = y * y * pxx - 2 * x * y * pxy + x * x * pyy - EP
EAP = AP + x * y * (pyy - pxx) + (x * x - y * y) * pxy
q = 1 + r2
Fv = c / (2 * a * q) + Vv * r2 / q ** 2
Psi = (x * Vx + y * Vy + 2 * Vv * (1 - r2) / q - c / a) / q ** 2
Psichi = (x * Vy - y * Vx) / q ** 2
pu = -Psi / (2 * Fv)
pc = Psichi / (2 * Fv)
huu = 4 * p + 4 * EP + E2P
huc = -(2 * AP + EAP)
hcc = A2P
hc = r2 * AP
tu = 1 - r2 * (2 * p + EP)
T = huu * hc ** 2 - 2 * huc * tu * hc + hcc * tu ** 2 + (tu ** 2 + hc ** 2) * (pu * tu + pc * hc)

import random
random.seed(1)
ok = True
worst = 0
for trial in range(6):
    coeffs = [sp.Rational(random.randint(-9, 9), 7) for _ in range(10)]
    vco = [sp.Rational(random.randint(1, 9), 5) for _ in range(6)]
    mon = [(0, 0), (2, 0), (0, 2), (1, 1), (3, 0), (1, 2), (4, 0), (2, 2), (0, 4), (3, 1)]
    Pexpr = lambda X_, Y_: sum(cf * X_ ** i * Y_ ** j for cf, (i, j) in zip(coeffs, mon))
    Vexpr = lambda X_, Y_: vco[0] + vco[1] * X_ + vco[2] * Y_ ** 2 + vco[3] * X_ * Y_ + vco[4] * X_ ** 3 + vco[5] * Y_ ** 4
    cv, av = sp.Rational(3, 2), sp.Rational(5, 3)
    Sc = S_cyl(Pexpr, Vexpr, cv, av)
    uu, cc = sp.Rational(random.randint(-10, 10), 10), sp.Rational(random.randint(0, 62), 10)
    lhs = sp.N(Sc.subs({u: uu, chi: cc}), 40)
    X0, Y0 = sp.exp(-uu) * sp.cos(cc), sp.exp(-uu) * sp.sin(cc)
    PP = Pexpr(x, y)
    VV = Vexpr(x, y)
    sub = {p: PP, px: sp.diff(PP, x), py: sp.diff(PP, y), pxx: sp.diff(PP, x, 2), pxy: sp.diff(PP, x, y),
           pyy: sp.diff(PP, y, 2), Vv: VV, Vx: sp.diff(VV, x), Vy: sp.diff(VV, y), c: cv, a: av}
    rhs = sp.N((r2 * T).subs(sub).subs({x: X0, y: Y0}), 40)
    worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)))
print("4. S_cyl (sympy differentiation of tau = u + |zeta|^2 P in (u, chi), psi = log(2F)/2) vs |zeta|^2 T (checker formula),"
      " 6 random polynomials P, V and points: max relative difference", sp.N(worst, 5))

print("5. at zeta = 0: T(0) =", sp.simplify(T.subs({x: 0, y: 0})), " (= -Psi(0)/(2F(0)), Psi(0) = 2V(0) - c/a)")
Tp0 = sp.simplify(T.subs({x: 0, y: 0}))
