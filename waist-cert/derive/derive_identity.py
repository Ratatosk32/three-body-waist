import sympy as sp

x, y = sp.symbols("x y", real=True)
a, b = sp.symbols("a b", real=True)
s = x**2 + y**2


def hess_level(tau, gphi):
    X = (x, y)
    gtau = [sp.diff(tau, v) for v in X]
    v = (-gtau[1], gtau[0])
    total = 0
    for i in range(2):
        for j in range(2):
            Hij = sp.diff(tau, X[i], X[j])
            for k in range(2):
                Gam = (1 if i == k else 0) * gphi[j] + (1 if j == k else 0) * gphi[i] - (1 if i == j else 0) * gphi[k]
                Hij -= Gam * gtau[k]
            total += Hij * v[i] * v[j]
    return total


def N_of(px, py):
    return 2 + px * (2 * x - a - b) - py / y * ((x - a) * (x - b) - y**2)


tau = sp.atan(y / (x - a)) - sp.atan(y / (x - b))
P2 = ((x - a)**2 + y**2) * ((x - b)**2 + y**2)
px, py = sp.symbols("phi_xi phi_eta", real=True)
lhs = hess_level(tau, (px, py))
rhs = (b - a)**3 * y / P2**2 * N_of(px, py)
d1 = sp.cancel(sp.together(lhs - rhs))
print("1. Hess_g tau(v, v) - (b - a)^3 eta N / |P|^4 for a general conformal factor phi(xi, eta):", d1)

c1, c2, c3, b1, b2, b3 = sp.symbols("c1 c2 c3 beta1 beta2 beta3", real=True)
cs, bs = (c1, c2, c3), (b1, b2, b3)
D = [(x - c)**2 + y**2 for c in cs]
Sig = sum(be / Dk for be, Dk in zip(bs, D))
U = (1 + s) * Sig
phi = sp.log(2 * U) / 2 - sp.log(1 + s)
Nclosed = (1 + a * b) / (1 + s) + sum(be * (c - a) * (c - b) / Dk**2 for be, c, Dk in zip(bs, cs, D)) / Sig
d2 = sp.cancel(sp.together(N_of(sp.diff(phi, x), sp.diff(phi, y)) - Nclosed))
print("2. N for U = (1+s) Sum beta_k/|zeta-c_k|^2 minus the closed form (symbolic beta_k, c_k, a, b):", d2)

e1x, e1y, cx, cy, cp = sp.symbols("e1x e1y cx cy cp", real=True)
th = sp.symbols("theta", real=True)
C = sp.Matrix([sp.cos(th), sp.sin(th), 0])
E1 = sp.Matrix([-sp.sin(th), sp.cos(th), 0])
E3 = sp.Matrix([0, 0, 1])
w = (2 * x * E1 + 2 * y * E3 + (1 - s) * C) / (1 + s)
p = (2 * cp * E1 + (1 - cp**2) * C) / (1 + cp**2)
d3 = sp.simplify(1 - (p.T * w)[0] - 2 * ((x - cp)**2 + y**2) / ((1 + s) * (1 + cp**2)))
d3b = sp.simplify((w.T * w)[0] - 1)
print("3. chordal identity 1 - p.w = 2|zeta - c'|^2/((1+s)(1+c'^2)) for the chart w(zeta) and p = w(c'):", d3,
      "; |w| = 1:", d3b)

m1, m2, m3 = sp.symbols("m1 m2 m3", positive=True)
M12, M = m1 + m2, m1 + m2 + m3
mu12, mu3 = m1 * m2 / M12, m3 * M12 / M
A_ = 1 / sp.sqrt(mu3)
co = [(m1 * m2, 1 / (2 * mu12), sp.Matrix([1 / (2 * mu12), 0, 0]))]
for c, B in ((m1 * m3, m2 / (M12 * sp.sqrt(mu12))), (m2 * m3, -m1 / (M12 * sp.sqrt(mu12)))):
    co.append((c, (A_**2 + B**2) / 2, sp.Matrix([(B**2 - A_**2) / 2, A_ * B, 0])))
bal = sp.simplify(sum((c * bb for c, _, bb in co), sp.zeros(3, 1)))
Isum = sp.simplify(sum(c * aa for c, aa, _ in co) - M)
norms = [sp.simplify(bb.dot(bb) - aa**2) for _, aa, bb in co]
print("4. r_k^2 = a_k + b_k.w (paper's coefficients): |b_k| - a_k:", norms, "; Sum m_i m_j b_k =", list(bal),
      "; Sum m_i m_j a_k - M =", Isum)
print("   so with b_k = -a_k c_k: Sum (m_i m_j a_k) c_k = 0, positive weights, origin inside the collision triangle")

tau_far = -(sp.atan(y / (x - a)) - sp.atan(y / (x - b)))
d5 = sp.cancel(sp.together(hess_level(tau_far, (px, py)) + rhs))
print("5. sign: the complement-arc tau (sigma = -1) has Hess = -(b-a)^3 eta N/|P|^4:", d5)
ok = all(v == 0 for v in (d1, d2, d3, d3b, Isum, d5)) and all(v == 0 for v in norms) and all(v == 0 for v in bal)
print("ALL ZERO" if ok else "SOME NONZERO")
