Started: Fri Dec 25 12:51:14 CEST 2026

# Arb cross-check of the interval library (waist certificate)

Status: done. Result: ARB CROSSCHECK PASS, 120,639 sampled accepted boxes, 0 failures, 0 disjoint enclosures, 10 of 10 negative controls rejected.

## Question answered

"What if there is a bug in your interval library?" The numpy checkers (`verify/waist_check.py`, stages A-E;
`verify/waist_family_check.py`, stage F; `verify/waist_band_check.py`, stage G) use a home-made interval class
(one-ulp outward rounding, an interval logarithm, second-order jets, third-order jets in G). This folder re-computes
the accepted quantities on boxes that those checkers accepted, with Arb ball arithmetic (python-flint), from the
paper's formulas, and checks the same acceptance inequalities.

## Files

- `arb_crosscheck.py`: the Arb re-implementation and the checks. It imports only `flint`, `numpy` (to read the
  `.npz` sample files) and the standard library; it does not import or copy any checker code.
- `sample_boxes.py`: the sampler. It imports the numpy checkers only to list boxes they accept (and their numpy
  enclosures, kept for the overlap and width comparison). It writes `samples_B.npz`, `samples_C.npz`,
  `samples_E.npz`, `samples_F.npz`, `samples_G.npz`.
- `sample_boxes_output.txt`, `arb_crosscheck_output.txt`: the logs of the runs.

## What is re-implemented, and how it is independent

All arithmetic is Arb ball arithmetic (python-flint, `ctx.prec = 106` bits). Floats from the certificate files and
from the sampled boxes enter as exact Arb numbers; a box `[x0, x1]` enters as the ball `arb(x0).union(arb(x1))`; the
decimal masses enter as `arb("0.19")` etc. (Arb's rigorous decimal parsing); a mass interval `[M0, M1]` of stage F or
G enters as a ball containing it. Nothing of the numpy interval class, its logarithm or its jets is used, and no
checker function is imported or copied.

- **Geometry, from the bodies.** `r_ij^2 = alpha_ij + beta_ij . (w1, w2)` derived by hand from the Jacobi vectors
  and the Hopf map of the paper's Section 2, coefficients computed in Arb from the masses; collision points
  `C_ij = -beta/|beta|`; the stereographic chart about each collision (same rotation convention as the checker, so
  that the sampled boxes mean the same thing). The self-test recomputes `r_ij^2` directly from random body positions
  and compares.
- **Derivatives: a generic jet type.** A truncated bivariate Taylor series over Arb (`TS`, any order), with `+`,
  `-`, `*`, `1/f`, `log`, `sqrt` as finite series in the non-constant part (exact identities, evaluated in balls),
  and `d/dxi`, `d/deta`. Evaluated with the box balls as base point it encloses every derivative over the box
  (forward-mode differentiation in ball arithmetic). The numpy checkers use hand-written jet classes with explicit
  derivative formulas (`poly_derivs`, `_s_jet`, `_leibniz`, `T_formula` with `E2P = x^2 pxx + ...`); here every
  derivative comes out of the generic series arithmetic.
- **T of eq. (T).** Written from the paper: the operators `E = xi d_xi + eta d_eta`, `Theta = xi d_eta - eta d_xi`
  applied to jets (so `E^2 P`, `E Theta P`, `Theta^2 P` are compositions of operators, not expanded formulas),
  `tau_u = 1 - s(2P + EP)`, `tau_chi = s Theta P`, `H_uu, H_uchi, H_chichi`, `Psi`, `Psi_chi`, `p_u`, `p_chi`, `F`.
  The rational `P` of (1, 0.2, 0.19) is built as `sum c xi^i eta^j S^k` with `S = 1/((xi - pole)^2 + eta^2)` in the
  same series arithmetic. Over a box: mean-value form (jet of order 1 over the box, value at the centre point)
  intersected with the direct enclosure; `sqrt(2F) |grad tau|^3` directly over the box.
- **tau_u**: the same jet, mean-value form.
- **tau** (for discarded boxes and the set-aside boxes of (I)): `-log(s)/2 + s P` with Arb's `log`, mean-value form.
- **Q of condition (I)**: `Q = F (F_xixi + F_etaeta) - F_xi^2 - F_eta^2` from an order-2 jet of
  `F = m_i m_j / (2 a_ij (1 + s)) + V s / (1 + s)^2` in the chart of each collision.
- **Stutter quantity N of Lemma 11 (Lemma S).** Not the checker's expression `s + ab + s B` with `B` built from
  `F_x`, `F_s`, but the paper's closed form generalised to a chart whose real axis carries the arc `(a, b)`:
  `N = (1 + ab)/(1 + s) + sum_k lambda_k (c_k - a)(c_k - b)/|zeta - c_k|^2`, `lambda_k = beta_k |zeta - c_k|^-2 / Sigma`,
  with `beta_k = m_i m_j (1 + c_k^2)/(2 a_k)` and the chart images `c_k` of the collisions, multiplied by `s` (as the
  checker's quantity is) when the chart centre is not an endpoint of the arc, and by the side sign `sigma`. The arc
  endpoints, `sigma` and the centre flag are recomputed in Arb from the arc names in `stutter_*.json`.
- **Stage G centre test**: an order-2 jet of `T` (order-4 jet of `P`, order-3 jet of `V`) over the box and the mass
  ball gives `T_xixi = 2 c20`, `T_xieta = c11`, `T_etaeta = 2 c02`, `det`; with `tau_u` over the box.

**Self-tests of the formulas** (stage S, at random points, Arb only): `T` of eq. (T) against
`s Hess_g tau(v, v)` computed from the conformal Hessian formula (eq. (confhess)) with `phi = log(2U)/2 - log(1+s)`
and `U` summed from all three `r_ij^2` (no `F`, no `Psi`); `tau_u` against `-E tau`; `K = -e^(-2 phi) Lap phi`
against `-s Q/(4F^3)` in every chart; the closed form of `N` against
`N = 2 + phi_xi (2 xi - a - b) - phi_eta Re(Pi)/eta` in every chart and arc; Lemma centre11: `T(0, m)` against
`-(8m^2 - m - 2)/(m + 2)` and `grad T(0) = 0` for (1, 1, m).

**Acceptance inequalities checked** (the same as the numpy checker's, on the whole box, with Arb's certified
comparisons; if the whole box does not decide, the box is bisected, in space or, when the mass interval is not a
point and the mid mass passes, in mass, and every piece must pass; a failure is a box on which Arb cannot confirm the
inequality to the depth limit):
- B, F, G (II'): `T < 0`, `tau_u > 0`, `-T - kreq sqrt(2F)|grad tau|^3 >= 0` (kreq from the certificate or manifest;
  0 in G);
- B discarded boxes: `tau < t0`;
- C, F, G (I): `Q > 0`; C set-aside boxes: the image of the box in the chart of C12 lies in the rectangle and has
  `tau > t0`;
- E: `sigma s N > 0` (or `sigma N > 0`);
- G centre: `T_xixi < 0`, `T_etaeta < 0`, `det > 0`, `tau_u > 0`.

For every sampled box the numpy enclosure (recomputed by the sampler with the checker's own functions on that box
and mass interval, or recorded by the checker's search) and the Arb ball over the whole box (no subdivision) are
compared: they must overlap, and the width ratio Arb/numpy is reported.

## How the boxes were sampled (`sample_boxes.py`)

Only boxes that the numpy checkers ACCEPTED are sampled, each with its numpy enclosure.

- **Stage B** ((II') at the five triples): the covers `run/cover_<triple>.npz` written by stage B of the reference
  run. Each leaf `(depth, i, j, code)` is turned back into its float box by replaying the checker's subdivision
  (root grid `linspace(Q, 65)`, then midpoints `0.5 (X0 + X1)`), which gives the exact boxes the checker evaluated.
  numpy `T`, `tau_u`, `sqrt(2F)|grad tau|^3` are recomputed on every proved leaf with the checker's `T_and_tu`, and
  the sampler asserts that every leaf passes the checker's acceptance again. Chosen: smallest margin
  `-T.hi - kreq nrm.hi`, largest `T.hi`, smallest `tau_u.lo`, the leaves nearest to C12 (`zeta = 0`, where
  `T(0) = 2 R^2 kappa_2` is the smallest margin at (1, 1, 0.57)), proved leaves straddling the level set
  `sigma_0` (`tau.lo < t0`), and uniform random leaves. Discarded leaves (`tau < t0`): the smallest margins
  `t0 - tau.hi` and random ones.
- **Stage C** ((I) at the five triples) writes no leaf file, so the sampler re-runs the checker's search loop
  (`evaluate_Q`, `outside_cell`, `inside_D`, `split_children`, same root grid, same order) on each whole chart square
  and keeps the accepted boxes with their `Q` enclosures. Chosen: smallest `Q.lo` (near the Lagrange points, where
  `Q` is tiny; `min Q.lo` of the reference run is between `1.2e-10` and `3.2e-5` depending on the triple), smallest `Q.lo/Q.hi`, random; and random boxes set aside
  as inside D.
- **Stage E** (no stutters): the checker's loop (`box_w`, `Q_box`) re-run on every (triple, arc, half-plane, chart);
  smallest `Q.lo`, the boxes at the chart's collision, random.
- **Stage F** (family): no leaf file either. For 16 entries of the manifest (the first, `[0.567, 0.568]`, the last,
  the two `B2`/`C1` entries next to `m = 1.22`, and 12 random ones), a random mass sub-interval of 1/8 of the entry's
  width (the lowest eighth for the first entry), and a random set of root cells of the (II') grid (plus the 4 cells
  around C12) and of the (I) grid of the chart of C13. On those cells the sampler re-runs the checker's search
  (`tau_mv`, `T_and_tu`, `T_mass_centred` with its intersection, the mass-split rule, `refine`), which is
  deterministic per root cell, so the leaves are those the checker accepts for that mass interval. Chosen: smallest
  margin, nearest to C12, straddling `sigma_0`, random; for (I) smallest `Q.lo` and random.
- **Stage G** (band): the checker's own `check_centre` (all accepted B0 pieces and their recorded enclosures of
  `T_xixi, T_xieta, T_etaeta, det, tau_u`), `check_II` with the centre set aside and `check_I`, whose leaves are
  captured by wrapping `check_cover` (the partition test that receives them). Chosen: largest `T_etaeta`, smallest
  `det`, all others at random (B0); largest `T.hi`, nearest to B0, straddling `sigma_0`, random ((II')); smallest
  `Q.lo` and random ((I)).

## Results (final run, 2026-12-25 13:26:28 to 13:31:38 CEST)

`ARB CROSSCHECK PASS`: 120,639 sampled accepted boxes in 71 groups; Arb confirms the acceptance inequality on all
120,639, **0 failures**; the numpy enclosure and the Arb ball overlap on every box where both are finite (0 disjoint);
negative controls rejected 10 of 10.

Samples and failures per stage:

| stage | quantity | boxes sampled | failures |
|---|---|---|---|
| S | formula self-tests at random points (7 mass triples) | - | 0 (all agree to 1e-27 or better) |
| B | (II') `T`, `tau_u`, curvature margin, five triples | 37,866 | 0 |
| B | discarded boxes, `tau < t0` | 9,469 | 0 |
| C | (I) `Q > 0`, five triples, charts C13 and C23 (C12 has no proved box: all of it is outside the cell or in D) | 29,410 | 0 |
| C | boxes set aside as inside D (image in Q, `tau > t0`) | 6,000 | 0 |
| E | stutter `N`, 5 triples x 3 arcs x 2 half-planes x 3 charts | 13,018 | 0 |
| F | (II') with mass intervals, 16 entries, mass sub-intervals in [0.567, 3.0] | 10,399 | 0 |
| F | (I) with mass intervals, chart C13 | 4,462 | 0 |
| G | centre box B0: Hessian negative definite, `tau_u > 0` (all 1024 accepted pieces) | 1,024 | 0 |
| G | (II') off B0, kreq = 0 | 5,001 | 0 |
| G | (I), chart C13 | 3,990 | 0 |
| | total | 120,639 | 0 |

Every group, with the number of boxes on which the whole-box Arb ball did not decide and a bisection was needed
(the maximum depth reached), the overlap count, and the width ratio Arb/numpy over the whole box (median, with min -
max):

| group | boxes | failures | subdivided | overlap | width ratio |
|---|---|---|---|---|---|
| B 1_1_0.57 (II') proved boxes, of 504260 | 7917 | 0 | 3412 (depth 1) | 7917/7917 | 1.244 (0.923 - 1.421) |
| B 1_1_0.57 discarded boxes (tau < t0), of 27104 | 1960 | 0 | 22 (depth 1) | 1960/1960 | 1.000 (1.000 - 1.024) |
| B 1_1_0.6 (II') proved boxes, of 268652 | 7802 | 0 | 3694 (depth 1) | 7802/7802 | 1.245 (0.994 - 1.407) |
| B 1_1_0.6 discarded boxes (tau < t0), of 18164 | 1941 | 0 | 16 (depth 1) | 1941/1941 | 1.001 (1.000 - 1.026) |
| B 1_1_2 (II') proved boxes, of 1440344 | 8552 | 0 | 3398 (depth 2) | 8552/8552 | 1.163 (0.983 - 1.884) |
| B 1_1_2 discarded boxes (tau < t0), of 71744 | 1992 | 0 | 2 (depth 1) | 1992/1992 | 1.000 (1.000 - 1.026) |
| B 1_0.5_0.45 (II') proved boxes, of 12130 | 5153 | 0 | 452 (depth 1) | 5153/5153 | 1.139 (1.025 - 1.359) |
| B 1_0.5_0.45 discarded boxes (tau < t0), of 2514 | 1625 | 0 | 2 (depth 1) | 1625/1625 | 1.002 (1.000 - 1.012) |
| B 1_0.2_0.19 (II') proved boxes, of 874204 | 8442 | 0 | 4018 (depth 1) | 8442/8442 | 1.163 (1.040 - 4.885) |
| B 1_0.2_0.19 discarded boxes (tau < t0), of 24996 | 1951 | 0 | 314 (depth 1) | 1951/1951 | 1.004 (1.001 - 5.131) |
| C 1_1_0.57 chart C13, of 11422 | 2814 | 0 | 324 (depth 1) | 2814/2814 | 1.001 (0.981 - 1.321) |
| C 1_1_0.57 chart C23, of 11422 | 2816 | 0 | 325 (depth 1) | 2816/2816 | 1.001 (0.981 - 1.397) |
| C 1_1_0.57 chart C12 set aside as inside D, of 924 | 400 | 0 | 0 (depth 0) | - | - |
| C 1_1_0.57 chart C13 set aside as inside D, of 6100 | 400 | 0 | 18 (depth 1) | - | - |
| C 1_1_0.57 chart C23 set aside as inside D, of 6100 | 400 | 0 | 9 (depth 1) | - | - |
| C 1_1_0.6 chart C13, of 12040 | 2838 | 0 | 293 (depth 1) | 2838/2838 | 1.001 (0.981 - 1.393) |
| C 1_1_0.6 chart C23, of 12040 | 2800 | 0 | 296 (depth 1) | 2800/2800 | 1.000 (0.981 - 1.390) |
| C 1_1_0.6 chart C12 set aside as inside D, of 916 | 400 | 0 | 0 (depth 0) | - | - |
| C 1_1_0.6 chart C13 set aside as inside D, of 6086 | 400 | 0 | 5 (depth 1) | - | - |
| C 1_1_0.6 chart C23 set aside as inside D, of 6086 | 400 | 0 | 10 (depth 1) | - | - |
| C 1_1_2 chart C13, of 416802 | 3021 | 0 | 33 (depth 1) | 3021/3021 | 0.972 (0.970 - 1.242) |
| C 1_1_2 chart C23, of 416802 | 3021 | 0 | 31 (depth 1) | 3021/3021 | 0.972 (0.970 - 1.104) |
| C 1_1_2 chart C12 set aside as inside D, of 956 | 400 | 0 | 6 (depth 1) | - | - |
| C 1_1_2 chart C13 set aside as inside D, of 33156 | 400 | 0 | 2 (depth 1) | - | - |
| C 1_1_2 chart C23 set aside as inside D, of 33156 | 400 | 0 | 2 (depth 1) | - | - |
| C 1_0.5_0.45 chart C13, of 209292 | 3018 | 0 | 34 (depth 1) | 3018/3018 | 0.971 (0.968 - 1.139) |
| C 1_0.5_0.45 chart C23, of 383838 | 3030 | 0 | 43 (depth 1) | 3030/3030 | 0.979 (0.976 - 1.172) |
| C 1_0.5_0.45 chart C12 set aside as inside D, of 910 | 400 | 0 | 0 (depth 0) | - | - |
| C 1_0.5_0.45 chart C13 set aside as inside D, of 7718 | 400 | 0 | 0 (depth 0) | - | - |
| C 1_0.5_0.45 chart C23 set aside as inside D, of 8190 | 400 | 0 | 1 (depth 1) | - | - |
| C 1_0.2_0.19 chart C13, of 144048 | 3021 | 0 | 55 (depth 1) | 3021/3021 | 0.965 (0.961 - 1.298) |
| C 1_0.2_0.19 chart C23, of 1083222 | 3031 | 0 | 9 (depth 1) | 3031/3031 | 0.977 (0.973 - 1.041) |
| C 1_0.2_0.19 chart C12 set aside as inside D, of 974 | 400 | 0 | 0 (depth 0) | - | - |
| C 1_0.2_0.19 chart C13 set aside as inside D, of 17018 | 400 | 0 | 6 (depth 1) | - | - |
| C 1_0.2_0.19 chart C23 set aside as inside D, of 18922 | 400 | 0 | 21 (depth 1) | - | - |
| E 1_1_0.57 | 2602 | 0 | 0 (depth 0) | 2602/2602 | 0.480 (0.084 - 17.292) |
| E 1_1_0.6 | 2588 | 0 | 0 (depth 0) | 2588/2588 | 0.477 (0.100 - 12.451) |
| E 1_1_2 | 2604 | 0 | 0 (depth 0) | 2604/2604 | 0.460 (0.092 - 4.843) |
| E 1_0.5_0.45 | 2576 | 0 | 0 (depth 0) | 2576/2576 | 0.461 (0.081 - 6.793) |
| E 1_0.2_0.19 | 2648 | 0 | 0 (depth 0) | 2648/2648 | 0.515 (0.030 - 16.790) |
| F entry 0 m in [0.567, 0.568], sub-interval [0.567, 0.567125], A057.json, (II') of 50466 leaves in 404 root cells | 733 | 0 | 296 (depth 1) | 733/733 | 1.275 (0.893 - 1.488) |
| F entry 0 (I) chart C13, of 5736 leaves in 200 root cells | 316 | 0 | 195 (depth 2) | 316/316 | 1.002 (0.983 - 1.175) |
| F entry 2 m in [0.572, 0.578], sub-interval [0.57250673, 0.57325673], A057.json, (II') of 46585 leaves in 403 root cells | 757 | 0 | 371 (depth 2) | 757/757 | 1.361 (0.983 - 2.337) |
| F entry 2 (I) chart C13, of 7812 leaves in 200 root cells | 316 | 0 | 208 (depth 2) | 316/316 | 1.017 (0.997 - 1.282) |
| F entry 3 m in [0.578, 0.587], sub-interval [0.580294934, 0.581419934], A057.json, (II') of 55778 leaves in 402 root cells | 757 | 0 | 384 (depth 2) | 757/757 | 1.366 (1.034 - 2.687) |
| F entry 3 (I) chart C13, of 11193 leaves in 200 root cells | 316 | 0 | 212 (depth 2) | 316/316 | 0.997 (0.994 - 1.275) |
| F entry 7 m in [0.7, 0.75], sub-interval [0.719351034, 0.725601034], A060.json, (II') of 23514 leaves in 404 root cells | 757 | 0 | 485 (depth 2) | 757/757 | 1.396 (1.062 - 4.197) |
| F entry 7 (I) chart C13, of 58834 leaves in 200 root cells | 319 | 0 | 136 (depth 2) | 319/319 | 1.004 (0.995 - 1.168) |
| F entry 9 m in [0.8, 0.85], sub-interval [0.811783089, 0.818033089], A060.json, (II') of 25769 leaves in 404 root cells | 756 | 0 | 504 (depth 2) | 756/756 | 1.342 (1.064 - 4.528) |
| F entry 9 (I) chart C13, of 50671 leaves in 200 root cells | 319 | 0 | 204 (depth 2) | 319/319 | 0.997 (0.994 - 1.177) |
| F entry 11 m in [0.9, 0.95], sub-interval [0.921959305, 0.928209305], A060.json, (II') of 22299 leaves in 403 root cells | 754 | 0 | 493 (depth 2) | 754/754 | 1.419 (1.075 - 5.236) |
| F entry 11 (I) chart C13, of 39542 leaves in 200 root cells | 320 | 0 | 182 (depth 2) | 320/320 | 0.996 (0.995 - 1.163) |
| F entry 12 m in [0.95, 1.], sub-interval [0.98267634, 0.98892634], A060.json, (II') of 30227 leaves in 404 root cells | 756 | 0 | 491 (depth 2) | 756/756 | 1.407 (1.062 - 5.754) |
| F entry 12 (I) chart C13, of 32946 leaves in 200 root cells | 320 | 0 | 238 (depth 2) | 320/320 | 1.027 (0.995 - 1.160) |
| F entry 17 m in [1.17, 1.22], sub-interval [1.20825011, 1.21450011], A060.json, (II') of 38419 leaves in 403 root cells | 753 | 0 | 542 (depth 5) | 753/753 | 1.463 (1.078 - 14.624) |
| F entry 17 (I) chart C13, of 63361 leaves in 200 root cells | 320 | 0 | 113 (depth 2) | 320/320 | 0.996 (0.994 - 1.143) |
| F entry 18 m in [1.22, 1.22078], sub-interval [1.22033686, 1.22043436], B2.json, (II') of 51202 leaves in 404 root cells | 758 | 0 | 452 (depth 2) | 758/758 | 1.149 (0.998 - 1.452) |
| F entry 18 (I) chart C13, of 98814 leaves in 200 root cells | 319 | 0 | 1 (depth 1) | 319/319 | 0.974 (0.973 - 1.072) |
| F entry 19 m in [1.22078, 1.22156], sub-interval [1.22084097, 1.22093847], B2.json, (II') of 84604 leaves in 404 root cells | 759 | 0 | 390 (depth 2) | 759/759 | 1.107 (0.976 - 1.456) |
| F entry 19 (I) chart C13, of 37215 leaves in 200 root cells | 320 | 0 | 1 (depth 1) | 320/320 | 0.977 (0.975 - 1.073) |
| F entry 20 m in [1.22156, 1.24156], sub-interval [1.22395604, 1.22645604], C1.json, (II') of 2362 leaves in 404 root cells | 643 | 0 | 173 (depth 2) | 643/643 | 1.230 (1.058 - 1.472) |
| F entry 20 (I) chart C13, of 72345 leaves in 200 root cells | 320 | 0 | 8 (depth 2) | 320/320 | 0.984 (0.984 - 1.052) |
| F entry 26 m in [1.46156, 1.56156], sub-interval [1.46896541, 1.48146541], C3.json, (II') of 6420 leaves in 402 root cells | 711 | 0 | 371 (depth 2) | 711/711 | 1.287 (1.063 - 3.469) |
| F entry 26 (I) chart C13, of 60996 leaves in 200 root cells | 319 | 0 | 213 (depth 2) | 319/319 | 1.023 (0.992 - 1.250) |
| F entry 39 m in [2.64, 2.74], sub-interval [2.7248093, 2.7373093], C4.json, (II') of 28400 leaves in 403 root cells | 754 | 0 | 366 (depth 2) | 754/754 | 1.224 (1.063 - 2.800) |
| F entry 39 (I) chart C13, of 104366 leaves in 200 root cells | 320 | 0 | 50 (depth 2) | 320/320 | 0.990 (0.988 - 1.229) |
| F entry 42 m in [2.94, 3.], sub-interval [2.96542551, 2.97292551], C4.json, (II') of 31011 leaves in 403 root cells | 751 | 0 | 230 (depth 2) | 751/751 | 1.219 (1.065 - 2.327) |
| F entry 42 (I) chart C13, of 59282 leaves in 200 root cells | 318 | 0 | 155 (depth 2) | 318/318 | 1.012 (0.987 - 1.105) |
| G centre box B0 | 1024 | 0 | 0 (depth 0) | 1024/1024 | 0.994 (0.983 - 1.024) |
| G (II') off B0, kreq 0.0, of 21480 proved leaves | 5001 | 0 | 1040 (depth 2) | 5001/5001 | 1.220 (0.912 - 1.537) |
| G (I) chart C13, of 300834 proved leaves | 3990 | 0 | 177 (depth 2) | 3990/3990 | 0.979 (0.977 - 1.278) |

Reading of the width ratios. Both sides use the same kind of enclosure (a mean-value form intersected with the
direct enclosure for `T`, `tau_u`, `tau`; direct jets for `Q`; order-2 jets for the Hessian), so ratios near 1 are
expected, and that is what is seen: `tau`, `tau_u`, `Q` and the centre Hessian have median ratios 0.97 to 1.03.
For `T` the Arb ball is a little wider (median 1.14 to 1.25 in B, 1.1 to 1.5 in F, 1.22 in G): the generic series
arithmetic has more dependency than the checker's hand-expanded derivative formulas, and in F and G the numpy
enclosure also uses the mass-centred form while Arb takes the mass ball directly. Boxes near the acceptance
threshold then needed one or two bisections in Arb (rarely up to depth 5); all were confirmed. For the stutter
quantity the Arb closed form (weights `lambda_k`) is usually tighter (median 0.46 to 0.52) than the checker's
`s + ab + s B`. The largest ratios (up to 17 for `N`, 14.6 for one `T` box of F) are isolated boxes where the
algebraic forms differ most; none failed.

Where the smallest values sit: the smallest numpy `Q.lo` of each sampled chart (`1.2e-10` to `3.2e-5`, Arb confirms
`Q > 0` on all of them after at most one bisection) is at shapes with `|w3|` between 0.82 and 0.99, i.e. next to the
Lagrange (equilateral) points `w = (0, 0, +-1)` region of the shape sphere, as expected.

The self-tests (stage S) are an independent check of the formulas themselves, not only of the interval arithmetic:
eq. (T) agrees with the conformal Hessian computed from `U` directly (max difference `2.9e-29`), `K` agrees with
`-s Q/(4F^3)` (`1.7e-29`), the closed form of `N` agrees with its definition from `phi` (`8.5e-28`), `r_ij^2` agrees
with the body positions (`3.2e-31`), and `T(0, m) = -(8m^2 - m - 2)/(m + 2)`, `grad T(0) = 0` for (1, 1, m) (`5.9e-31`).

## Negative controls (all must fail in Arb; all do)

Corrupted barriers (own corruptions):
- c1: (1, 1, 2) with `P = 0` (round circles; `sigma_0` the circle `|zeta| = 1.12`, the paper's source-checker
  control) on the 8,552 sampled (II') boxes: Arb confirms the acceptance on only 5,223 and certifies `T > 0` on 701
  boxes inside the disc `|zeta| < 1.12`. REJECTED.
- c2: (1, 1, 2) with the `eta^2` coefficient raised by 0.3 (and the `xi^2` coefficient by 1%): acceptance confirmed
  on 1,278 of 8,552; certified violations (`T > 0` or `tau_u < 0` on a box with `tau >= t0`) on 7,011. REJECTED.
- c3: band barrier B1.json with `p20 + 0.3` (as mutation g1): the Hessian test passes on 0 of the 1,024 B0 pieces.
  REJECTED.
- c4: stutter family with the wrong side (`sigma` flipped; arc C12-C13 of (1, 1, 2), chart C13): `N` certified
  negative on all 247 boxes. REJECTED.

Boxes from failing mutations (the box and mass of the counterexample reported by the numpy checker on the mutated
certificate in `logs/mutations`, rebuilt on the grid; Arb evaluated on the mutated certificate):
- m1 (one coefficient perturbed, (1, 0.5, 0.45)): Arb `T` in `[+1.105e-2, +2.819e-2]` on the whole box (numpy
  `[+1.147e-2, +2.778e-2]`), `tau - t0 >= 0.861`: certified violation. REJECTED.
- m6 (pole terms removed, (1, 0.2, 0.19)): Arb `T` over the whole box `[-0.337, +0.891]` (wider than numpy's
  `[+0.032, +0.522]`), acceptance not confirmable to depth 6, and on a quarter of the box `T` in `[+0.157, +0.413]`,
  `tau - t0 >= 0.619`: certified violation. REJECTED.
- f4 (A057 `eta^2` coefficient times 1.3, m in [0.567, 0.568]): certified `T` in `[+0.484, +0.805]` on a quarter of the
  box over the whole mass interval, in D. REJECTED.
- f6 (manifest reaching below m*): at the mid mass 0.566 of the failing piece, `T` in `[+3.19e-4, +1.17e-3]` on the
  whole box, `tau - t0 >= 1.97`. REJECTED.
- g1, g2 (band: `p20 + 0.3`; the stage-F barrier A057 on the band): at the reported point and mass 0.566695, Arb
  `T_etaeta = +0.3211`, `det = -0.6706` (g1) and `T_etaeta = +0.0165`, `det = -0.0273` (g2), equal to the numpy values
  to the 4 digits printed: Hessian certified not negative definite. REJECTED.

## Run time

- Sampler (`sample_boxes.py GEBCF big 400 200`): 653 s (stage C re-runs the full (I) searches of the five triples,
  about 7 min of it).
- Arb cross-check (`arb_crosscheck.py SBCEFGX`): 309 s on one process (S 0.1 s, B 157 s, C 14 s, E 0.4 s, F 56 s,
  G 17 s, controls 65 s).

## Exact commands

From `D:\nature-math\waist-cert` (Python 3.11.4, numpy 2.4.6, Windows 11 x64):

    pip install python-flint==0.9.0 numpy==2.4.6
    python -u arb/sample_boxes.py GEBCF big 400 200 > arb/sample_boxes_output.txt
    python -u arb/arb_crosscheck.py SBCEFGX > arb/arb_crosscheck_output.txt

The last line of the output is `ARB CROSSCHECK PASS`. python-flint is pinned to **0.9.0**: the script prints the
version, compares it with the pin and warns on a mismatch; Arb precision is set to 106 bits (`ctx.prec = 106`, as
in `eight/verify/eight_cell_arb.py`). The sampler is seeded (`numpy.random.default_rng(20261225)`), so the samples
are reproducible.

## Limits (what this does and does not show)

- It is a sampled re-check: 120,639 accepted boxes out of about 5.8 million accepted leaves of stages B and C alone (plus those of F and G) in the
  reference runs, chosen to include the hardest ones (smallest margins, C12, `sigma_0`, the Lagrange regions, the
  degenerate centre). It does not replace the full covers.
- Stages F and G are re-checked on mass sub-intervals and root cells chosen by the sampler (16 of the 43 entries of
  F, 1/8 of each entry's mass width, 400 of 4096 (II') root cells and 200 (I) root cells); the leaves are those the
  checker's own search accepts there.
- The partition checks (stage D, the cover tilings), the exact-rational facts (stage A, G1, G2) and the
  boundary-ring checks are not re-done here; they do not use the interval class in the way the box checks do.
- Only single-piece barriers are re-implemented; all certificates of the package are single-piece.
- During development one run (same data) had 4 F boxes that Arb did not confirm: the bisection rule then split only
  in mass as long as the mid mass passed, and hit the depth limit with space never split. With mass and space
  splits interleaved (the final rule) all 4 confirm at depth 2 to 5. No acceptance inequality was changed.
