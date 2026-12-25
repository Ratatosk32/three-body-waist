# Computer-assisted proofs: certificates, checkers and logs

Supplement to the paper "Waists at binary collisions and a mass threshold for two-letter orbits of the strong-force
three-body problem" (Section 6, "The converse", and Appendix A). This folder holds the computer-assisted parts of the
proofs:

- Theorem 12: the class (12) contains no closed geodesic at the five mass triples (1, 1, 0.57), (1, 1, 0.6), (1, 1, 2),
  (1, 0.5, 0.45) and (1, 0.2, 0.19). Stages A to E, checker `verify/waist_check.py` (Appendix A.2).
- Theorem 13(ii): the same for the masses (1, 1, m), every m in [0.567, 3]. Stage F, checker
  `verify/waist_family_check.py` (Appendix A.3).
- Theorem 16(i): the same for the band m* <= m <= 0.567, m* = (1 + sqrt 65)/16 included. Stage G, checker
  `verify/waist_band_check.py` (Appendix A.4).
- The cross-check of the interval arithmetic of the three checkers in Arb (Appendix A.5), folder `arb/`.

Theorem A of the paper (for (1, 1, m), 0 < m <= 3, the class (12) is realised if and only if m < m*) is Theorem 16(ii):
the "if" part is Theorem C, proved by hand, and the "only if" part is Theorems 13(ii) and 16(i). Numbers of theorems,
lemmas, propositions, sections, equations and tables are those of the paper.

The proof in the paper runs as follows:
- Theorem B (no stutters, all masses, Section 5) is proved analytically. It removes the no-stutter condition from the
  reduction.
- Proposition 9: if (I) K <= 0 outside a convex loop sigma_0 around C12 and (II) no closed geodesic lies in
  D-bar \ {C12}, where D is the disc bounded by sigma_0, then the class (12) contains no closed geodesic.
- Lemma 10 (barrier): for tau = -log|zeta| + |zeta|^2 P(zeta) in the chart zeta about C12, a rectangle Q and a level
  t0, the hypotheses (a) tau < t0 on the boundary of Q and (b) T < 0 and tau_u > 0 near every point of
  {tau >= t0} u {0} give a convex loop sigma_0 = {tau = t0} for which (II) holds. The paper calls (a) and (b) (II').
- Lemma 11 (degenerate centre): the same with (b) required only away from zeta = 0, which allows T(0) = 0 at m = m*.
  Lemma 14 (centre test) and Lemma 15 (the centre for (1, 1, m)) supply T < 0 on a punctured box about 0.
- Theorem 12, Theorem 13(ii) and Theorem 16(i): (II') (or its Lemma 11 form) and (I) for sigma_0 hold. They are
  verified here by interval arithmetic.

Each verification is a certificate, read by its checker as untrusted data:
- (II'): the barrier tau. P is a polynomial at four triples and along the family. At (1, 0.2, 0.19) it is a rational
  function whose only pole is at C23. Here Hess_g tau(v, v) = |zeta|^2 T for v tangent to the level set, with T given
  by equation (4) of the paper.
- (I): K < 0 on the sphere minus the three collisions, outside D, checked as W = F Delta F - |grad F|^2 > 0 in the
  chart of each collision (the checkers call W "Q"). A box is set aside as "inside D" only when its image in the C12
  chart lies in the rectangle Q of the certificate and tau.lo > t0 there.
- Theorem B: for each arc between two collisions, the circles through its endpoints are g-convex towards the arc.
  The interval check of N > 0 at each triple (stage E) is a supporting check, not the proof.

The certified numbers are those of Table 2 of the paper (stages A to E) and Table 3 (stages F and G). The mutation
tests, which the paper counts (38 in all: 11 for stages A to E, 10 for stage F, 17 for stage G) but does not tabulate,
are listed below.

## Summary

Every command is run from this folder, with Python 3.11.4 and numpy 2.4.6; the derivations and containment tests also
need sympy 1.14.0 and mpmath 1.3.0, and the Arb cross-check python-flint 0.9.0. No command of this table reads or writes anything
outside this folder. The logged runs were made on the author's machine (Windows 11, x64).

| stage | what it proves | command | verdict |
|---|---|---|---|
| A-E | Theorem 12 at the five triples: inputs and exact facts (A), (II') condition (b) of Lemma 10 (B), (I) K < 0 outside D (C), coverage and condition (a) (D), Theorem B confirmed (E) | `python verify/waist_check.py certificates run` | CHECK ALL PASS; checker md5 fc5923a16eaef05925ba8a8bddd01fec, sha256 c4267fa0479ba83126c903d03a4b29ed84d9a517f42b8a8f67ac908e56ade9fc |
| A-E derivations | equation (4) for T, the identity of Theorem B, the checker's enclosures against sympy | `python derive/derive_sympy.py`, `derive_identity.py`, `derive_checker_formulas.py`, `crosscheck_checker.py`, `crosscheck_checker2.py`, `boxtest.py certificates/barrier_1_0.2_0.19.json` | all identities 0, all values contained |
| A-E mutations | m1 to m10 (11 runs) | `python tools/make_mutations.py tools/mutations_spec.json` then `sh tools/run_mutations.sh` | 11 of 11 rejected (CHECK ALL FAIL) |
| F | Theorem 13(ii): (I) and (II') for (1, 1, m), every m in [0.567, 3], 43 entries, six barriers A057, A060, B2, C1, C3, C4; manifest.json sha256 1509cfd584386f9522c618a76facbf3d3d4a2ece7226d4fc931484031edfb40a | full run: `python verify/waist_family_check.py certificates/family` (long and memory-hungry; split it over 2 processes with `--entries`, see "Running stage F"); combined verdict from the checker's logs: `python -u -B tools/family_stitch.py certificates/family > logs/family_stitch_output.txt 2>&1` | STITCH F PASS on [0.567, 3.0], all 43 entries recomputed from scratch by the frozen checker (`logs/family_stitch_output.txt`); checker md5 dbb11cd7d01b4dfdfcf0eca0dab3832d, sha256 0ae91d2e1f6b93accf8675cb390e7c43aedaa279e4647de6c94b304e991f46ce |
| F derivative test | the m-derivative code of stage F | `python derive/family_deriv_containment.py` (also run by `tools/family_stitch.py`, into `logs/stitch/deriv_containment_output.txt`) | DERIVATIVE CONTAINMENT PASS, 0 of 41,424 |
| F mutations | f1 to f7 with variants (10 mutations) | `python tools/make_family_mutations.py [names]` then `sh tools/run_family_mutations.sh [f1 ... f7]` | 10 of 10 rejected; f2, f3 by the derivative test only |
| G | Theorem 16(i): the band [m*, 0.567], m* included, by Lemma 11 and the centre test (Lemmas 14, 15) | `python verify/waist_band_check.py certificates/band` | CHECK G PASS; checker md5 dabc553b821cbc48cc7e2e82b369ba30, sha256 abd46bfa1c30540c49c3532a4c481b9b424dbd739a1f8f72553ae46f8a1e01bc |
| G containment | the centre code (jets of V, derivatives of P, Hessian of T) | `python derive/band_centre_containment.py` | CENTRE CONTAINMENT PASS, 0 of 22,400 |
| G mutations | g1 to g6 (11 runs) and the review mutants rA to rF: 17 | `sh tools/run_band_mutations.sh` (the shipped mutants; see "Mutation tests of stage G") | 17 of 17 rejected: 11 g and rB1, rB2, rF by the checker, rA, rC, rD by the containment test |
| Arb sampler | lists 120,639 boxes accepted by stages B to G, with the checkers' enclosures (needs `run/` from stage B) | `python -u arb/sample_boxes.py GEBCF big 400 200 > arb/sample_boxes_output.txt` | sampler done |
| Arb | Appendix A.5: the interval class of the three checkers re-checked in Arb ball arithmetic (106 bits) on those boxes, formula self-tests, 10 negative controls | `python -u arb/arb_crosscheck.py SBCEFGX > arb/arb_crosscheck_output.txt` | ARB CROSSCHECK PASS: 0 failures on 120,639 boxes, 0 disjoint enclosures, 10 of 10 controls rejected; script sha256 f13aacbd9b3527ab58d345404ead5462239dd2a3b5cbb7a898ac9731e22aabe7 |

## Contents

    verify/waist_check.py       stages A-E; numpy only, imports nothing from any fitting code
    certificates/HEADER.json    sha256 of every certificate of stages A-E; stage A checks them
    certificates/barrier_*.json one per triple: masses, t0, the rectangle Q, the margin kreq, monomials,
                                coefficients (and the pole at (1, 0.2, 0.19)); coefficients copied bit for bit from
                                the fitting runs
    certificates/stutter_*.json one per triple: the three arcs and the collision each avoids
    run/                        the covers written by stage B and read by stage D (and by arb/sample_boxes.py); the
                                shipped files are those of the reference run, with the md5s printed in
                                logs/check_all_output.txt; any run of stage B rewrites them
    logs/check_all_output.txt   the reference run of stages A-E
    logs/compare_with_sources.txt  regression test of the reference run against the source checkers of the research
    logs/min_tau_u_1_1_0.6.txt  the unrounded d_u tau minimum at (1, 1, 0.6), from tools/print_min_tau_u.py
    logs/mutations/             stages A-E mutations: mutated certificates (certificates/m*/), the mutated checker of
                                m10 (checker_m10/), the log of each run (m*.log, summary.txt)
    derive/                     sympy derivations and cross-checks, importing the packaged checkers;
                                derive/original/ holds the unmodified copies from the research runs

    verify/waist_family_check.py   stage F, the family (1, 1, m); numpy only, independent of waist_check.py
    certificates/family/        stage F inputs: HEADER.json (full sha256), the six tau files, manifest.json
    certificates/family/source/final2.json  the manifest as written by the fitting runs (not read by the checker)
    tools/family_stitch.py      driver of the stage F reference run (see "Stage F")
    derive/family_deriv_containment.py  the m-derivative containment test of stage F, with its _output.txt
    logs/mutations/family/      stage F mutations (certificates/f*/, checker_f*/, f*.log, NOTES.json)
    interim/logs/shard1.txt to shard9.txt, logs/stitch/  the stage F reference result: the checker's logs of all
                                43 entries and the derivative-containment output
    logs/family_stitch_output.txt  the combined verdict over those logs (STITCH F PASS)
    logs/family_subset_output.txt  an earlier run of the same frozen checker on entries 0, 9 and 17

    verify/waist_band_check.py  stage G, the band [m*, 0.567]; numpy only; a copy of stage F with the centre test
    certificates/band/          stage G inputs: HEADER.json (full sha256), B1.json, manifest.json
    logs/band_check_output.txt  the reference run of stage G (CHECK G PASS), with logs/band_check_time.txt
    logs/band_vs_family_source.txt  which definitions of stage G are byte-identical to stage F, and the diff of the others
    derive/band_centre_containment.py  the containment test of the centre code, with its _output.txt;
                                derive/original/band/centre_iv.py is the mpmath prototype it compares with
    logs/mutations/band/        stage G mutations (certificates/g*/, checker_g5*/, checker_r*/, g*.log, r*.log, NOTES.json)

    arb/                        the Arb cross-check: arb_crosscheck.py, sample_boxes.py, the samples (samples_*.npz),
                                both outputs, arb_run_time.txt and ARB-CROSSCHECK.md (method and results in full)

    tools/                      not part of the proof: make_certificates.py, make_family_certificates.py and
                                make_band_certificates.py (built the certificate folders from the fitting runs, which
                                are not part of this package), the mutation makers and runners, compare_with_sources.py,
                                compare_band_with_family.py, print_min_tau_u.py

## Running the checker of stages A to E

    pip install numpy==2.4.6
    python verify/waist_check.py certificates run

It runs on one process; stages B and C do most of the work. It ends with CHECK ALL PASS or CHECK ALL FAIL, with exit
code 0 or 1. Each stage prints the md5 of the checker file, of the source of the functions it uses, and of its inputs. Stage A also prints the
md5 and sha256 of HEADER.json and of every certificate. Platform of the logged run: Python 3.11.4, numpy 2.4.6,
Windows-10-10.0.26200-SP0 (x64).

Options:
- `--triples 1_0.5_0.45` restricts stages B to E to some triples. Stage A always checks every file in the header.
- `--stages AD` runs some stages only. Stage A always runs.
A restricted run can end with CHECK PARTIAL PASS, never with CHECK ALL PASS. The mutation tests use these options to
stay short.

Reference outputs:
- logs/check_all_output.txt: the whole run, CHECK ALL PASS, md5 of verify/waist_check.py
  fc5923a16eaef05925ba8a8bddd01fec.
- logs/compare_with_sources.txt is a regression test, not an independent replication: the packaged checker was
  assembled from the source checkers check_tau.py, check_tau2.py and the stutter checker of the research runs, and the
  test shows that the packaging changed no decision. At the four check_tau.py triples, and at (1, 0.2, 0.19) for
  check_tau2.py, the run reproduces every number of the source outputs exactly (54 fields, ALL IDENTICAL). The fields
  are:
  - (II'): boxes proved and discarded, depth, the certified bounds on T, d_u tau and k_g / r^2, the bounds on the
    boxes wholly in D, the worst box, the per-level counts;
  - the ring maximum and the enclosures of C13 and C23;
  - (I): boxes, outside-cell and inside-D counts and depth in each chart, the total, and min Q.lo.
  It was produced by `python tools/compare_with_sources.py`, which reads the source outputs of the research runs; they
  are not part of this package, so the saved output is the record.

Certified results of the reference run (Table 2 of the paper). k_g / r^2 and T are as printed in the log. The log
prints d_u tau to four decimals, rounded to nearest (0.3055, 0.2900, 0.2989, 1.0000, 0.7218); the column gives it
rounded down safely to four decimals, as in Table 2 (at (1, 1, 0.6) the unrounded minimum is 0.29003,
logs/min_tau_u_1_1_0.6.txt).

| triple | Q | (II') boxes proved / discarded | k_g / r^2 >= | T <= | d_u tau >= | (I) boxes | Theorem B arcs |
|---|---|---|---|---|---|---|---|
| (1, 1, 0.57) | [-2, 2]^2 | 504,260 / 27,104 | 2.0001e-3 | -2.8475e-4 | 0.3054 | 22,844 | 3 of 3, both halves |
| (1, 1, 0.6) | [-2, 2]^2 | 268,652 / 18,164 | 3.0024e-3 | -2.0787e-4 | 0.2900 | 24,080 | 3 of 3, both halves |
| (1, 1, 2) | [-1.3, 1.3]^2 | 1,440,344 / 71,744 | 1.0000e-2 | -1.2345e-3 | 0.2988 | 833,604 | 3 of 3, both halves |
| (1, 0.5, 0.45) | [-1.4, 1.4]^2 | 12,130 / 2,514 | 5.0204e-2 | -6.4328e-2 | 0.9999 | 593,130 | 3 of 3, both halves |
| (1, 0.2, 0.19) | [-1.12, 1.95] x [-1.85, 1.85] | 874,204 / 24,996 | 1.0000e-1 | -1.4335e-2 | 0.7217 | 1,227,270 | 3 of 3, both halves |

The k_g / r^2 bound is the acceptance margin kreq of each certificate, not the true minimum. The floating-point minima
found by the fitting runs are 2.7 to 6 times larger: 0.0113, 0.0173, 0.0273, 0.23, 0.387 (Table 2 caption).

## What each stage of A to E proves

The claim, the paper's five triples, is written in the checker (`PAPER_TRIPLES`), not read from the certificates.
Stage A is a gate: if it fails, the checker stops. Stages B to E always all run, and every failure is listed before
the final line.

- **A, inputs and facts.** The md5 of the checker and of every input are printed. Then, for every file listed in
  HEADER.json:
  - its sha256 must equal the header entry;
  - each triple of the claim must have exactly one barrier and one stutter certificate;
  - the certificates must be well formed: finite numbers, non-negative integer exponents, a pole when the
    monomials are rational, Q a rectangle with 0 in its interior, kreq >= 0;
  - the masses must be the doubles nearest to the paper's decimals, and the one-ulp mass intervals must contain
    those decimals (exact rationals).
  Exact rational facts: the masses are positive, and no end has a waist, i.e. m_k^2 (m_i + m_j)^3 > m_i^2 m_j^2 M at
  all three ends (kappa_2 < 0, condition (a) of Corollary 4). Interval facts: in the chart about C12, C13 and C23 lie
  on the real axis on opposite sides of 0; Sum m_i m_j b_ij contains 0 and the weights are positive, so every equator
  arc is shorter than pi.
- **B, (II') condition (b) of Lemma 10 at each triple.** Adaptive bisection of Q, starting from a 64 x 64 grid. A box
  is discarded when tau.hi < t0. Otherwise it must satisfy, with mean-value enclosures:
  - T.hi < 0;
  - d_u tau.lo > 0;
  - -T.hi >= kreq (sqrt(2F) |grad tau|^3).hi.
  The box that contains C12 is an ordinary box, since T is smooth there. Hence T < 0 and d_u tau > 0 on an open set
  that contains {tau >= t0} u {C12}, which is (b). The run also certifies k_g >= kreq |zeta|^2 for the level sets. If
  a box lies certainly in {tau >= t0} and has T.lo > 0 or d_u tau.hi < 0, it is a certified counterexample, and the
  run stops at that level. The leaves (depth, i, j, verdict) are written to run/cover_<triple>.npz.
- **C, (I) at each triple.** Adaptive boxes cover a square about each collision in its own chart, large enough to
  contain the Voronoi cell of the collision (a ring of 4 x 256 boxes along the boundary of the square must lie
  outside the cell). The square is split into a 64 x 64 root grid indexed by integers, with shared endpoints, and
  boxes are bisected at shared float midpoints. A leaf is accepted if one of the following holds:
  - it lies wholly outside the cell;
  - its image in the C12 chart lies in Q and tau.lo > t0 there, so it lies inside D;
  - W = F Delta F - |grad F|^2 > 0 on it, i.e. K < 0.
  The leaves must then partition the root grid exactly, by the same integer test as stage D. This gives K < 0 on the
  whole sphere outside D, with C13 and C23 included.
- **D, coverage and position (Lemma 10).** The leaves written by stage B must partition Q exactly. This is checked in
  integers:
  - every tree node has 0 or 4 children;
  - no leaf is a node;
  - no leaf appears twice;
  - every root cell is present;
  - the leaf area is n0^2 4^depth.
  Every leaf must be proved or discarded. The 4 x 4096 boxes of the boundary ring of Q must all have tau < t0, which
  is condition (a). The poles of P lie outside Q. C13 and C23 lie outside Q, one on each side of 0, so D contains no
  other collision and misses arc 3.
- **E, Theorem B at each triple (supporting).** The three arcs C12-C13, C12-C23 and C13-C23 are checked, each avoiding
  the third collision. In each collision chart, on both halves eta >= 0 and eta <= 0, the interval check gives N > 0
  (as Q = sigma (1 + B) or sigma (s + a b + s B)) on the whole Voronoi cell. The half-square is split into a 64 x 32
  root grid indexed by integers, with shared endpoints, and the leaves must partition it exactly (integer test).
  Hence the circles through the endpoints of the arc are g-convex towards it on the hemisphere. The certificate must
  consist of exactly these three arcs.
  The second hemisphere follows by reflection. That r_ij^2 = a_ij + b_ij . w has no w3 term holds by construction:
  q_i - q_j is a real combination of the Jacobi vectors z1, z2, so r_ij^2 contains |z1|^2, |z2|^2 and Re(z1 conj z2)
  only. Stage E recomputes each r_ij^2 in exact rationals from the decimal masses and the Jacobi vectors of Section 2
  of the paper, as a quadratic form in the real coordinates of u1 = q2 - q1 and u2 = q3 - (m1 q1 + m2 q2)/(m1 + m2).
  It checks that the form is a function of w, that its w3-coefficient is zero, and that the intervals m_i m_j, a_ij,
  b_ij used by the charts contain the exact values. So w3 -> -w3 is an isometry of g. It fixes the equator
  pointwise, maps each arc to itself and exchanges the hemispheres. A stutter arc in w3 < 0 would therefore map to a
  stutter arc in w3 > 0. The lower half is also checked directly. N depends on xi and |zeta|^2 only, so the
  enclosures are the same.

Together: by B and D, the hypotheses (a) and (b) of Lemma 10 hold, so sigma_0 is a real-analytic, simple, convex
loop around C12 that bounds a disc D containing no other collision and missing arc 3, and (II) holds. By C, (I)
holds. Theorem B (proved in the paper, confirmed by E) excludes stutters. Proposition 9 then gives Theorem 12.

To rebuild certificates/ from the fitting runs: `python tools/make_certificates.py` (it reads the research folders,
which are not part of this package; the shipped certificates and their sha256 in HEADER.json are the inputs).

## Mutation tests of stages A to E

    python tools/make_mutations.py tools/mutations_spec.json    # writes logs/mutations/certificates/m*/, run_m8/, checker_m10/
    sh tools/run_mutations.sh                                   # writes logs/mutations/m*.log; summary.txt is the console output

Each mutated set m1 to m9 (except m8) is a full copy of certificates/ with one change. The header is re-hashed after
the change (except in m5), so stage A does not stop the mutation and the stage named below has to catch it. m8
changes the cover in a copy of the run directory. m10 changes the checker itself: a copy in which stage C drops one
root box of each chart square, so that this box is never examined; only the partition check of stage C can see the
gap. The first line of each log states the change; the change list is also in logs/mutations/certificates/NOTES.json.
All eleven mutations are rejected, with exit code 1 and CHECK ALL FAIL:

| mutation | change | rejected by | reason in the log |
|---|---|---|---|
| m1_coef_perturbed | (1, 0.5, 0.45): constant term of P, -0.1659 -> +0.1341 | B (and D) | certified counterexample: a box at (-0.699, -0.524) lies in {tau >= t0} (tau.lo - t0 = 0.86) and has T in [+0.0115, +0.0278]; 10,126 open boxes; D: open leaves in the cover, 1,960 ring boxes with tau.hi >= t0 |
| m2_t0_raised | (1, 0.5, 0.45): t0 -0.747 -> -0.447, so sigma_0 cuts the K > 0 lobes | C | (I) not proved: in the chart of C13, 46,238 open boxes have Q.hi < 0, i.e. K > 0 certified outside the new D |
| m3_Q_shrunk | (1, 0.5, 0.45): Q -> [-0.9, 0.9] x [-1.4, 1.4] (D reaches abs(xi) = 1.02) | D | boundary ring: 3,780 of 16,384 ring boxes not certified tau < t0, e.g. at (0.9, 0) tau.hi = -0.314 >= t0 = -0.747 |
| m4_mass_changed | (1, 0.5, 0.45): m3 0.45 -> 0.46 in the barrier certificate | A | masses (1.0, 0.5, 0.46) are not the paper's triple (1, 0.5, 0.45) |
| m5_wrong_hash | HEADER.json: one hex digit of the sha256 of barrier_1_1_2.json | A | sha256 of barrier_1_1_2.json differs from the header |
| m6_pole_term_removed | (1, 0.2, 0.19): pole term eta^2 s (coefficient 0.560) removed | B (and C, D) | certified counterexample: a box at (-0.394, -0.513) lies in {tau >= t0} (by 0.62) and has T in [+0.032, +0.522]; 15,082 open boxes |
| m7_stutter_beyond_endpoint | (1, 1, 2): arc 1 replaced by the circles through C12 and the equator point at tan 0.15 beyond C13 | E | in the C13 chart 4,445,900 boxes with Q.hi < 0 (of 4,454,632 open), Q.lo down to -0.1055 at C13 (= a b); also not an arc between collisions, and not the three arcs |
| m7b_stutter_long_side | (1, 1, 2): arc 1 replaced by the circles C12-C13 measured from the long side | E | Q.hi < 0 on all open boxes in all three charts (Q.lo down to -3.9); also not of the form of Theorem B |
| m8_box_deleted | run dir: one proved leaf (depth 1, [-0.569, -0.547] x [-0.788, -0.766]) removed from the cover of (1, 0.5, 0.45) | D | cover not a partition of Q: 1 gap, leaf area 65,532 != 65,536; the uncovered box is named |
| m9_collision_in_Q | (1, 1, 0.6): Q -> [-2.2, 2.2]^2 | D | C13 and C23 (xi = +-2.0817) lie in Q |
| m10_C_root_box_dropped | checker copy: in stage C the root box (i, j) = (32, 32) of the 64 x 64 grid of each chart square is never examined, at (1, 0.5, 0.45) | C (the partition check) | in each of the three charts the cover is not a partition of the square [-1.5, 1.5]^2: 1 gap, at (depth, i, j) = (0, 32, 32); e.g. leaf area 4,095 != 4,096 in the chart of C12 |

Stage B stops as soon as a level contains a certified counterexample. That is a box certainly in {tau >= t0} with
T.lo > 0 or d_u tau.hi < 0. This changes nothing in a passing run, where such a box cannot exist. m7 and m7b run
stages A and E only, m8 runs A and D only, and m10 runs A and C only, because the mutation touches nothing else. All
the others run every stage on their triple.

## What is trusted

Table 4 of the paper summarises this section for all three checkers. The checker reads the certificates as untrusted
data and recomputes every decision itself. It imports only json, math, hashlib, inspect, fractions, os, platform, sys,
time and numpy, and nothing from any fitting code. A wrong certificate can make a box fail. It cannot make a box pass.
What must be trusted:

1. **IEEE outward rounding.** Each interval operation (+, -, *, /, sqrt) is computed in double precision and widened
   by one ulp on each side with `np.nextafter`. This is sound on hardware with correctly rounded IEEE 754 arithmetic
   in round-to-nearest mode, which numpy uses by default. Each mass, and each decimal constant of the problem, is
   an interval that contains it. Stage A checks with exact rationals that each mass interval contains the paper's
   decimal value. Certificate coefficients are binary floats and are used as exact rationals. Every decisive test is
   a strict comparison (`T.hi < 0`, `tau.hi < t0`, `Q.lo > 0`, ...), and such a test is False on NaN, so a NaN (numpy
   warns about `0 * inf` once per run) can only make a box fail. Cross-checked in Arb (section "Arb cross-check").
2. **The interval log** (`_log_point`, `iv_log`). It is built from the operations above. `frexp` splits the
   argument exactly as m 2^e. Then log m = 2 atanh((m - 1)/(m + 1)) is summed to 24 terms, with the geometric tail
   bound z^49 / (49 (1 - z^2)), and ln 2 is a one-ulp interval. It is used only for -log|zeta| in tau.
3. **The formula for T**, equation (4) of the paper, derived in Appendix D, and its sympy derivation. `T_formula`
   evaluates the quotient T = Hess_g tau(v, v) / |zeta|^2, v = (-tau_chi, tau_u), in the cylinder coordinates
   (u, chi) of the chart about C12. Its derivation and checks are in derive/:
   - derive_sympy.py: Hess from the Christoffel symbols equals the conformal formula. S_cyl from sympy
     differentiation equals |zeta|^2 T at random rational P, V and random points (difference 0 at 40 digits). Also
     T(0) = (c - 2aV0)/c.
   - crosscheck_checker.py and crosscheck_checker2.py: the checker's interval T contains the sympy value of
     S_cyl / r^2, with U built from the affine r_ij^2 in exact rationals. These cover the polynomial P at
     (1, 1, 2) and the rational P at (1, 0.2, 0.19).
   - boxtest.py: on 900 random boxes, the box enclosures of T, d_u tau and tau contain all sampled point values.
   - For Theorem B: derive_identity.py proves the identity Hess_g tau_j(v, v) = (b - a)^3 eta N / |P|^4, and the
     closed form of N, symbolically. derive_checker_formulas.py proves that the Q of stage E is N or s N.
   The copies at the top of derive/ import verify/waist_check.py, so they test the packaged code (boxtest.py and
   crosscheck_checker2.py take a certificate, e.g. `python derive/boxtest.py certificates/barrier_1_0.2_0.19.json`).
   Outputs derive/*_output.txt. The three that import the checker (boxtest, crosscheck_checker,
   crosscheck_checker2) were rerun on 2026-12-24 against the checker of md5 fc5923a16eaef05925ba8a8bddd01fec, with
   byte-identical outputs; the other three do not import it. derive_sympy and derive_identity give 0 for every
   identity. crosscheck_checker: 12 of 12 sympy values inside the checker's T, max relative difference 6.3e-15.
   crosscheck_checker2: all contained, 2.1e-15. boxtest: 0 violations. derive_checker_formulas: ALL ZERO, 1.7e-11 in
   floating point. derive/original/ holds the scripts as written, with their outputs.
4. **The mathematics on paper.** Lemma 8 (maximum principle), Lemma 10 (barrier), which turns stages B and D into
   (II), Theorem B (no stutters, proved analytically; stage E only confirms it), and Proposition 9, which turns (I)
   and (II) into the absence of a closed geodesic in the class (12). The proofs are in Section 5 and Appendix D. The
   checker does not verify them.
5. **The bookkeeping of the checker.** Every adaptive cover is checked by an exact integer test that its leaves
   partition the root grid: stage D for the cover of Q that stage B writes out, stages C and E for the covers of their
   chart squares, in memory. The geometric argument behind it is this. In stage B the root grid comes from one
   `np.linspace` array, and in stages C and E from one integer-indexed array `exact_grid` (the rounded values of
   lo + (hi - lo) k / n, with the end points set exactly and the array checked to be strictly increasing); adjacent
   root boxes use the same array entry as their common edge. The children of a box use the float midpoint
   m = 0.5 (lo + hi), and both children use the same m. So in the reals, the boxes of a partition of the integer tree
   tile the square exactly, whatever the half-side of the square.

## Stage F: the mass family (1, 1, m)

Stage F is a separate checker, `verify/waist_family_check.py`, with its own certificate folder `certificates/family/`.
It does not import `waist_check.py`, and `waist_check.py` is unchanged (md5 fc5923a16eaef05925ba8a8bddd01fec), so
stages A to E and their reference log are not affected. It is a separate file because stage A rejects any header
file whose triple is not one of the five paper triples, so the family files cannot be listed in
`certificates/HEADER.json` without changing stage A.

### What it proves

The statement that the checker's last line calls "(a)-(c) of the family proposition", on the range of the manifest.
With Lemma 10, Theorem B and Proposition 9 it gives Theorem 13(ii) of the paper (proof of Theorem 13, Appendix A.3).
The manifest of `certificates/family/` has 43 entries and the range m3 in [0.567, 3.0]; it contains the triple
(1, 1, 2) of stages A to E (in the C3 entry [1.96156, 2.06156]). For the masses (1, 1, m3) and every m3 in the range,
let (tau, t0, rectangle, kappa) be those of an entry whose interval contains m3. Then:
- (a) D = {tau >= t0} u {C12} is a closed disc inside the rectangle, star-shaped about C12 in the chart. It contains
  no collision other than C12, misses arc 3, and is bounded by the smooth simple loop sigma_0 = {tau = t0};
- (b) on an open neighbourhood of D minus {C12}, d tau/du > 0 (the log prints the certified lower bound), and every
  level set of tau has geodesic curvature for g, towards C12, of at least kappa |zeta|^2, where kappa is the entry's
  kreq (5e-4 on [0.567, 0.568], 1e-3 on [0.568, 1.22156], 1e-2 on [1.22156, 1.27156], 3e-3 on [1.27156, 3.0]). In
  particular sigma_0 is strictly convex;
- (c) K < 0 on the complement of D.
(a) and (b) follow from (II') of Lemma 10, which the checker verifies at every fixed m3 of each entry; hence (I) and
(II) of Proposition 9 hold along the family. Stage F does not certify the no-stutter condition, which Theorem B proves
analytically for all masses. It also does not certify the stage A facts at the ends C13 and C23 (kappa_2 < 0 there,
the balance of the collision triangle); the proof of Theorem 13(ii) gets kappa_2 < 0 at all three ends from
m >= 0.567 > m* (Section 6.4). The rectangle is part of each entry. The six barriers (tau_1 to tau_6 of Table 3), with
their rectangles:

| barrier | m3 | entries | rectangle | kreq |
|---|---|---|---|---|
| A057 (tau_1) | [0.567, 0.6] | 5 | [-1.6, 1.6] x [-2, 2] | 5e-4 on [0.567, 0.568], 1e-3 |
| A060 (tau_2) | [0.6, 1.22] | 13 | [-1.6, 1.6] x [-2, 2] up to 1.07, [-1.5, 1.5] x [-2, 2] on [1.07, 1.22] | 1e-3 |
| B2 (tau_3) | [1.22, 1.22156] | 2 | [-1.25, 1.25] x [-1.3, 1.3] | 1e-3 |
| C1 (tau_4) | [1.22156, 1.27156] | 3 | [-1.25, 1.25] x [-1.5, 1.5] | 1e-2 |
| C3 (tau_5) | [1.27156, 2.2] | 11 | [-1.25, 1.25] x [-2, 2] | 3e-3 |
| C4 (tau_6) | [2.2, 3.0] | 9 | [-1.25, 1.25] x [-2, 2] | 3e-3 |

B2 is byte-identical to the barrier of (1, 1, 2) in stages A to E (sha256 3181b3f2...). All six are polynomials of
degree 6 with even exponents in xi and eta, so the C23 symmetry gate below applies to every entry.

### Running stage F

    python verify/waist_family_check.py certificates/family

This recomputes every entry in one process. It is long (several hours on one process) and memory-hungry: one
checker process held up to about 1.1 GB of private memory in the logged runs, and a run on 4 parallel processes was stopped by the operating system for low
memory on the author's machine. It ends with `CHECK F PASS`, `CHECK F PARTIAL PASS` (only when `--entries` restricts the run)
or `CHECK F FAIL`, with exit code 0 or 1. `--entries 0,9,17` recomputes only those manifest entries, and
`--entries none` recomputes none; the chaining check always covers the whole manifest. On a machine with limited
memory, 2 parallel processes are a good split:

    mkdir -p rerun
    python -u -B verify/waist_family_check.py certificates/family --entries 0,2,4,6,8,10,12,14,16,18,20,22,24,26,28,30,32,34,36,38,40,42 > rerun/half1.txt 2>&1
    python -u -B verify/waist_family_check.py certificates/family --entries 1,3,5,7,9,11,13,15,17,19,21,23,25,27,29,31,33,35,37,39,41 > rerun/half2.txt 2>&1
    python -u -B tools/family_stitch.py certificates/family --logs rerun/half1.txt rerun/half2.txt --run-dir rerun > rerun/family_stitch_rerun.txt 2>&1

Each of the first two ends with `CHECK F PARTIAL PASS`; the last combines them (rules under "How the driver reads
checker logs"), runs the derivative-containment test into `rerun/deriv_containment_output.txt`, and ends with
`STITCH F PASS ... F2 of all 43 entries by the checker md5 dbb11cd7d01b4dfdfcf0eca0dab3832d (43 from earlier checker
logs, 0 recomputed now); derivative containment PASS`. The same is done in one command, which starts the checker
itself on 2 processes, by `python -u -B tools/family_stitch.py certificates/family --logs --jobs 2 --run-dir rerun`
(`--logs` with no names reads no earlier log, so every entry is recomputed).

**Reference result.** All 43 entries were recomputed from scratch by the frozen checker (md5
dbb11cd7d01b4dfdfcf0eca0dab3832d), each run with `--entries`, in parallel processes on 2026-12-25 (Python 3.11.4, numpy
2.4.6, Windows x64). The checker's logs are `interim/logs/shard1.txt` to `shard9.txt` (entries 0 to 41; shards 1 to 3
ran on a snapshot of the manifest with the first 26 entries, shards 4 to 9 on snapshots with 38 and 42, with entry
inputs identical to the final manifest's) and `logs/stitch/new_shard1_20261225-123315.txt` (entry 42, with the
derivative test). The combined verdict is

    python -u -B tools/family_stitch.py certificates/family > logs/family_stitch_output.txt 2>&1

which reads these logs (the default `--logs`), rechecks hashes and chaining, finds every entry proved, so recomputes
nothing, and reruns the derivative-containment test into `logs/stitch/deriv_containment_output.txt`. Its last
line, `logs/family_stitch_output.txt`, 2026-12-25:

    STITCH F PASS: for every m3 in [0.567, 3.0] and masses (1, 1, m3), (a)-(c) of the family proposition with the
    tau, rectangle and kappa = kreq of an entry containing m3; F0 and F1 run now; F2 of all 43 entries by the checker
    md5 dbb11cd7d01b4dfdfcf0eca0dab3832d (43 from earlier checker logs, 0 recomputed now); derivative containment PASS

Rerunning that command rewrites `logs/stitch/deriv_containment_output.txt` and recomputes nothing.

Counts and bounds per barrier, summed from the 43 per-entry lines of `logs/family_stitch_output.txt`. They are
deterministic (same checker, same certificates).


| barrier | m3 | entries | (II') proved | (I) boxes | T <= | tau_u >= (printed) |
|---|---|---|---|---|---|---|
| A057 | [0.567, 0.6] | 5 | 2,778,816 | 745,952 | -7.5649e-05 | 0.3063 |
| A060 | [0.6, 1.22] | 13 | 9,774,312 | 9,807,778 | -6.1476e-05 | 0.2907 |
| B2 | [1.22, 1.22156] | 2 | 1,589,840 | 4,024,150 | -1.2544e-04 | 0.2959 |
| C1 | [1.22156, 1.27156] | 3 | 89,636 | 6,551,220 | -1.3880e+00 | 1.0000 |
| C3 | [1.27156, 2.2] | 11 | 1,058,376 | 15,012,370 | -8.4967e-02 | 1.0000 |
| C4 | [2.2, 3.0] | 9 | 3,519,464 | 16,217,090 | -5.1747e-04 | 0.2518 |
| all | [0.567, 3.0] | 43 | 18,810,444 | 52,358,560 | -6.1476e-05 | 0.2518 |

Over the 43 entries: k_g/r^2 >= 5e-4 (the kreq), T <= -6.1476e-05 (entry 5, [0.6, 0.65]), min Q.lo 6.22e-12. The log
prints tau_u to four decimals, rounded to nearest; the unrounded minima are 0.30626, 0.29070, 0.29593, 0.99999, 0.99999
and 0.25177, so Table 3 quotes 0.3062, 0.2906, 0.2959, 0.9999, 0.9999 and 0.2517 (rounded down), and T <= -6.14e-5 for
the whole range.

**The certificates.** `certificates/family/source/final2.json` is the combined manifest as written by the fitting
runs (43 entries, cover [0.567, 3.0], sha256 60a5906fb86c6565173d414e7cff1107496ef0649c42ad7da4a88bbaee34f3a9).
`tools/make_family_certificates.py` turned it into `certificates/family/`: it copies the six tau files byte for byte,
writes `manifest.json` (sha256 1509cfd584386f9522c618a76facbf3d3d4a2ece7226d4fc931484031edfb40a) and `HEADER.json`,
and refuses manifests whose covers do not chain exactly. The manifest's `controls` are not copied: the expected
failures are the mutation tests below. final2.json names its tau files as `../taus/<name>.json`, so to rebuild the
manifest from it inside this folder, stage the two next to each other and write to a new folder (not over
`certificates/family/`):

    mkdir -p rebuild/runs rebuild/taus
    cp certificates/family/source/final2.json rebuild/runs/
    cp certificates/family/A057.json certificates/family/A060.json certificates/family/B2.json certificates/family/C1.json certificates/family/C3.json certificates/family/C4.json rebuild/taus/
    python -B tools/make_family_certificates.py --out rebuild/family rebuild/runs/final2.json
    sha256sum rebuild/family/manifest.json    # 1509cfd584386f9522c618a76facbf3d3d4a2ece7226d4fc931484031edfb40a

This reproduces `manifest.json` byte for byte; the new `HEADER.json` differs from the shipped one only in its `source`
fields. The tau files themselves are the fitting runs' output; their sha256 are in `HEADER.json`.

**Earlier runs.** `logs/family_subset_output.txt` is a run of the same frozen checker on entries 0, 9 and 17 only
(CHECK F PARTIAL PASS).

### The stages of stage F

- **F0, inputs.** The checker prints its own md5 and sha256 and the md5 of the source of every proof function. Every
  file of `certificates/family/HEADER.json` must exist and match its full sha256. The header must list exactly one
  manifest and only tau files. Every tau file the manifest names must be in the header, and the manifest must be well
  formed: decimal-string mass endpoints with 0 < lo < hi, a decimal-string kreq >= 0, a rectangle with 0 in its
  interior, and an integer I_split >= 1. Fields of an entry other than tau, m, kreq, L and I_split are reported and
  ignored, so a "proved" record written into the manifest has no effect.
- **F1, chaining.** The claimed range [cover lo, cover hi] must be the union of the entries' closed intervals, in
  exact rationals from the decimal strings. Sorted, the first interval starts at cover lo, each starts exactly where
  the previous one ends, and the last ends at cover hi. A gap of any size and any overlap both fail.
- **F2, every entry recomputed from scratch.** There is no ledger and no audit: nothing computed earlier is read. For
  each entry, with m1 = m2 = 1 exact and m3 in the float interval [flo, fhi] that contains the exact decimal interval:
  - (II'): the ring of 4 x 4096 boxes on the boundary of the rectangle has tau < t0. C13 and C23, enclosed as unions
    over 64 mass pieces, lie outside the rectangle, one on each side of 0. Then comes the adaptive search over
    rectangle x [flo, fhi], from a 64 x 64 grid. Each piece (box, mass interval) is discarded when tau.hi < t0, which
    does not involve m. Otherwise it is accepted when, over its whole mass interval, T.hi < 0, tau_u.lo > 0 and
    -T.hi >= kreq (sqrt(2F)|grad tau|^3).hi. T is the intersection of the direct enclosure and the mass-centred form
    T(box, m_c) + dT/dm3(box, mass interval) (M - m_c). If the piece fails but passes at its mid mass, it is split in
    mass, into two halves at the same float midpoint. Otherwise it is split in space, into four. If a piece lies
    certainly in D and has T.lo > 0 or tau_u.hi < 0 over its mass interval, or T.lo > 0 at its mid mass, it is a
    certified counterexample and the search stops; a passing run has no such piece.
  - (I): in the charts of C12 and C13, and of C23 unless the symmetry below applies, the same as stage C, with each
    box carrying a mass interval. A piece is accepted if, over its whole mass interval, it lies outside the cell, or
    its image in the C12 chart lies in the rectangle with tau.lo > t0, or Q.lo > 0. The square is bounded by a ring of
    4 x 256 boxes outside the cell for each of 32 mass pieces. With I_split > 1, (I) runs on that many exact equal
    sub-intervals.
  - **Partition check** (after each (II') search and each (I) chart). Every piece carries an integer cell: space
    depth, i, j, mass depth, k. Every accepted or discarded leaf is kept, and the check has three parts:
    - the integer cells tile [0, n0]^2 x [0, 1] exactly, checked by rebuilding the tree from the top. A node must be
      a single leaf, or all its leaves are finer in space and it splits into 4, or all are finer in mass and it splits
      into 2; anything else is a gap or an overlap. Every code must be accepted or discarded;
    - each leaf's float box and mass interval must equal the float image of its integer cell, recomputed from the
      root grid by the same midpoints;
    - the exact rational sum of the leaf volumes must equal the volume of rectangle x [flo, fhi] (or square x mass
      interval). Given the first two parts this is redundant; it is a cross-check.
    The root grids share their endpoints (one `linspace` array per axis, checked strictly increasing with exact end
    points). The mass pieces are checked strictly increasing. So, as in stage D, a tiling of the integer cells maps to
    a tiling of the float domain, and for every fixed m3 in [flo, fhi] the pieces whose mass interval contains m3
    cover the rectangle (or square). This is what Lemma 10 and (I) need.

### How the driver reads checker logs

`tools/family_stitch.py <certdir>` uses a checker log only if its STAGE F0 line names the checker md5
dbb11cd7d01b4dfdfcf0eca0dab3832d, its STAGE F0 passed, and it is complete, with a final `CHECK F` line. A manifest
entry counts as proved by a log only if that log has an entry block with the identical m strings and tau sha256, the
same kreq string, rectangle and I_split, an (II') PROVED line, an (I) PROVED line and the verdict `PROVED`. Positions
in the manifest are not used. Driver records (results.jsonl) are never read. Two logs that disagree on an entry make
the run fail. It prints the sha256 of every log it used. Without `--logs`, it also reads the logs of the earlier runs
(`interim/logs/shard*.txt`, `logs/stitch/new_shard*.txt`) and recomputes only the entries they do not cover;
these are exactly the logs of the reference result. `--logs` with no names reads no earlier log, so every entry is
recomputed. Tests on edited copies of a log were handled as required: a changed checker md5 or a missing final line,
the log is refused; a changed kreq, rectangle or tau sha256, the entry counts as missing; a changed verdict, the entry
fails, or is reported as a conflict when the genuine log is also given.

### C23 by symmetry

The checker skips the chart of C23 exactly when `float(m1) == float(m2)` (always, since m1 = m2 = 1.0 is fixed in
`check_entry`) and every monomial of P has an even xi-exponent. Both conditions are evaluated from the data and
printed for each entry (`C23 by symmetry: True (m1 == m2 as floats: True, every xi-exponent of P even: True)`). If the
tau has an odd xi-power, the C23 chart is run. The argument (Appendix A.3): for m1 = m2, `coeffs` gives the pairs 13
and 23 equal c, equal a, equal b0 and opposite b1, and the pair 12 has b = (a12, 0). So U(w) is even in w1, and
w1 -> -w1 is an isometry of g. It fixes C12, exchanges C13 and C23, and so exchanges their Voronoi cells, as
`outside_cell` defines them. In the chart of C12 it is xi -> -xi, and tau even in xi gives R(D) = D. Hence K < 0 on
(cell of C13) \ D implies K < 0 on (cell of C23) \ D.

### The derivative-containment test

    python derive/family_deriv_containment.py

The m-derivative code is new relative to stages A to E. It is coeffs_dm3, Vm_jet, and T_dm3 (T_formula run on
first-order numbers in m3). If it were wrong, enclosures could be too narrow, and the run itself need not notice:
T < 0 with margin still "proves" a true statement. The test builds the pair coefficients, V and T in sympy from the
same mass formulas (m1 = m2 = 1 as integers, P from the tau file as exact rationals), differentiates them
symbolically in m3, and evaluates them in mpmath at 40 digits. The checker under test is imported from its path
(`--checker`). It checks that:
- the derivatives d(c, a, b0, b1)/dm3 of the pairs 13 and 23 lie in `coeffs_dm3`'s enclosures, at 207 masses in
  [0.3, 3], as points and as width-1e-3 intervals;
- dV/dm3, d2V/dm3 dxi and d2V/dm3 deta lie in `Vm_jet`'s enclosures, at random points of 400 random boxes x mass
  pieces in the manifest's range;
- dT/dm3 lies in `T_dm3`'s enclosure, and T in the final enclosure that check_II tests, for each tau of the manifest.
  This uses 150 boxes of the checker's own sizes in the entries' rectangles, each with a random mass piece inside an
  entry of that tau, sampled at 8 points x 4 masses.
A NaN enclosure is counted separately, as no claim: the checker turns it into (-inf, inf), so it can never accept a
box. `derive/family_deriv_containment_output.txt` is the run on an earlier 18-entry manifest (0 of 22,224). On
the final certificates: DERIVATIVE CONTAINMENT PASS, 0 of 41,424 values outside (coeffs_dm3 0 of 6,624; Vm_jet 0 of
6,000 on [0.567, 3.0]; 0 of 4,800 samples for each of A057, A060, B2, C1, C3, C4; 32 NaN no-claim enclosures for each
of A060, C3 and C4) (`logs/stitch/deriv_containment_output.txt`, written by the stitch that gives the
reference verdict).

### What stage F trusts, beyond stages A to E

1. The interval core and T formula of stages B and C (items 1 to 3 of "What is trusted"), byte-identical to
   `waist_check.py`.
2. **The m-derivative formulas** (Appendix A.3). dmu3/dm3 = M12^2/M^2, d(A^2)/dm3 = -(dmu3/dm3)/mu3^2,
   dA/dm3 = -A^3 (dmu3/dm3)/2, B independent of m3, dc = m1 (resp. m2), da = d(A^2)/2, db0 = -d(A^2)/2, db1 = B dA,
   and d/dm3 [c/D] = dc/D - c dD/D^2. They are checked by the derivative-containment test above. The run does not
   check them itself (mutations f2, f3 below).
3. **The mean-value form in m.** T(x, m) is contained in T(x, m_c) + dT/dm3(x, M) (M - m_c) for m, m_c in M, with
   dT/dm3 enclosed over the whole box x the whole mass piece. This holds because, for m1 = m2 = 1 fixed, T depends on
   m3 only through V, Vx and Vy (c12 = a12 = 1, and the chart of C12 does not depend on m3).
4. **The symmetry used for C23**, under the two code-level conditions above.
5. **The bookkeeping**, now checked by the partition check: the integer tiling, the float images, and the geometric
   argument that a tiling of the integer cells is a tiling of the float domain (shared-endpoint root grids, shared
   float midpoints in space and in mass).
6. **The binding of the claim to the manifest.** The range proved is what the manifest's `cover` says. The checker
   prints it on its last line.

What it does not trust: no proved record, no ledger and no earlier run.

### Mutation tests of stage F

    python tools/make_family_mutations.py        # writes logs/mutations/family/certificates/f*/ and checker_f*/
    sh tools/run_family_mutations.sh             # writes logs/mutations/family/f*.log

Each certificate mutation is a copy of `certificates/family/` with one change, and the header is re-hashed (except in
f4b) so that the later stages have to catch it. f1 to f3 are copies of the checker with one line changed, run on the
genuine certificates. The change list is in `logs/mutations/family/NOTES.json`, and the first line of each log
states the change. f1 to f6 were made on an earlier 18-entry manifest of [0.567, 1.22] (their entries are identical
in the final one), f7 on the final 43-entry manifest, all with the checker of md5 dbb11cd7d01b4dfdfcf0eca0dab3832d.
They recompute entry 0 ([0.567, 0.568]) unless stated otherwise. `python tools/make_family_mutations.py f7` rebuilds
only the named mutations and keeps the other entries of NOTES.json; `sh tools/run_family_mutations.sh f7` runs only f7.

| mutation | change | rejected by | reason in the log |
|---|---|---|---|
| f1_mass_split_gap | checker: the upper child of each mass split starts at c + (a1 - c)/4 | F2, partition check | the search "passes" (483,300 boxes, every test met), but 5,532 leaves have a mass interval that is not the image of their cell (e.g. [0.567625, 0.568] for the cell [0.5675, 0.568]), and the exact volume ratio is 0.99786 |
| f2_dm3_wrong_sign | checker: d(A^2)/dm3 with the wrong sign | the derivative-containment test; NOT the checker | test: 14,187 of 22,224 values outside (coeffs_dm3 3,312 of 6,624, Vm_jet 5,426 of 6,000, dT/dm3 5,100 of 9,600, T itself outside the final enclosure at 349 samples); checker: entry 0 PROVED, 503,916 boxes, CHECK F PARTIAL PASS, exit 0 |
| f3_dV_term_dropped | checker: the dc/D term of dV/dm3 dropped | the derivative-containment test; NOT the checker | test: 9,614 of 22,224 outside (coeffs_dm3 0 of 6,624, since the bug is downstream; Vm_jet 4,909 of 6,000, dT/dm3 4,292 of 9,600, T outside 413); checker: entry 0 PROVED, 481,536 boxes, exit 0 |
| f4_tau_corrupted | A057.json: coefficient of eta^2 times 1.3, header re-hashed | F2, recomputation | certified counterexample at round 0: box centre (-0.4375, -1.0469), side 0.025, certainly in D (tau.lo - t0 = +0.025), T in [+0.022, +1.17] over the whole mass piece |
| f4b_tau_corrupted_no_rehash | the same file, header not re-hashed | F0 | sha256 of A057.json differs from the header |
| f5_manifest_gap | manifest: entry [0.7, 0.75] removed (`--entries none`) | F1 | gap (7/10, 3/4) |
| f5b_manifest_tiny_gap | manifest: [0.568, 0.572] -> [0.5680001, 0.572] | F1 | gap (71/125, 5680001/10000000) |
| f5c_manifest_overlap | manifest: [0.65, 0.7] -> [0.64, 0.7] | F1 | overlap: an entry starts at 0.64 before the previous one ends at 0.65 |
| f6_below_mstar | manifest: first entry [0.564, 0.568], range from 0.564 < m* = 0.56639 | F2, at C12 | certified counterexample next to C12: box centre (0.0031, -0.1211), side 0.00625, certainly in D, T at the mid mass 0.566 < m* in [+2.8e-4, +1.2e-3]; the failed boxes include the one containing C12 |
| f7_forged_entry | final manifest: the three C1 entries [1.22156, 1.24156], [1.24156, 1.26156], [1.26156, 1.27156] replaced by one forged entry [1.22156, 1.27156], same tau C1, kreq 0.01 and rectangle, with a written "proved" record; range [0.567, 3.0] and chaining unchanged, 41 entries (`--entries 20`) | F2, recomputation | F0 PASS and F1 PASS (no gap, no overlap), the record fields are reported as ignored. (II') passes (35,752 boxes, 7,800 mass splits), then (I) is NOT PROVED: 450,802 open boxes in the chart of C13 |

f2 and f3 show that a wrong m-derivative is not seen by the run, because T < 0 holds with margin. The
derivative-containment test is what rejects such a bug, so it is part of the stage F check and must be re-run with
every change of the checker. The lower end of f6 is 0.564 rather than 0.566: then the mid mass 0.566 of the first
piece lies below m*, and the run ends early with a certified counterexample; with 0.566 the run also fails
at C12, but only at the search limits, after a much longer search. f7 keeps the claimed range and the chaining exact, so
that only the recomputation of the forged entry can reject it.

## Stage G: the band [m*, 0.567]

Stage G is a third separate checker, `verify/waist_band_check.py`, with its own certificate folder
`certificates/band/`. It closes the band m* <= m < 0.567 of the family (1, 1, m), m* = (1 + sqrt 65)/16
(about 0.5663911), that Theorem 13(ii) leaves open, and includes m = m* itself. It was made by copying
`verify/waist_family_check.py` and editing the copy; the stage F file is unchanged (md5
dbb11cd7d01b4dfdfcf0eca0dab3832d), so the stage F logs stay valid. The method is that of Section 6.4 of the paper
(Lemmas 11, 14 and 15, Theorem 16) and Appendix C.

### Why stage F cannot reach m*, and what replaces it

For every barrier tau = -log|zeta| + |zeta|^2 P, T(0) = 2 R^2 kappa_2, whatever P. For (1, 1, m), with R^2 = 1,
T(0, m) = -(8m^2 - m - 2)/(m + 2) (Lemma 15(i)), which is 0 at m* and positive below. Stage F asks for T < 0 on every
box, the box containing zeta = 0 included, so it cannot reach m* (Appendix C). But the proof of Lemma 10 never uses T
at zeta = 0, and Lemma 11 (degenerate centre) drops that point: it asks for (a) tau < t0 on the boundary of Q and
(b') T < 0 and tau_u > 0 near every point of {zeta in Q : zeta != 0, tau(zeta) >= t0}, and gives the conclusions of
Lemma 10 with k_g > 0 only (proof in Appendix D).

**The centre test (Lemma 14).** Let B0 = [x0, x1] x [y0, y1] with x0 < 0 < x1, y0 < 0 < y1, and fix m. If
- (c1) T(0, m) <= 0,
- (c2) grad_zeta T(0, m) = 0, and
- (c3) Hess_zeta T(zeta, m) is negative definite for every zeta in B0,

then T(zeta, m) < 0 for every zeta in B0 \ {0}. For (1, 1, m), Lemma 15 gives (c1) for m >= m* and (c2) when P is even
in xi and in eta; stage G checks the hypotheses of Lemma 15 on the data (G1, G2) and (c3) by interval arithmetic (G3).

**How stage G gives (a) and (b').** Fix m in [m*, 0.567]. Stage G certifies, for that m: tau < t0 on a ring of
boxes along the boundary of Q (as in stage F), so (a); (c1) to (c3) and tau_u > 0 on B0; and T < 0, tau_u > 0 on
every leaf of the (II') cover of Q outside B0 that is not discarded (discarded leaves have tau < t0). The leaves whose
mass interval contains m, together with B0, partition Q. Let p != 0 with tau(p) >= t0. The closed pieces that
contain p are B0 or accepted leaves, never discarded ones, and their union is a neighbourhood of p in Q (the
finitely many pieces that miss p are at a positive distance from it); p lies in the interior of Q by (a). On this
neighbourhood minus {0}, T < 0 and tau_u > 0. This is (b'). Lemma 11, the (I) part of stage G (K < 0 outside D),
Theorem B and Proposition 9 then give the result below; this is the proof of Theorem 16(i).

### What it proves

For the masses (1, 1, m) and every m in [m*, 0.567], with tau, t0 and Q of `certificates/band/B1.json` and the
manifest (Q = [-1.6, 1.6] x [-2, 2], B0 = [-0.05, 0.05] x [-0.0625, 0.0625] up to rounding of the grid):
(a) and (b') of Lemma 11, hence (II) for sigma_0 = {tau = t0}, and (I) K < 0 outside D. So the class (12) contains no
closed geodesic of g (Theorem 16(i)). With Theorem 13(ii) (stage F, [0.567, 3]) this gives the statement for every m
in [m*, 3]: for the masses (1, 1, m) with 0 < m <= 3 the class (12) is realised by a closed geodesic if and only if
m < m*, which is Theorem 16(ii) and Theorem A.

The stages:
- **G0, inputs.** As F0: the checker prints its md5 and sha256 and the md5 of the source of every proof function;
  every file of `certificates/band/HEADER.json` must match its full sha256; exactly one manifest and one tau file.
  The manifest gives the masses m1, m2 as decimal strings (they must be exact binary floats), the mass interval
  m3 in [0.56639, 0.567] as decimal strings, kreq, the rectangle, I_split, the claimed range, and B0 as an index range
  of root cells of the 64 x 64 (II') grid (`centre_cells` [31, 33, 31, 33]).
- **G1, (c1), exact.** No floating point. T(0, m) is computed by `centre_T0_exact`, a separate exact rational
  re-implementation of equation (4) at zeta = 0, not by the checker's interval formulas (`coeffs`, `chart_w_V`,
  `T_formula` are not used in G1). It re-derives the pair constants c, a, b0 from m1, m2, m as rational functions of
  m (B^2 written as m_j^2/(M12^2 mu12)) and evaluates equation (4) at zeta = 0 (there r2 = 0, w0 = -1, w1 = 0,
  tau_u = 1, tau_chi = 0 and H_chichi = 0, so T = p_u = -Psi(0)/(2F(0)) with F(0) = c12/(2 a12),
  Psi(0) = 2 V(0) - c12/a12 and V(0) = sum over the pairs 13, 23 of c/(a - b0)), as an exact rational function of m
  over Q, with the masses m1, m2 of the manifest. It is checked against the closed form T(0, m) = -(8m^2 - m - 2)/(m + 2)
  of Lemma 15(i), as the polynomial identity T(0, m) (m + 2) = -(8m^2 - m - 2) over Q; the closed form was re-derived
  independently in the stage G review by sympy from the physical body positions, with the opposite chart orientation.
  G3 also checks that the interval code agrees: `centre_hessian`'s enclosure of T at the point zeta = 0, at both float
  ends of the mass interval, contains the exact value of `centre_T0_exact` there. In the log: numerator
  16m^2 + 16m^3 - 60m^4 - 32m^5 and denominator 16m^2 + 16m^3 + 4m^4 = 4m^2 (m + 2)^2, valid for m > 0.
  q(m) = 8m^2 - m - 2 has q(0) = -2 < 0 and leading coefficient 8 > 0, so it has exactly one positive root, m*, and for
  rational m > 0, T(0, m) <= 0 iff q(m) >= 0 iff m >= m*. The gate requires q(hi) > 0 (the upper end lies above m*),
  and restricts the claim to [max(lo, m*), hi]: here q(0.56639) = -11179/1250000000 < 0 and q(0.567) = 307/62500 > 0,
  so the claim is [m*, 0.567]. The claim field of the manifest must be exactly this range (["m*", "0.567"]); any other
  claim fails G1. It also checks q(0.56639) < 0 < q(0.566392), i.e. 0.56639 < m* < 0.566392.
- **G2, (c2), on the input data.** m1 = m2 as exact rationals; every monomial of P has even xi- and eta-exponents;
  and the checker's enclosures of the pairs 13 and 23 have equal c, a, b0 and opposite b1, bit for bit. Then V
  depends on zeta through r2 and w1 = -2 xi/(1 + r2) only, xi -> -xi exchanges the two pair terms, and both
  reflections xi -> -xi and eta -> -eta are isometries of g that fix tau. T, the Hessian of tau on level tangents
  divided by |zeta|^2, is then even in xi and in eta, and as it is smooth, grad T(0, m) = 0 for every m (Lemma 15(ii)).
- **G3, (c3), interval arithmetic.** Over B0 x [flo, fhi] (the float enclosure of the mass interval), an adaptive
  cover from the 2 x 2 root cells of B0, with mixed space and mass splits as in (II'). A piece is accepted when
  T_xixi.hi < 0, T_etaeta.hi < 0, (T_xixi T_etaeta - T_xieta^2).lo > 0 and tau_u.lo > 0 over the whole piece and its
  mass interval, and its space depth is at least 4 (32 x 32 boxes over B0, for margin). The enclosures come from
  `T_formula` (unchanged from stage F) evaluated on second-order jets (class J2): the derivatives of P up to order 4
  (`poly_derivs`, unchanged), and third-order interval Taylor jets of V (class TJ, function `V_taylor`, the same
  operations as `chart_w_V` at any order). If at the centre of a piece, at its mid mass, the Hessian is certainly not
  negative definite, the search stops with a certified counterexample. The leaves are checked to partition
  B0 x [flo, fhi] by `check_cover`, as in stage F.
  **Re-read pass.** After the search, `reread_centre` takes the joined leaf record and, independently of the
  search's acceptance path, re-builds B0 from the manifest (rectangle and `centre_cells`, not through
  `centre_grids`), re-evaluates `centre_hessian` on every recorded leaf with that leaf's own box and its own whole
  mass interval [M0, M1], and requires: the Hessian test (T_xixi.hi < 0, T_etaeta.hi < 0, det.lo > 0, tau_u.lo > 0) on
  every leaf; the re-evaluated enclosures of T, T_xixi, T_xieta, T_etaeta, det and tau_u equal, bit for bit, to those
  the search recorded when it accepted the leaf (so the search evaluated exactly the box and mass interval it
  recorded); and the leaves tile the re-built B0 x [flo, fhi] exactly (`check_cover`). The first requirement is the
  proof of (c3), from the leaf record alone; the second detects a search that accepted on anything else (the review
  mutants rB2, rF, on which the true leaves pass anyway because the true Hessian has margin).
- **G4, (II') with B0 set aside.** `check_II` of stage F with one change: before round 0, the root cells of B0 are
  recorded as leaves with a new code ("set aside as a root cell of the centre box B0") and taken out of the search.
  The partition check then requires that the discarded, the accepted and the set-aside leaves tile
  rectangle x [flo, fhi] exactly. G4 also checks that the set-aside cells are the cells G3 tested (the G3 root grid is
  a slice of the same `linspace` array). Everything else is stage F: ring, C13 and C23 outside Q, mass-centred T,
  mass splits, certified-counterexample stop. kreq = 0, so the acceptance is T.hi < 0 and tau_u.lo > 0.
- **G5, (I).** `check_I` of stage F, unchanged, over the whole mass interval; B0 plays no role in (I). numpy's
  RuntimeWarning "invalid value encountered in multiply" (inf * 0 in `Iv.__mul__` on boxes where an enclosure is
  unbounded) is silenced in G5 only, with `np.errstate(invalid="ignore")`, and explained in the log: the product is
  NaN, every acceptance comparison with NaN is False (none is a negated comparison: `Q.lo > 0`, `d.hi < 0` in
  `outside_cell`, `tv.lo > t0` and the square test in `inside_D`), so such a box is never accepted, only refined or
  left open. Values and decisions are unchanged (fail-safe).

**The part of the mass interval below m*.** The mass interval of the certificate is [0.56639, 0.567], and
0.56639 < m*. G3, G4 and G5 hold on the whole of it, and nothing had to be split: (II') outside B0 and (I) pass for
m < m* too. But this proves nothing for m in [0.56639, m*): there T(0, m) > 0 (G1 prints
T(0, 0.56639) = 11179/3207987500 exactly), so by continuity T > 0 at points next to C12, (b') fails, and Lemma 11
does not apply. This is as it must be: for m < m* the class (12) is realised (Theorem 7), and by the maximum principle
(Lemma 8) a closed geodesic in D has its outermost point where T >= 0 (not checked here), i.e. in the small disc about
C12 where T > 0 (radius about 3e-3 at m = 0.56639 in floating point). The checker states the restriction three times:
G1 restricts the claim to [m*, 0.567] and rejects any manifest that claims more; the log prints "NO CLAIM for m3 in
[0.56639, m*)"; and the final line names [m* = (1 + sqrt 65)/16, 0.567]. Nothing below m* can be read as emptiness.
The lower end 0.56639 is used only because the float interval must contain m*, an irrational number.

### Running stage G

    python verify/waist_band_check.py certificates/band

It ends with `CHECK G PASS` or `CHECK G FAIL`, exit code 0 or 1. Reference run (2026-12-25,
`logs/band_check_output.txt`): CHECK G PASS on one process (`logs/band_check_time.txt`;
Python 3.11.4, numpy 2.4.6, Windows-10-10.0.26200-SP0), checker md5
dabc553b821cbc48cc7e2e82b369ba30, sha256 abd46bfa1c30540c49c3532a4c481b9b424dbd739a1f8f72553ae46f8a1e01bc, source md5
of the proof functions b114ff01de858b975eaf526fbf6fb321. B1.json (sha256
a9761005535b222b117b5b0336ea29dce2c763b9df2903832f6797b057c5f4d3) is the band barrier tau_band of Table 3, as written
by the fitting run; `tools/make_band_certificates.py` built `certificates/band/` from that run's folder, which is not
part of this package.

| stage | result | margins |
|---|---|---|
| G1 (c1) | T(0, m)(m + 2) = -(8m^2 - m - 2) over Q; q(0.56639) < 0 < q(0.567); claim [m*, 0.567] | exact |
| G2 (c2) | m1 = m2 = 1; 10 monomials, all exponents even; pair enclosures symmetric | exact |
| G3 (c3) | 1,024 pieces (space depth 4, no mass split), partition of B0 x mass interval exact; re-read pass: 1,024 of 1,024 leaves re-proved from the record with their own mass interval, enclosures equal bit for bit to the accepted ones on 1,024 of 1,024, leaves tile the re-built B0 x mass interval; interval T at zeta = 0 contains G1's exact T(0, m) at both mass ends | T_xixi <= -0.6667, T_etaeta <= -0.7546, det >= 0.4928, tau_u >= 1.0000 |
| G4 (II') | 21,480 proved, 4,696 discarded, 4 root cells = B0; 26,180 leaves partition rectangle x mass interval exactly; ring and collisions as in stage F | T <= -9.98e-7, tau_u >= 1.0012 |
| G5 (I) | 300,834 boxes (chart of C13, 219,700 mass splits); C12 and C13 charts partitioned exactly; C23 by symmetry; no RuntimeWarning in the log (silenced and explained) | min Q.lo 5.4e-11 |

The floating-point values at the centre are T_xixi = T_etaeta = 2 c0(m*) = -0.883 (Remark 20, Appendix C); the
interval bounds of G3 are about 75 % of these. The thin (II') value T <= -9.98e-7 is an enclosure on one box at
r = 1.09 near sigma_0, where T varies fast, not a thin true margin; with B1, T <= T(0, m) - 0.44 |zeta|^2 on D in
floating point. The box counts of G4 and G5 equal those of the prototype run of the research, which set the same four
root cells aside.

`logs/band_vs_family_source.txt` (from `python tools/compare_band_with_family.py`) lists, by parsing both files, the
functions of stage G that are byte-identical to stage F (55 definitions, including the whole interval core,
T_formula, the mass derivatives, check_I and the partition code) and the diff of the changed ones: CODE_NAMES (one
code added), ENTRY_KEYS, PROOF_FUNCS, main, and check_II (the eight set-aside lines, two return fields and the code
list of the partition check).

### The containment tests of stage G

    python derive/band_centre_containment.py

The centre code (TJ, V_taylor, J2, centre_hessian) is new. As for the m-derivatives of stage F, a wrong enclosure
would not be seen by the run itself, since the Hessian is negative with margin. The test imports the checker from
its path (`--checker`) and checks:
- **V jets.** The 10 derivatives d^(a+b) V/dxi^a deta^b, a + b <= 3, built in sympy from the mass formulas
  (m1 = m2 = 1 as integers, m3 symbolic) and evaluated at 40 digits, lie in `V_taylor`'s enclosures, at random points
  of random boxes x mass pieces in the mass interval, half in B0 and half anywhere in Q.
- **P derivatives to order 4.** The 15 derivatives of P, in exact rationals, lie in `poly_derivs`' enclosures.
- **T, its Hessian and det.** T, T_xixi, T_xieta, T_etaeta, det = T_xixi T_etaeta - T_xieta^2 and tau_u, by direct
  symbolic differentiation of equation (4) in sympy, lie in `centre_hessian`'s enclosures, at random points of random
  boxes (three quarters in B0), both in the enclosure on the box and in the enclosure on the degenerate box (the
  point itself at the point mass), which is only about 1e-12 wide, so a wrong formula for det (the review mutant rC,
  det = T_xixi T_etaeta + T_xieta^2) shows at every point where T_xieta != 0.
- **Accepted G3 leaves.** The checker's own (c3) search is run; at random points and random masses of random
  accepted leaves (each point in the leaf's box, each mass in the leaf's own mass interval), the sympy values of T,
  T_xixi, T_xieta, T_etaeta, det and tau_u must lie in the enclosure the search recorded for that leaf, i.e. the one
  its acceptance used.
- **The mpmath prototype.** `derive/original/band/centre_iv.py` (a Taylor-jet code over mpmath `iv` intervals,
  100 bits, written from the paper's operator form of equation (4) with E and Theta applied to jets, independently of
  T_formula) is evaluated at the same boxes as the checker: random leaves of the G3 cover and the four root cells of
  B0. The numpy and mpmath box enclosures of T, T_xixi, T_etaeta, T_xieta and tau_u must intersect, and the
  prototype's values at random points and masses of each box must lie inside the numpy box enclosure.

Reference output `derive/band_centre_containment_output.txt` (against the checker of md5
dabc553b821cbc48cc7e2e82b369ba30, seed 20261225): CENTRE CONTAINMENT PASS, 0 of 22,400.

| part | values | outside |
|---|---|---|
| V_taylor, 10 derivatives of order <= 3, 300 boxes x mass pieces, 4 points each | 12,000 | 0 (0 NaN) |
| poly_derivs to order 4, 60 boxes, 4 points each, exact rationals | 3,600 | 0 |
| centre_hessian: T, T_xixi, T_xieta, T_etaeta, det, tau_u vs sympy, 80 boxes, 3 points each, box enclosure | 1,440 | 0 |
| the same 240 points, enclosure on the degenerate box (point and point mass) | 1,440 | 0 |
| accepted G3 leaves: 120 of the 1,024, 2 (point, mass) samples each, 6 quantities, in the recorded enclosure | 1,440 | 0 |
| prototype, box enclosures (124 boxes x 5 quantities): disjoint | 620 | 0 |
| prototype, point values in the numpy box enclosure (372 samples x 5) | 1,860 | 0 |

The median width of the numpy enclosure is 1.00 to 1.06 times that of the mpmath one on the same box, so the two
codes, written independently (T_formula with chain-rule jets, against the operator form with E and Theta applied to
Taylor jets), agree to the width of their enclosures.

### What stage G trusts, beyond stages A to F

1. The interval core, T_formula, poly_derivs, the m-derivatives, check_I and the partition code of stage F, byte for
   byte (items 1 to 3 and 5 of "What is trusted", and items 1 to 5 of stage F).
2. **The jet arithmetic of the centre test**: J2 (the product and quotient rules to second order, and sq) and TJ
   (Cauchy products and the reciprocal recursion of truncated Taylor series), evaluated on intervals. Evaluated on a
   box, these operations enclose the derivatives over the whole box, because each one is an interval extension of the
   exact formula for the derivatives of a product or quotient. Checked by the containment tests above and by the
   mutations g1 and g2, which the Hessian test rejects with the predicted signs.
3. **The mathematics on paper**: Lemma 11, Lemmas 14 and 15 (proofs in Appendix D), the reflection argument of (c2),
   and the reduction of equation (4) at zeta = 0 to T = -Psi(0)/(2F(0)), which `centre_T0_exact` implements in exact
   rationals (separately from the interval code) and G1 checks against the closed form -(8m^2 - m - 2)/(m + 2); G3
   checks that the interval T at zeta = 0 contains the exact value.
4. **The search of G3 is not trusted**: the re-read pass re-proves (c3) on the recorded leaves and checks that they
   tile B0 x mass interval; what is trusted is `centre_hessian` (item 2), `hessian_ok`, `check_cover` and
   `reread_centre`.
5. **The binding of the claim**: the claimed range is printed on the last line, [m*, 0.567], and the manifest cannot
   claim anything else.

### Mutation tests of stage G

    sh tools/run_band_mutations.sh           # writes logs/mutations/band/g*.log, r*.log, r*.contain.log

The mutated certificates and checkers are shipped in `logs/mutations/band/`, and `run_band_mutations.sh` runs them as
they are. `tools/make_band_mutations.py` made them, partly from files of the research folders that are not part of
this package; outside the research tree it deletes the g1 folder before failing, so do not run it, nor
`tools/run_band_suite.sh`, which calls it. Without it the suite's other steps are the commands of the summary table:
the reference run, `python tools/compare_band_with_family.py > logs/band_vs_family_source.txt`, the containment test
and `run_band_mutations.sh`.

Each certificate mutation is a copy of `certificates/band/` with one change; the header is re-hashed except in g6.
g5a to g5c and the review mutants rA to rF are copies of the checker with one line changed (made from the checker of
md5 dabc553b821cbc48cc7e2e82b369ba30), run on the genuine certificates. The changes are in
`logs/mutations/band/NOTES.json`, the first line of each log states it, and `summary.txt` has the final lines. All
eleven g mutations are rejected with exit code 1 and CHECK G FAIL:

| mutation | change | rejected by | reason in the log |
|---|---|---|---|
| g1_p20_plus_0.3 | B1 with p20 + 0.3 | G3 (c3) | certified counterexample at the centre of a root cell, (-0.025, -0.031), mass 0.566695: T_etaeta = +0.3211, det = -0.671 (Remark 20 predicts T_etaeta(0) = 2(c0 - c2 + 4b) = +0.32) |
| g2_A057 | the stage F barrier A057 (tau_1) in place of B1 | G3 (c3) | certified counterexample at (-0.0375, 0.0156), mass 0.566695: T_etaeta = +0.0165, det = -0.027 (Remark 20: its p20 - p02 = -0.224 is at the edge of the window at m*) |
| g3_upper_below_mstar | mass interval [0.5663, 0.56639], upper end below m* | G1 (c1) | q(0.56639) < 0: T(0, m) > 0 on the whole interval, no centre statement possible |
| g3b_claim_below_mstar | genuine entry, manifest claims [0.56639, 0.567] (emptiness below m*) | G1 (claim) | claim ['0.56639', '0.567'] is not the range the gate allows, ['m*', '0.567'] |
| g4_odd_xi_term | B1 plus 0.001 xi^3 | G2 (c2) | every xi-exponent even: False, odd monomials [[3, 0]] |
| g4b_odd_eta_term | B1 plus 0.001 xi^2 eta | G2 (c2) | every eta-exponent even: False, odd monomials [[2, 1]] |
| g4c_unequal_masses | (m1, m2) = (1, 0.5) | G1 and G2 | G1: the exact identity T(0, m)(m + 2) = -(8m^2 - m - 2) is false for these masses; G2: m1 = m2 False, pair enclosures not symmetric |
| g5a_centre_leaves_dropped | checker: B0 taken out of the (II') search but not recorded as leaves | G4, partition check | 4 gaps at the root cells (31, 31), (31, 32), (32, 31), ...; volume ratio 0.99902 |
| g5b_centre_leaf_dropped | checker: G3 drops one proved piece per round | G3, partition check | 1 gap, (space depth, i, j) = (4, 0, 0); volume ratio 0.99902; the Hessian test itself passed on all 1,024 pieces |
| g5c_set_aside_larger | checker: G4 sets aside 8 root cells, G3 tests the 4 of B0 | G4 | the set-aside cells differ from the B0 of G3 (the partition of (II') alone is fine) |
| g6_hash_corrupted | B1.json: last digit of the eta^2 coefficient changed, header not re-hashed | G0 | sha256 of B1.json differs from the header |

The six mutants of the stage G review, re-made as logged mutations. Each is run by the checker on the genuine
certificates and then by the containment test with `--checker` set to the mutant (`logs/mutations/band/r*.log`,
`r*.contain.log`). None of them makes the checker accept a false claim (the true Hessian has margin), so a mutant
that only changes how the true claim is computed has to be caught by a consistency check or by the containment test.

| mutant | change | checker | containment test | rejected by |
|---|---|---|---|---|
| rA_third_order_factor | TJ.deriv halves every third-order derivative | PASS (exit 0) | FAIL, 3,690 of 22,400 (V jets 2,700, centre_hessian box 30, point 960) | containment test |
| rB1_B0_larger_in_G3 | centre_grids returns the 4 x 4 root cells around B0 for G3 | FAIL G3 re-read: the leaves do not tile the B0 re-built from the manifest (3,072 leaves outside it, volume ratio 4) | PASS (it builds B0 from the manifest itself) | checker, G3 re-read |
| rB2_B0_shrunk_in_G3_eval | check_centre evaluates on the boxes scaled by 0.5, records the true leaves | FAIL G3 re-read: enclosures differ from the accepted ones on 1,024 of 1,024 leaves | FAIL, 241 of 22,400 (all in the accepted-leaf pass) | checker, G3 re-read; also the containment test |
| rC_det_sign | det = T_xixi T_etaeta + T_xieta^2 | PASS (exit 0) | FAIL, 255 of 22,400 (det: box 15, point 240) | containment test |
| rD_J2_sq_xx | J2.sq: (f^2)_xx = 2 f_x^2 + f f_xx | PASS (exit 0) | FAIL, 525 of 22,400 (centre_hessian box 45, point 480) | containment test |
| rF_G3_midpoint_mass_only | check_centre's acceptance uses the coefficients at the mid mass | FAIL G3 re-read: enclosures differ from the accepted ones on 1,024 of 1,024 leaves | PASS | checker, G3 re-read |

In all, the 17 mutations of stage G (g1 to g6 with their variants, 11 runs, and the six review mutants) are rejected:
the 11 g mutations and rB1, rB2, rF by the checker (rB2 also by the containment test), rA, rC and rD by the containment
test only, against the checker of md5 dabc553b821cbc48cc7e2e82b369ba30.

On the genuine certificates the re-read pass re-proves the Hessian test on all 1,024 true leaves even under rB2 and
rF (the true Hessian is negative definite with margin), so what rejects them is the bit-for-bit comparison with the
enclosures the search accepted: the search did not evaluate what it recorded. The proof of (c3) itself does not
depend on the search, since the re-read pass re-establishes it from the leaf record.

g1 and g2 show that (c3) is not vacuous: the two barriers fail exactly in the eta direction predicted by the
expansion of Remark 20. g5b shows the same as f1 of stage F: a search that "passes" every test can still leave a
hole, which only the partition check sees.

### What stage G does not cover

- Unequal masses on the waist boundary (Section 6.5 of the paper). For m1 != m2, V has a term linear in zeta at C12,
  so grad T(0) != 0 for a P even in xi, and (c2) cannot come from symmetry. On the threshold curve T(0) = 0, so any
  grad T(0) != 0 makes T > 0 on part of every neighbourhood of 0, and the centre test fails.
- The standing hypothesis of Section 6 (kappa_2 < 0 at all three ends) fails at m = m* at the end 12. Lemma 11,
  Theorem B and Proposition 9 do not use it at the end 12, which lies inside D, and (I) is certified outside D; the
  paper says so at the start of Section 6 and in the proof of Theorem 16(i), which also gives the length statement
  at m = m* (the argument of Theorem 7 uses only L* < c12).

## Arb cross-check

The three checkers rest on one home-made interval class: IEEE double precision widened by one ulp, an interval
logarithm, and second- and third-order jets. `arb/` re-implements the accepted quantities in Arb ball arithmetic
(python-flint 0.9.0, 106 bits) and checks the same acceptance inequalities on boxes that the checkers accepted
(Appendix A.5 of the paper). `arb/ARB-CROSSCHECK.md` gives the method, the per-stage results and the limits in full.

    pip install python-flint==0.9.0 numpy==2.4.6
    python -u arb/sample_boxes.py GEBCF big 400 200 > arb/sample_boxes_output.txt
    python -u arb/arb_crosscheck.py SBCEFGX > arb/arb_crosscheck_output.txt

- `sample_boxes.py` imports the numpy checkers only to list boxes they accept, with their enclosures: the covers in
  `run/` for stage B, re-runs of the checkers' own search loops for stages C, E, F (16 of the 43 entries, on mass
  sub-intervals) and G. It is seeded, so the samples (`samples_B.npz` to `samples_G.npz`) are reproducible.
- `arb_crosscheck.py` imports only `flint`, `numpy` (to read the samples) and the standard library, and no checker
  code. It derives the r_ij^2 from the Jacobi vectors and the Hopf map, computes every derivative with a generic
  truncated Taylor-series type over Arb, writes T from equation (4) with the operators E and Theta applied to series,
  W for (I) from a second-order series of F, N of Theorem B from its closed form, and the Hessian of the centre test
  from a second-order series of T. Self-tests at random points compare equation (4) with the conformal Hessian, K with
  -|zeta|^2 W/(4F^3), N with its definition and T(0, m) with Lemma 15(i), to 1e-27 or better.
- Result (final run, 2026-12-25, `arb/arb_run_time.txt`): ARB CROSSCHECK PASS, 120,639 sampled
  accepted boxes in 71 groups across stages B to G, Arb confirms all 120,639 (bisecting a box where the ball over the
  whole box does not decide), the numpy enclosure and the Arb ball overlap on every box where both are finite, and 10
  of 10 negative controls (corrupted barriers and the boxes of failing mutations) are rejected; the run is on one process.
  Script sha256 f13aacbd9b3527ab58d345404ead5462239dd2a3b5cbb7a898ac9731e22aabe7.

It is a sampled re-check and does not replace the full covers; the partition checks and the exact-rational facts do
not use the interval class and are not redone.

The package was assembled with Claude Code (Anthropic), running Claude Opus 5.5. The barriers, the stutter check and
the checkers it unifies come from the research runs. The author's role and the use of AI tools are stated in the
paper.
