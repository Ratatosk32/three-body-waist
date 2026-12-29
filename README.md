# Waists at binary collisions and a mass threshold for two-letter orbits of the strong-force three-body problem

Oleksii Stavriianov (ORCID [0009-0002-8504-3626](https://orcid.org/0009-0002-8504-3626))

The paper is in [`paper/main.pdf`](paper/main.pdf) (source `paper/main.tex`). Code, certificates and logs are archived
on Zenodo under the concept DOI [10.5281/zenodo.24115325](https://doi.org/10.5281/zenodo.24115325), which resolves to
the latest version.

Preprint: [arXiv:2612.42198](https://arxiv.org/abs/2612.42198) [math.DS].

Since version 1.1.2 every file under `waist-cert/` is stored byte-exact (`.gitattributes`: `waist-cert/** -text`), with
the bytes its recorded hashes were computed on, so the hashes in the paper, the READMEs, the headers and the logs
match on every clone and platform (versions 1.1 and 1.1.1 had line-ending mismatches in some of them). No
certificate, hash, checker or result changed since version 1.1.

## Results

For the planar three-body problem with the strong-force potential U = sum m_i m_j / r_ij^2, the solutions with zero
energy, zero angular momentum and constant moment of inertia are the geodesics of Montgomery's Jacobi-Maupertuis metric
g on the shape sphere minus the three binary collisions. A two-letter syzygy class (ij), the loops around a single
binary collision C_ij, is realised if it contains a closed geodesic of g.

- **Theorem C (waist implies existence).** Near C_ij the curvature is K = kappa_2 rho^2 + O(rho^3), with kappa_2 in
  closed form; kappa_2 > 0 exactly when m_k^2 (m_i + m_j)^3 < m_i^2 m_j^2 M. Then the end has a waist (the loops close
  to the collision are shorter than its asymptotic cylinder), and the class (ij) contains a closed geodesic of least
  length: a collision-free solution, periodic up to rotation, with syzygy sequence exactly ...ijij... At most one end,
  that of the two heaviest bodies, can have a waist. Proved by hand.
- **Theorem B (no stutters, all masses).** For every choice of masses, the circles of the shape sphere through two
  collisions have g-geodesic curvature of a strict sign in each open hemisphere, so no geodesic other than the
  collinear ones has a repeated syzygy letter. Proved by hand, by a maximum principle.
- **Theorem A (the threshold).** For masses (1, 1, m) with 0 < m <= 3, the class (12) is realised if and only if
  m < m* = (1 + sqrt 65)/16 (about 0.56639); for m >= m* every loop in the class is longer than the cuff 2 pi, which
  is the infimum of their lengths and is not attained. The "if" part is Theorem C. The "only if" part is
  computer-assisted: Theorem 13(ii) on [0.567, 3] (43 mass intervals, six barriers, the mass as an interval parameter)
  and Theorem 16(i) on the band [m*, 0.567], m* included (a second-order test at the collision).

The same method excludes the class (12) at five mass triples, two of them with m_1 != m_2 (Theorem 12,
computer-assisted). The computer-assisted parts are finitely many strict inequalities on explicit functions over
compact sets, verified in outward-rounded interval arithmetic by three checkers that read the certificates as
untrusted data and share no code with the programs that found them; a sample of 120,639 accepted boxes, the hardest
among them, was re-checked in Arb with no failure. The computed orbits, their hyperbolicity and the map of the mass
triangle (Section 7) are numerical and are labelled as such in the paper. Whether the absence of a waist excludes the
two-letter orbits for all masses remains open.

Since v1.0: the converse (no waist, no orbit), which v1.0 reduced to three conditions and checked numerically in
part, is now proved for (1, 1, m), m* <= m <= 3, and at five triples, with certificates and checkers; the no-stutter
condition is now Theorem B, for all masses.

## Repository

- `paper/`: the paper (LaTeX source, PDF, and the data of its figures in `paper/fig/`). It builds with any LaTeX
  distribution with pgfplots (for example `tectonic -X compile main.tex` in `paper/`).
- `waist-cert/`: the computer-assisted proofs (Appendix A of the paper). Stages A to E (`verify/waist_check.py`,
  Theorem 12), stage F (`verify/waist_family_check.py`, Theorem 13(ii)), stage G (`verify/waist_band_check.py`,
  Theorem 16(i)), their certificates, reference logs, sympy derivations, containment tests and mutation tests, and the
  Arb cross-check (`arb/`). See [`waist-cert/README.md`](waist-cert/README.md) for what each stage proves, how long it
  runs and what it trusts.
- `verify/`: the numerical checkers of the v1.0 supplement (Appendix A.7): the nine orbits, the reversible search, the
  threshold criterion, the birth law, the stability data, and the earlier numerical forms of the converse, which agree
  with Theorem 12 and are not used in any proof. See [`verify/README.md`](verify/README.md).
- `tools/` and `words/tools/`: the research code behind the numerical part, as it was used (the reversible orbit
  search, the curve-shortening flow, the chain and Fermi-normal checks of the research stage, the map of the mass
  triangle, the birth-law constants, the stability and figure scripts). These scripts write into `words/out/`.
  `tools/words_alpha.py` is included for helper functions used by `tools/words_waist.py`; its own command-line entry
  needs a data file that is not part of this release. `tools/sync_waist_cert.sh` is the release script that copies
  `waist-cert/` from the working folder.

## Commands

The computer-assisted proofs, from `waist-cert/` (Python 3.11, numpy 2.4.6; sympy 1.14.0 and mpmath 1.3.0 for the
tests; python-flint 0.9.0 for Arb). Each ends with a PASS or FAIL line and exit code 0 or 1.

    cd waist-cert
    pip install numpy==2.4.6 sympy==1.14.0 mpmath==1.3.0
    python verify/waist_check.py certificates run             # Theorem 12, stages A-E
    python verify/waist_band_check.py certificates/band       # Theorem 16(i), stage G
    python derive/band_centre_containment.py                  # stage G containment test
    python verify/waist_family_check.py certificates/family   # Theorem 13(ii), stage F, several hours on one process, memory-hungry
    python -u -B tools/family_stitch.py certificates/family --logs --jobs 2 --run-dir rerun
                                                              # the same on 2 processes, with the derivative test
    python -u -B tools/family_stitch.py certificates/family   # stage F verdict from the shipped checker logs
    pip install python-flint==0.9.0
    python -u arb/sample_boxes.py GEBCF big 400 200 > arb/sample_boxes_output.txt
    python -u arb/arb_crosscheck.py SBCEFGX                   # Arb cross-check

The numerical checkers, from the repository root:

    pip install numpy scipy sympy mpmath
    python verify/verify_threshold.py
    python verify/verify_orbits.py

## Author's role and use of AI tools

The work was done with Claude Code (Anthropic), a coding agent running the models Claude Opus 5.5 and Claude Fable
5.2; the paper's section "Author's role and use of AI tools" gives the details. The problem was proposed by the agent;
the choice to pursue it and the setting were the author's. The proofs were developed jointly: the author supplied the
rough concepts, the agent worked them out as detailed proofs and drafted the text, and the author reviewed the
statements and the proofs. The code was generated by the agent under the author's direction; the checkers share no
code with the programs that fitted the barriers, and the Arb cross-check imports no checker code. No human specialist
has yet read the complete proof; before posting, the paper was reviewed by separate sessions of the agent acting as
adversarial referees. The mathematical part is written to be checked with no reference to these tools, and the
computer-assisted part is reproducible from the certificates and checkers supplied. No AI tool is an author; the
author is responsible for the whole content.

## Licence

Code and data (`waist-cert/`, `verify/`, `tools/`, `words/`): MIT, see [`LICENSE`](LICENSE). Paper text and figures
(`paper/`): CC BY 4.0, see [`LICENSE-CC-BY-4.0.md`](LICENSE-CC-BY-4.0.md).

## Citation

See [`CITATION.cff`](CITATION.cff); the Zenodo record of each release carries its DOI.
