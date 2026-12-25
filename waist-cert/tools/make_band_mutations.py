import json
import os
import shutil
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_band_certificates as mbc

ROOT = mbc.ROOT
OUT = os.path.join(ROOT, "logs", "mutations", "band")
CERT = os.path.join(OUT, "certificates")
CHECKER = os.path.join(ROOT, "verify", "waist_band_check.py")
B1 = os.path.join(ROOT, "certificates", "band", "B1.json")
NOTES = {}


def manifest(**kw):
    m = json.loads(json.dumps(mbc.MANIFEST))
    for k, v in kw.items():
        if k in m:
            m[k] = v
        else:
            m["entry"][k] = v
    return m


def cert(name, note, tau_src=None, tau_name="B1.json", tau_obj=None, **kw):
    out = os.path.join(CERT, name)
    if os.path.exists(out):
        shutil.rmtree(out)
    os.makedirs(out)
    src = tau_src or B1
    if tau_obj is not None:
        src = os.path.join(out, "_tau_tmp.json")
        with open(src, "w", encoding="utf-8", newline="\n") as f:
            json.dump(tau_obj, f, indent=1)
    mbc.write(out, src, manifest(tau=tau_name, **kw), os.path.relpath(tau_src or B1, ROOT))
    if tau_obj is not None:
        os.remove(src)
    NOTES[name] = note
    return out


def checker(name, note, func, old, new):
    src = open(CHECKER, encoding="utf-8").read()
    start = src.index(f"\n{func}" if func.startswith("class ") else f"\ndef {func}(")
    end = min(i for i in (src.find("\ndef ", start + 1), src.find("\nclass ", start + 1)) if i > 0)
    body = src[start:end]
    if body.count(old) != 1:
        raise SystemExit(f"{name}: the target line occurs {body.count(old)} times in {func}")
    out = os.path.join(OUT, f"checker_{name}", "verify")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "waist_band_check.py"), "w", encoding="utf-8", newline="\n") as f:
        f.write(src[:start] + body.replace(old, new) + src[end:])
    NOTES[name] = note


def main():
    os.makedirs(CERT, exist_ok=True)
    tau = json.load(open(B1, encoding="utf-8"))
    cert("g1_p20_plus_0.3", "B1 with the coefficient of xi^2 increased by 0.3 (waist-band/B1_mut.json), header "
         "re-hashed; must fail (c3)", tau_src=os.path.join(mbc.SRC, "B1_mut.json"))
    cert("g2_A057", "the old barrier A057 (certified on [0.567, 0.6]) in place of B1, same entry, header re-hashed; "
         "must fail (c3)", tau_src=os.path.join(mbc.SRC, "A057.json"), tau_name="A057.json")
    cert("g3_upper_below_mstar", "mass interval [0.5663, 0.56639], whose upper end is below m*; must fail the (c1) "
         "gate", m=["0.5663", "0.56639"], claim=["m*", "0.56639"])
    cert("g3b_claim_below_mstar", "genuine entry, but the manifest claims [0.56639, 0.567], i.e. emptiness below m*; "
         "must fail the (c1) gate's claim check", claim=["0.56639", "0.567"])
    odd = json.loads(json.dumps(tau))
    odd["monomials"].append([3, 0])
    odd["coef"].append(1e-3)
    cert("g4_odd_xi_term", "B1 plus 0.001 xi^3 (odd in xi), header re-hashed; must fail (c2)", tau_obj=odd)
    odd = json.loads(json.dumps(tau))
    odd["monomials"].append([2, 1])
    odd["coef"].append(1e-3)
    cert("g4b_odd_eta_term", "B1 plus 0.001 xi^2 eta (odd in eta), header re-hashed; must fail (c2)", tau_obj=odd)
    cert("g4c_unequal_masses", "masses (m1, m2) = (1, 0.5) in the manifest, header re-hashed; must fail (c2) (and "
         "the exact identity of (c1), which is specific to m1 = m2 = 1)", m12=["1", "0.5"])
    out = cert("g6_hash_corrupted", "B1.json: coefficient of eta^2 changed in the last digit after hashing, header "
               "not re-hashed; must fail G0")
    raw = open(os.path.join(out, "B1.json"), encoding="utf-8").read()
    old = "-0.561741129318629"
    if raw.count(old) != 1:
        raise SystemExit("g6: coefficient not found")
    with open(os.path.join(out, "B1.json"), "w", encoding="utf-8", newline="\n") as f:
        f.write(raw.replace(old, "-0.561741129318628"))
    checker("g5a_centre_leaves_dropped", "checker: check_II takes the B0 root cells out of the search but does not "
            "record them as leaves (a gap of 4 root cells in the (II') cover); must fail the partition check",
            "check_II", "        leaves.append(take(cen, CODE_CENTRE, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))\n",
            "")
    checker("g5b_centre_leaf_dropped", "checker: check_centre drops the first proved piece of every round from its "
            "leaf list (a gap in the cover of B0 x mass interval); must fail the partition check", "check_centre",
            "        leaves.append(take(good, CODE_PROVED, SL, I0, J0, ML, KK, X0, X1, Y0, Y1, M0, M1))",
            "        leaves.append(take(good & (np.arange(good.size) != int(np.argmax(good))), CODE_PROVED, SL, I0, J0, "
            "ML, KK, X0, X1, Y0, Y1, M0, M1))")
    checker("g5c_set_aside_larger", "checker: G4 sets aside the root cells i in [30, 34), j in [31, 33) (8 cells) "
            "while G3 tested B0 = i in [31, 33), j in [31, 33); the extra cells are then checked by nothing; must "
            "fail G4", "stage_G4", 'centre=inp["centre"], **SEARCH_II)', 'centre=(30, 34, 31, 33), **SEARCH_II)')
    checker("rA_third_order_factor", "review mutant A: TJ.deriv halves every third-order derivative (the V jets of "
            "order 3); the true Hessian keeps its margin, so the checker passes; must fail the containment test",
            "class TJ", "        return self.c[(a, b)] * float(math.factorial(a) * math.factorial(b))",
            "        return self.c[(a, b)] * float(math.factorial(a) * math.factorial(b) * (0.5 if a + b == 3 else 1))")
    checker("rB1_B0_larger_in_G3", "review mutant B1: centre_grids returns the 4 x 4 root cells around B0 for G3, "
            "G4 still sets aside the 2 x 2 cells of B0; must fail (the G3 re-read cover against the B0 re-built from "
            "the manifest, else G4)", "centre_grids", "    return gx[i0:i1 + 1], gy[j0:j1 + 1]",
            "    return gx[i0 - 1:i1 + 2], gy[j0 - 1:j1 + 2]")
    checker("rB2_B0_shrunk_in_G3_eval", "review mutant B2: check_centre evaluates the Hessian on the boxes scaled by "
            "0.5 (a shrunken B0) but records the true leaves; must fail the G3 re-read pass",
            "check_centre", "        H = centre_hessian(co, frames(co), tau, X0, X1, Y0, Y1)\n        good",
            "        H = centre_hessian(co, frames(co), tau, 0.5 * X0, 0.5 * X1, 0.5 * Y0, 0.5 * Y1)\n        good")
    checker("rC_det_sign", "review mutant C: det = T_xixi T_etaeta + T_xieta^2 in centre_hessian; the true det keeps "
            "its margin, so the checker passes; must fail the containment test (det is now a tested quantity)",
            "centre_hessian", "    det = T.xx * T.yy - T.xy.sq()", "    det = T.xx * T.yy + T.xy.sq()")
    checker("rD_J2_sq_xx", "review mutant D: J2.sq computes (f^2)_xx as 2 f_x^2 + f f_xx (factor 2 dropped on "
            "f f_xx); the checker passes; must fail the containment test", "class J2",
            "                  2.0 * (self.x.sq() + self.v * self.xx), 2.0 * (self.x * self.y + self.v * self.xy),",
            "                  2.0 * self.x.sq() + self.v * self.xx, 2.0 * (self.x * self.y + self.v * self.xy),")
    checker("rF_G3_midpoint_mass_only", "review mutant F: check_centre's acceptance evaluates the coefficients at the "
            "mid mass of each piece instead of its mass interval; must fail the G3 re-read pass", "check_centre",
            "        co = coeffs((m[0], m[1], (M0, M1)))\n        H = centre_hessian",
            "        co = coeffs((m[0], m[1], (0.5 * (M0 + M1), 0.5 * (M0 + M1))))\n        H = centre_hessian")
    with open(os.path.join(OUT, "NOTES.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(NOTES, f, indent=1)
        f.write("\n")
    for k, v in NOTES.items():
        print(k, ":", v)


if __name__ == "__main__":
    main()
