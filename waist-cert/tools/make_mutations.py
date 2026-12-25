import hashlib
import json
import os
import shutil
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CERT = os.path.join(ROOT, "certificates")
OUT = os.path.join(ROOT, "logs", "mutations", "certificates")
RUN = os.path.join(ROOT, "run")
MUTRUN = os.path.join(ROOT, "logs", "mutations", "run_m8")
CHECKER_M10 = os.path.join(ROOT, "logs", "mutations", "checker_m10", "verify")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def fresh(name):
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    for f in os.listdir(CERT):
        shutil.copyfile(os.path.join(CERT, f), os.path.join(d, f))
    return d


def rd(d, f):
    return json.load(open(os.path.join(d, f), encoding="utf-8"))


def wr(d, f, obj):
    json.dump(obj, open(os.path.join(d, f), "w", encoding="utf-8", newline="\n"), indent=1)


def rehash(d):
    h = rd(d, "HEADER.json")
    for e in h["files"]:
        e["sha256"] = sha(os.path.join(d, e["file"]))
    wr(d, "HEADER.json", h)


def main(spec):
    S = json.load(open(spec, encoding="utf-8"))
    notes = {}

    d = fresh("m1_coef_perturbed")
    f = f"barrier_{S['m1']['triple']}.json"
    c = rd(d, f)
    i = S["m1"]["index"]
    old = c["coef"][i]
    c["coef"][i] = old + S["m1"]["delta"]
    wr(d, f, c)
    rehash(d)
    notes["m1"] = f"{f}: coefficient {i} (monomial {c['monomials'][i]}) {old!r} -> {c['coef'][i]!r}; header re-hashed"

    d = fresh("m2_t0_raised")
    f = f"barrier_{S['m2']['triple']}.json"
    c = rd(d, f)
    old = c["t0"]
    c["t0"] = old + S["m2"]["delta"]
    wr(d, f, c)
    rehash(d)
    notes["m2"] = f"{f}: t0 {old!r} -> {c['t0']!r} (sigma_0 moves inwards into the K >= 0 region); header re-hashed"

    d = fresh("m3_Q_shrunk")
    f = f"barrier_{S['m3']['triple']}.json"
    c = rd(d, f)
    old = c["Q"]
    c["Q"] = S["m3"]["Q"]
    wr(d, f, c)
    rehash(d)
    notes["m3"] = f"{f}: Q {old} -> {c['Q']}; header re-hashed"

    d = fresh("m4_mass_changed")
    f = f"barrier_{S['m4']['triple']}.json"
    c = rd(d, f)
    old = list(c["masses"])
    c["masses"] = S["m4"]["masses"]
    wr(d, f, c)
    rehash(d)
    notes["m4"] = f"{f}: masses {old} -> {c['masses']}; header re-hashed"

    d = fresh("m5_wrong_hash")
    h = rd(d, "HEADER.json")
    e = [e for e in h["files"] if e["file"] == S["m5"]["file"]][0]
    old = e["sha256"]
    e["sha256"] = ("0" if old[0] != "0" else "1") + old[1:]
    wr(d, "HEADER.json", h)
    notes["m5"] = f"HEADER.json: sha256 of {S['m5']['file']} {old} -> {e['sha256']} (certificate unchanged)"

    d = fresh("m6_pole_term_removed")
    f = "barrier_1_0.2_0.19.json"
    c = rd(d, f)
    pc = c["pieces"][0]
    i = [k for k, mm in enumerate(pc["monomials"]) if mm == S["m6"]["monomial"]][0]
    mm, cf = pc["monomials"].pop(i), pc["coef"].pop(i)
    wr(d, f, c)
    rehash(d)
    notes["m6"] = f"{f}: pole term xi^{mm[0]} eta^{mm[1]} s^{mm[2]} (coefficient {cf!r}) removed; header re-hashed"

    d = fresh("m7_stutter_beyond_endpoint")
    f = "stutter_1_1_2.json"
    c = rd(d, f)
    c["arcs"][0] = {"name": "arc 1 replaced: circles through C12 and a point t = 0.15 beyond C13 (towards C23)",
                    "points": ["C12", {"beyond": "C13", "toward": "C23", "tan": 0.15}], "avoid": "C23"}
    wr(d, f, c)
    rehash(d)
    notes["m7"] = f"{f}: arc 1 replaced by the circles through C12 and the equator point at tan 0.15 beyond C13; header re-hashed"

    d = fresh("m7b_stutter_long_side")
    f = "stutter_1_1_2.json"
    c = rd(d, f)
    c["arcs"][0] = {"name": "arc 1 replaced: circles C12-C13 measured from the long side (the arc through C23)",
                    "points": ["C12", "C13"], "contains": "C23"}
    wr(d, f, c)
    rehash(d)
    notes["m7b"] = f"{f}: arc 1 replaced by the circles C12-C13 measured from the long way round; header re-hashed"

    d = fresh("m9_collision_in_Q")
    f = f"barrier_{S['m9']['triple']}.json"
    c = rd(d, f)
    old = c["Q"]
    c["Q"] = S["m9"]["Q"]
    wr(d, f, c)
    rehash(d)
    notes["m9"] = f"{f}: Q {old} -> {c['Q']}; header re-hashed"

    os.makedirs(MUTRUN, exist_ok=True)
    tag = S["m8"]["triple"]
    z = dict(np.load(os.path.join(RUN, f"cover_{tag}.npz")))
    k = int(np.where(z["code"] == 1)[0][S["m8"]["proved_index"]])
    n0 = int(z["n0"])
    Q = z["Q"]
    dd, ii, jj = int(z["d"][k]), int(z["i"][k]), int(z["j"][k])
    hx, hy = (Q[1] - Q[0]) / (n0 << dd), (Q[3] - Q[2]) / (n0 << dd)
    for key in ("d", "i", "j", "code"):
        z[key] = np.delete(z[key], k)
    np.savez_compressed(os.path.join(MUTRUN, f"cover_{tag}.npz"), **z)
    notes["m8"] = (f"run dir logs/mutations/run_m8: cover_{tag}.npz of the reference run with leaf {k} removed "
                   f"(a proved box, depth {dd}, [{Q[0] + ii * hx:.6f}, {Q[0] + (ii + 1) * hx:.6f}] x "
                   f"[{Q[2] + jj * hy:.6f}, {Q[2] + (jj + 1) * hy:.6f}]); certificates unchanged")
    src = open(os.path.join(ROOT, "verify", "waist_check.py"), encoding="utf-8").read()
    anchor = "        X0, X1, Y0, Y1, I0, J0 = root_grid(exact_grid(-Lk, Lk, n0), exact_grid(-Lk, Lk, n0))\n"
    assert src.count(anchor) == 1
    ri, rj = S["m10"]["root"]
    drop = (f"        keep = ~((I0 == {ri}) & (J0 == {rj}))\n"
            "        X0, X1, Y0, Y1, I0, J0 = X0[keep], X1[keep], Y0[keep], Y1[keep], I0[keep], J0[keep]\n")
    os.makedirs(CHECKER_M10, exist_ok=True)
    open(os.path.join(CHECKER_M10, "waist_check.py"), "w", encoding="utf-8").write(src.replace(anchor, anchor + drop))
    notes["m10"] = (f"checker copy logs/mutations/checker_m10/verify/waist_check.py: in stage C (check_I) the root box "
                    f"(i, j) = ({ri}, {rj}) of the 64 x 64 grid of each chart square is dropped before the search, "
                    f"so it is never examined; certificates unchanged")
    json.dump(notes, open(os.path.join(OUT, "NOTES.json"), "w", encoding="utf-8"), indent=1)
    for kk, v in notes.items():
        print(kk, v)


if __name__ == "__main__":
    main(sys.argv[1])
