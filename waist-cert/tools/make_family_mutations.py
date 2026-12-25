import hashlib
import json
import os
import shutil
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
NATURE = os.path.dirname(ROOT)
SRC = os.path.join(ROOT, "certificates", "family")
CHECKER = os.path.join(ROOT, "verify", "waist_family_check.py")
OUT = os.path.join(ROOT, "logs", "mutations", "family")

CHECKER_MUTANTS = {
    "f1_mass_split_gap": ("the upper child of every mass split starts at c + (a1 - c)/4 instead of c, so (c, c + (a1 - c)/4) "
                          "is never examined",
                          "np.concatenate([P0, P0, P0, P0, c0, cm]), np.concatenate([P1, P1, P1, P1, cm, c1]),",
                          "np.concatenate([P0, P0, P0, P0, c0, cm + 0.25 * (c1 - cm)]), np.concatenate([P1, P1, P1, P1, cm, c1]),"),
    "f2_dm3_wrong_sign": ("coeffs_dm3: d(A^2)/dm3 with the wrong sign",
                          "dA2 = -(dmu3 * mu3.sq().recip())",
                          "dA2 = (dmu3 * mu3.sq().recip())"),
    "f3_dV_term_dropped": ("Vm_jet: the term dc/D of dV/dm3 = dc/D - c dD/D^2 dropped",
                           "t = inv * dc - ((inv * inv) * dD) * cp",
                           "t = -(((inv * inv) * dD) * cp)"),
}


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def write_json(path, obj):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(obj, f, indent=1)
        f.write("\n")


def rehash(d, extra=()):
    hp = os.path.join(d, "HEADER.json")
    h = json.load(open(hp, encoding="utf-8"))
    names = {e["file"] for e in h["files"]}
    for name, kind, source in extra:
        if name not in names:
            h["files"].append(dict(file=name, kind=kind, source=source, sha256=""))
    for e in h["files"]:
        e["sha256"] = sha256_file(os.path.join(d, e["file"]))
    write_json(hp, h)


def cert_copy(name):
    d = os.path.join(OUT, "certificates", name)
    if os.path.exists(d):
        shutil.rmtree(d)
    shutil.copytree(SRC, d)
    return d


def edit_manifest(d, fn):
    mp = os.path.join(d, "manifest.json")
    man = json.load(open(mp, encoding="utf-8"))
    fn(man)
    write_json(mp, man)


def main():
    os.makedirs(OUT, exist_ok=True)
    chosen = set(sys.argv[1:])
    notes_path = os.path.join(OUT, "NOTES.json")
    notes = json.load(open(notes_path, encoding="utf-8")) if chosen and os.path.exists(notes_path) else {}

    def want(prefix):
        return not chosen or prefix in chosen
    src = open(CHECKER, encoding="utf-8").read()
    for name, (what, old, new) in CHECKER_MUTANTS.items():
        if not want(name.split("_")[0]):
            continue
        if src.count(old) != 1:
            raise SystemExit(f"{name}: the line to change is not unique in the checker")
        d = os.path.join(OUT, "checker_" + name, "verify")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "waist_family_check.py"), "w", encoding="utf-8", newline="\n") as f:
            f.write(src.replace(old, new))
        notes[name] = f"checker copy: {what}; certificates unchanged"

    if want("f4") or want("f4b"):
        d = cert_copy("f4_tau_corrupted")
        tp = os.path.join(d, "A057.json")
        tau = json.load(open(tp, encoding="utf-8"))
        i = [tuple(m) for m in tau["monomials"]].index((0, 2))
        old = tau["coef"][i]
        tau["coef"][i] = old * 1.3
        write_json(tp, tau)
        rehash(d)
        notes["f4_tau_corrupted"] = (f"A057.json: coefficient of eta^2 multiplied by 1.3 ({old!r} -> {tau['coef'][i]!r}); "
                                     f"header re-hashed, so only the recomputation can catch it")
        d2 = cert_copy("f4b_tau_corrupted_no_rehash")
        shutil.copyfile(tp, os.path.join(d2, "A057.json"))
        notes["f4b_tau_corrupted_no_rehash"] = "the same corrupted A057.json, header not re-hashed"

    if want("f5"):
        d = cert_copy("f5_manifest_gap")
        edit_manifest(d, lambda man: man.update(entries=[e for e in man["entries"] if e["m"] != ["0.7", "0.75"]]))
        rehash(d)
        notes["f5_manifest_gap"] = "manifest: entry [0.7, 0.75] removed; header re-hashed"

    def tiny(man):
        for e in man["entries"]:
            if e["m"] == ["0.568", "0.572"]:
                e["m"] = ["0.5680001", "0.572"]
    if want("f5b"):
        d = cert_copy("f5b_manifest_tiny_gap")
        edit_manifest(d, tiny)
        rehash(d)
        notes["f5b_manifest_tiny_gap"] = "manifest: entry [0.568, 0.572] -> [0.5680001, 0.572] (gap of 1e-7); header re-hashed"

    def overlap(man):
        for e in man["entries"]:
            if e["m"] == ["0.65", "0.7"]:
                e["m"] = ["0.64", "0.7"]
    if want("f5c"):
        d = cert_copy("f5c_manifest_overlap")
        edit_manifest(d, overlap)
        rehash(d)
        notes["f5c_manifest_overlap"] = "manifest: entry [0.65, 0.7] -> [0.64, 0.7] (overlap with [0.6, 0.65]); header re-hashed"

    def below(man):
        man["cover"][0] = "0.564"
        man["entries"][0]["m"] = ["0.564", "0.568"]
    if want("f6"):
        d = cert_copy("f6_below_mstar")
        edit_manifest(d, below)
        rehash(d)
        notes["f6_below_mstar"] = ("manifest: first entry [0.567, 0.568] -> [0.564, 0.568] and the claimed range starts at "
                                   "0.564, below m* = 0.56639 (A057, kreq 5e-4); header re-hashed")

    def forged(man):
        span = ["1.22156", "1.27156"]
        lo, hi = Fraction(span[0]), Fraction(span[1])
        kept = [e for e in man["entries"] if not (lo <= Fraction(e["m"][0]) and Fraction(e["m"][1]) <= hi)]
        if len(man["entries"]) - len(kept) != 3:
            raise SystemExit("f7: the genuine manifest does not have the three C1 entries of [1.22156, 1.27156]")
        kept.append(dict(tau="C1.json", m=span, kreq="0.01", L=[-1.25, 1.25, -1.5, 1.5], I_split=1,
                         proved=True, ok_II=True, ok_I=True, nII=35752, nI=6551220, mink=0.01, maxT=-1.3746,
                         minQ=6.8e-07))
        kept.sort(key=lambda e: Fraction(e["m"][0]))
        man["entries"] = kept
    if want("f7"):
        d = cert_copy("f7_forged_entry")
        edit_manifest(d, forged)
        rehash(d)
        notes["f7_forged_entry"] = ("manifest: the three genuine C1 entries [1.22156, 1.24156], [1.24156, 1.26156], "
                                    "[1.26156, 1.27156] replaced by one forged entry [1.22156, 1.27156] with the same tau "
                                    "C1, kreq and rectangle [-1.25, 1.25] x [-1.5, 1.5], carrying a written 'proved' record; "
                                    "the claimed range [0.567, 3.0] and the chaining are unchanged, so F0 and F1 pass and "
                                    "only the recomputation of the entry can reject it; the extension driver's real attempt "
                                    "on this interval failed (I) (waist-family/runs/family5.results.jsonl, first record); "
                                    "header re-hashed")
    write_json(os.path.join(OUT, "NOTES.json"), notes)
    for k, v in notes.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
