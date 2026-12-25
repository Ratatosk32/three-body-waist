import hashlib
import json
import os
import shutil
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
NATURE = os.path.dirname(ROOT)
OUT = os.path.join(ROOT, "certificates", "family")
ENTRY_KEYS = ("tau", "m", "kreq", "L", "I_split")


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main():
    global OUT
    args = sys.argv[1:]
    if args[:1] == ["--out"]:
        OUT = os.path.abspath(args[1])
        args = args[2:]
    srcs = args or [os.path.join(NATURE, "waist-family", "runs", "final.json"),
                            os.path.join(NATURE, "waist-family", "runs", "ext.json")]
    os.makedirs(OUT, exist_ok=True)
    entries, taus, covers = [], {}, []
    for src in srcs:
        man = json.load(open(src, encoding="utf-8"))
        covers.append(man["cover"])
        base = os.path.dirname(os.path.abspath(src))
        for e in man["entries"]:
            tp = os.path.normpath(os.path.join(base, e["tau"]))
            name = os.path.basename(tp)
            if name in taus and taus[name] != tp:
                raise SystemExit(f"two different tau files named {name}")
            taus[name] = tp
            out = {k: e[k] for k in ENTRY_KEYS if k in e}
            out["tau"] = name
            entries.append(out)
    covers.sort(key=lambda c: Fraction(c[0]))
    for a, b in zip(covers, covers[1:]):
        if Fraction(a[1]) != Fraction(b[0]):
            raise SystemExit(f"source manifests do not chain: {a} then {b}")
    entries.sort(key=lambda e: Fraction(e["m"][0]))
    man = dict(cover=[covers[0][0], covers[-1][1]], entries=entries)
    files = []
    for name, tp in sorted(taus.items()):
        shutil.copyfile(tp, os.path.join(OUT, name))
        files.append(dict(file=name, kind="tau", source=os.path.relpath(tp, NATURE).replace("\\", "/"),
                          sha256=sha256_file(os.path.join(OUT, name))))
    mp = os.path.join(OUT, "manifest.json")
    with open(mp, "w", encoding="utf-8", newline="\n") as f:
        json.dump(man, f, indent=1)
        f.write("\n")
    files.append(dict(file="manifest.json", kind="manifest",
                      source=[os.path.relpath(s, NATURE).replace("\\", "/") for s in srcs], sha256=sha256_file(mp)))
    header = dict(claim="the family (1, 1, m3): waist-family/FAMILY.md section 8, (a)-(c), on the range of the manifest",
                  checker="verify/waist_family_check.py", files=files)
    with open(os.path.join(OUT, "HEADER.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(header, f, indent=1)
        f.write("\n")
    print(f"wrote {OUT}: {len(entries)} entries, cover {man['cover']}, taus {sorted(taus)}")
    for e in files:
        print(f"  {e['file']}: sha256 {e['sha256']}")


if __name__ == "__main__":
    main()
