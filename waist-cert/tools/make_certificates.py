import hashlib
import json
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NM = os.path.dirname(ROOT)
BARRIERS = [
    (("1", "1", "0.57"), "waist-tau/trials/tau_1_1_0.57.json", [-2.0, 2.0, -2.0, 2.0], 0.002),
    (("1", "1", "0.6"), "waist-tau/trials/tau_1_1_0.6.json", [-2.0, 2.0, -2.0, 2.0], 0.003),
    (("1", "1", "2"), "waist-tau/tau_1_1_2.json", [-1.3, 1.3, -1.3, 1.3], 0.01),
    (("1", "0.5", "0.45"), "waist-tau/trials/tau_1_0.5_0.45.json", [-1.4, 1.4, -1.4, 1.4], 0.05),
    (("1", "0.2", "0.19"), "waist-tau2/tau_1_0.2_0.19.json", [-1.12, 1.95, -1.85, 1.85], 0.1),
]
STUTTERS = {
    ("1", "1", "0.57"): "waist-stutter/other_triples/tau_1_1_0.57.json",
    ("1", "1", "0.6"): "waist-stutter/other_triples/tau_1_1_0.6.json",
    ("1", "1", "2"): "waist-stutter/tau_1_1_2.json",
    ("1", "0.5", "0.45"): "waist-stutter/other_triples/tau_1_0.5_0.45.json",
    ("1", "0.2", "0.19"): "waist-stutter/other_triples/tau_1_0.2_0.19.json",
}


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def write_header(out, files):
    hdr = dict(paper="waist-arxiv/main.tex, section 'The converse': conditions (I), (II'), (III)",
               checker="verify/waist_check.py", files=[])
    for name, kind, tr, src in files:
        hdr["files"].append(dict(file=name, kind=kind, triple=list(tr), source=src, sha256=sha(os.path.join(out, name))))
    json.dump(hdr, open(os.path.join(out, "HEADER.json"), "w", encoding="utf-8", newline="\n"), indent=1)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "certificates")
    os.makedirs(out, exist_ok=True)
    files = []
    for tr, src, Q, kreq in BARRIERS:
        d = json.load(open(os.path.join(NM, src), encoding="utf-8"))
        d["Q"] = Q
        d["kreq"] = kreq
        name = f"barrier_{'_'.join(tr)}.json"
        json.dump(d, open(os.path.join(out, name), "w", encoding="utf-8", newline="\n"), indent=1)
        back = json.load(open(os.path.join(out, name), encoding="utf-8"))
        orig = json.load(open(os.path.join(NM, src), encoding="utf-8"))
        assert all(back[k] == orig[k] for k in orig), name
        files.append((name, "barrier", tr, src))
        sname = f"stutter_{'_'.join(tr)}.json"
        shutil.copyfile(os.path.join(NM, STUTTERS[tr]), os.path.join(out, sname))
        files.append((sname, "stutter", tr, STUTTERS[tr]))
    write_header(out, files)
    print(f"wrote {len(files)} certificates and HEADER.json to {out}")


if __name__ == "__main__":
    main()
