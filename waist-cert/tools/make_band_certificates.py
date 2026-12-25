import argparse
import hashlib
import json
import os
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(os.path.dirname(ROOT), "waist-band")

MANIFEST = {
    "claim": ["m*", "0.567"],
    "m12": ["1", "1"],
    "entry": {
        "tau": "B1.json",
        "m": ["0.56639", "0.567"],
        "kreq": "0",
        "L": [-1.6, 1.6, -2.0, 2.0],
        "I_split": 1,
        "centre_cells": [31, 33, 31, 33],
    },
}


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def write(out, tau_src, manifest, sources):
    os.makedirs(out, exist_ok=True)
    tname = manifest["entry"]["tau"]
    shutil.copyfile(tau_src, os.path.join(out, tname))
    with open(os.path.join(out, "manifest.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(manifest, f, indent=1)
        f.write("\n")
    header = {
        "claim": "stage G: the band [m*, 0.567] of the family (1, 1, m), Lemma 13' with a degenerate centre",
        "checker": "verify/waist_band_check.py",
        "files": [
            {"file": tname, "kind": "tau", "source": sources, "sha256": sha256(os.path.join(out, tname))},
            {"file": "manifest.json", "kind": "manifest", "source": "tools/make_band_certificates.py",
             "sha256": sha256(os.path.join(out, "manifest.json"))},
        ],
    }
    with open(os.path.join(out, "HEADER.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(header, f, indent=1)
        f.write("\n")
    return header


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(ROOT, "certificates", "band"))
    ap.add_argument("--tau", default=os.path.join(SRC, "B1.json"))
    a = ap.parse_args()
    h = write(a.out, a.tau, MANIFEST, "waist-band/B1.json")
    for e in h["files"]:
        print(e["file"], e["sha256"])
    print("source", a.tau, sha256(a.tau))


if __name__ == "__main__":
    main()
