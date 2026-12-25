import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NM = os.path.dirname(ROOT)
SOURCES = {
    "1, 1, 0.57": ("waist-tau/trials/check_1_1_0.57_output.txt", "check_tau.py"),
    "1, 1, 0.6": ("waist-tau/trials/check_1_1_0.6_output.txt", "check_tau.py"),
    "1, 1, 2": ("waist-tau/check_tau_output.txt", "check_tau.py"),
    "1, 0.5, 0.45": ("waist-tau/trials/check_1_0.5_0.45_output.txt", "check_tau.py"),
    "1, 0.2, 0.19": ("waist-tau2/check_1_0.2_0.19_output.txt", "check_tau2.py"),
}
NUM = r"[-+]?(?:\d+\.?\d*(?:e[-+]?\d+)?|inf)"


def first_block(text):
    end = text.find("masses from ")
    return text[:end] if end >= 0 else text


def facts(text):
    out = {}
    m = re.search(r"PROVED; (\d+) boxes proved, (\d+) discarded \(tau < t0\), depth (\d+)", text)
    out["II boxes proved, discarded, depth"] = m.groups() if m else None
    m = re.search(r"T <= (" + NUM + r"), (?:tau_u|d_u tau) >= (" + NUM + r"), k_g / r\^2 = -T / \(sqrt\(2F\) \|grad tau\|\^3\) >= (" + NUM + ")", text)
    out["II bounds T, d_u tau, k"] = m.groups() if m else None
    m = re.search(r"wholly in D \(tau.lo >= t0\)\)?: T <= (" + NUM + r"), k_g / r\^2 >= (" + NUM + ")", text)
    out["II bounds wholly in D"] = m.groups() if m else None
    m = re.search(r"worst box \([^)]*\): ([^\n]*)", text)
    out["II worst box"] = tuple(re.findall(NUM, m.group(1).split("; on the")[0].replace("np.float64", ""))[-3:]) if m else None
    m = re.search(r"per level \(depth, discarded, proved, open\): (\[[^\n]*\])", text)
    out["II per level"] = m.group(1) if m else None
    m = re.search(r"max (?:over boxes of min_i tau_i.hi|tau.hi|over the ring of min_i tau_i.hi) (" + NUM + ")", text)
    out["ring max tau.hi"] = m.group(1) if m else None
    m = re.search(r"C13, C23 [^\[]*(\[\([^\]]*\])", text)
    out["C13, C23 positions"] = tuple(re.findall(NUM, m.group(1))) if m else None
    for k in ("C12", "C13", "C23"):
        m = re.search(r"\(I\) chart of " + k + r" \(half-side ([^)]*)\): Q > 0 on (\d+) boxes, (\d+) outside the cell, (\d+) inside D \(tau > t0, interval\), depth (\d+)", text)
        out[f"I chart {k}"] = m.groups() if m else None
    m = re.search(r"\(I\) K < 0 on P minus D: PROVED \((\d+) boxes, min Q.lo (" + NUM + ")", text)
    out["I total, min Q.lo"] = m.groups() if m else None
    return out


def new_block(text, tr):
    parts = []
    for st in ("B", "C", "D"):
        a = text.find(f"STAGE {st} ({tr})")
        b = text.find(f"STAGE {st} ({tr}) ", a + 10)
        b = text.find("\n", text.find("PASS", b) if b >= 0 else a)
        parts.append(text[a:b])
    return "\n".join(parts)


def main():
    new = open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "logs", "check_all_output.txt"),
               encoding="utf-8", errors="replace").read()
    allsame = True
    for tr, (src, prog) in SOURCES.items():
        old = first_block(open(os.path.join(NM, src), encoding="utf-8", errors="replace").read())
        fo, fn = facts(old), facts(new_block(new, tr))
        print(f"({tr}) against {src} ({prog}):")
        for key in fo:
            if fo[key] is None:
                print(f"    {key}: not in the source output")
                continue
            same = fo[key] == fn[key]
            allsame &= same
            print(f"    {key}: {'identical' if same else 'DIFFERENT'} {fo[key]}" + ("" if same else f" vs {fn[key]}"))
    print("ALL IDENTICAL" if allsame else "SOME DIFFERENT")


if __name__ == "__main__":
    main()
