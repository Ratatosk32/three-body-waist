import ast
import hashlib
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def defs(path):
    src = open(path, encoding="utf-8").read()
    lines = src.splitlines(keepends=True)
    out = {}
    for node in ast.parse(src).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            out[node.name] = "".join(lines[node.lineno - 1:node.end_lineno])
        elif isinstance(node, ast.Assign):
            names = [t.id for t in node.targets if isinstance(t, ast.Name)] + \
                    [e.id for t in node.targets if isinstance(t, ast.Tuple) for e in t.elts if isinstance(e, ast.Name)]
            out["= " + ", ".join(names)] = "".join(lines[node.lineno - 1:node.end_lineno])
    return out


def main():
    fam = os.path.join(ROOT, "verify", "waist_family_check.py")
    band = os.path.join(ROOT, "verify", "waist_band_check.py")
    for p in (fam, band):
        print(f"{os.path.relpath(p, ROOT)}: md5 {hashlib.md5(open(p, 'rb').read()).hexdigest()}")
    a, b = defs(fam), defs(band)
    same = sorted(k for k in a if k in b and a[k] == b[k])
    changed = sorted(k for k in a if k in b and a[k] != b[k])
    only_f = sorted(k for k in a if k not in b)
    only_b = sorted(k for k in b if k not in a)
    print(f"byte-identical in both ({len(same)}): {', '.join(same)}")
    print(f"changed ({len(changed)}): {', '.join(changed)}")
    print(f"stage F only, not in stage G ({len(only_f)}): {', '.join(only_f)}")
    print(f"stage G only, new ({len(only_b)}): {', '.join(only_b)}")
    for k in changed:
        fa, fb = a[k].splitlines(), b[k].splitlines()
        import difflib
        print(f"--- diff of {k}")
        for line in difflib.unified_diff(fa, fb, "stage F", "stage G", lineterm="", n=0):
            print(line)
    sys.exit(0)


if __name__ == "__main__":
    main()
