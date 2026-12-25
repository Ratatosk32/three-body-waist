import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))
import waist_check as w

for path in sys.argv[1:]:
    tau = w.load(path)
    r, _ = w.barrier_search(tuple(tau["masses"]), tau, tau["Q"], tau["kreq"], **w.B_SEARCH)
    print(f"{os.path.basename(path)}: (II') proved {r['ok']}, min d_u tau.lo {r['mintu']!r}, max T.hi {r['maxT']!r}, "
          f"min k {r['mink']!r}")
