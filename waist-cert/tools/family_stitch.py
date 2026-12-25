import argparse
import glob
import hashlib
import importlib.util
import os
import re
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CHECKER = os.path.join(ROOT, "verify", "waist_family_check.py")
DERIV = os.path.join(ROOT, "derive", "family_deriv_containment.py")
FROZEN_MD5 = "dbb11cd7d01b4dfdfcf0eca0dab3832d"
DEFAULT_LOGS = [os.path.join(ROOT, "interim", "logs", "shard*.txt"), os.path.join(ROOT, "logs", "stitch", "new_shard*.txt")]

RE_F0 = re.compile(r"^STAGE F0: inputs; checker (\S+) md5 ([0-9a-f]{32}) sha256 ([0-9a-f]{64}); source md5 of the proof "
                   r"functions ([0-9a-f]{32})")
RE_HEAD = re.compile(r"^\[entry \d+/\d+\] m3 in \[(\S+), (\S+)\], tau (\S+) \(sha256 ([0-9a-f]{64})\)$")
RE_PARAM = re.compile(r"^  m3 in \[(\S+), (\S+)\] \(exact decimals, enclosed by .*?; tau (\S+), \d+ monomials, t0 = \S+; "
                      r"kreq (\S+) \(= \S+\); rectangle (\(.*?\)); I_split (\d+); C23 by symmetry: (\S+) ")
RE_II = re.compile(r"^  \(II'\) (PROVED|NOT PROVED); (\d+) boxes proved, (\d+) discarded, .*?, (\d+) mass splits\), "
                   r"([\d.]+) s; T <= (\S+), tau_u >= (\S+), k_g/r\^2 >= (\S+) ")
RE_IICOVER = re.compile(r"^  \(II'\) cover: (\d+) leaves partition .*? exactly")
RE_I = re.compile(r"^  \(I\) K < 0 outside D: (PROVED|NOT PROVED) on \d+ equal subinterval\(s\) \((\d+) boxes, min Q.lo "
                  r"(\S+), ([\d.]+) s\)$")
RE_END = re.compile(r"^  entry (\d+) \[(\S+), (\S+)\]: (PROVED|NOT PROVED.*) \(([\d.]+) s\)$")


def rel(path, start=ROOT):
    try:
        return os.path.relpath(path, start)
    except ValueError:
        return os.path.abspath(path)


def md5_file(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def load_checker():
    spec = importlib.util.spec_from_file_location("waist_family_check", CHECKER)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def entry_key(m0, m1, tau_sha, kreq, rect, isplit):
    return (m0, m1, tau_sha, kreq, rect, int(isplit))


def manifest_key(e, taus):
    return entry_key(e["m"][0], e["m"][1], taus[e["tau"]][1], e["kreq"], repr(tuple(float(v) for v in e["L"])),
                     int(e.get("I_split", 1)))


def parse_log(path):
    text = open(path, encoding="utf-8", errors="replace").read().splitlines()
    info = dict(path=path, sha256=sha256_file(path), problems=[], entries=[], final=None)
    f0 = [RE_F0.match(s) for s in text if s.startswith("STAGE F0: inputs")]
    if len(f0) != 1 or f0[0] is None:
        info["problems"].append("no single STAGE F0 header line")
        return info
    info["checker_md5"] = f0[0].group(2)
    info["checker_sha256"] = f0[0].group(3)
    info["source_md5"] = f0[0].group(4)
    if info["checker_md5"] != FROZEN_MD5:
        info["problems"].append(f"written by checker md5 {info['checker_md5']}, not the frozen {FROZEN_MD5}")
    if not any(s.startswith("STAGE F0 PASS") for s in text):
        info["problems"].append("its STAGE F0 did not pass")
    finals = [s for s in text if s.startswith("CHECK F ")]
    if not finals:
        info["problems"].append("incomplete: no CHECK F line")
    else:
        info["final"] = finals[-1]
    block = None
    for s in text:
        if s.startswith("[entry "):
            block = dict(head=RE_HEAD.match(s), param=None, ii=None, iicover=None, i=None, end=None)
            info["entries"].append(block)
            continue
        if block is None:
            continue
        for name, rx in (("param", RE_PARAM), ("ii", RE_II), ("iicover", RE_IICOVER), ("i", RE_I), ("end", RE_END)):
            mm = rx.match(s)
            if mm and block[name] is None:
                block[name] = mm
        if s.startswith("  entry ") and block["end"] is not None:
            block = None
    return info


def read_entry(block):
    h, p, e = block["head"], block["param"], block["end"]
    if h is None or p is None or e is None:
        return None, "block incomplete or unreadable"
    if not (h.group(1) == p.group(1) == e.group(2) and h.group(2) == p.group(2) == e.group(3) and h.group(3) == p.group(3)):
        return None, "block lines disagree on m or tau"
    key = entry_key(h.group(1), h.group(2), h.group(4), p.group(4), p.group(5), p.group(6))
    r = dict(key=key, tau=h.group(3), proved=e.group(4) == "PROVED", verdict=e.group(4), time=float(e.group(5)),
             symmetry=p.group(7))
    if block["ii"] is not None:
        g = block["ii"]
        r.update(nII=int(g.group(2)), discarded=int(g.group(3)), mass_splits=int(g.group(4)), tII=float(g.group(5)),
                 maxT=g.group(6), mintu=g.group(7), mink=g.group(8))
    if block["iicover"] is not None:
        r["leaves_II"] = int(block["iicover"].group(1))
    if block["i"] is not None:
        g = block["i"]
        r.update(nI=int(g.group(2)), minQ=g.group(3), tI=float(g.group(4)))
    if r["proved"] and not (block["ii"] and block["ii"].group(1) == "PROVED" and block["i"] and block["i"].group(1) == "PROVED"):
        return None, "PROVED verdict without PROVED (II') and (I) lines"
    return r, None


def collect(paths, log):
    found = {}
    used = []
    for path in paths:
        info = parse_log(path)
        name = rel(path, ROOT)
        if info["problems"]:
            log(f"  log {name} (sha256 {info['sha256']}): NOT USED: {'; '.join(info['problems'])}")
            continue
        n = 0
        for block in info["entries"]:
            r, why = read_entry(block)
            if r is None:
                log(f"  log {name}: an entry block is not used ({why})")
                continue
            r["log"] = name
            found.setdefault(r["key"], []).append(r)
            n += 1
        used.append((name, info))
        log(f"  log {name}: sha256 {info['sha256']}, checker md5 {info['checker_md5']} sha256 {info['checker_sha256']}, "
            f"{n} entry results; last line: {info['final']}")
    return found, used


def shards(indices, jobs):
    out = [[] for _ in range(max(1, min(jobs, len(indices))))]
    for k, q in enumerate(indices):
        out[k % len(out)].append(q)
    return [s for s in out if s]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("certdir", nargs="?", default=os.path.join(ROOT, "certificates", "family"))
    ap.add_argument("--logs", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--run-dir", default=os.path.join(ROOT, "logs", "stitch"))
    ap.add_argument("--deriv-log", default=None)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    t0 = time.time()

    def log(s):
        print(s, flush=True)
    certdir = os.path.abspath(a.certdir)
    md5 = md5_file(CHECKER)
    log(f"stage F stitch: certificates {certdir}; checker {rel(CHECKER, ROOT)} md5 {md5} sha256 "
        f"{sha256_file(CHECKER)}; stitch {os.path.basename(__file__)} sha256 {sha256_file(os.path.abspath(__file__))}")
    log("  This is a stitch of logs written by the checker itself, not a single run: every entry's F2 result is taken "
        "from a log of the frozen checker whose entry inputs equal the final manifest's, or recomputed now by the "
        "checker.")
    if md5 != FROZEN_MD5:
        log(f"STITCH F FAIL: the checker in verify/ has md5 {md5}, not the frozen {FROZEN_MD5}")
        sys.exit(1)
    cf = load_checker()
    inp, fails = cf.stage_F0(certdir, log)
    if fails:
        for f in fails:
            log("  " + f)
        log(f"STITCH F FAIL stage F0: {fails[0]}")
        sys.exit(1)
    man = inp["man"]
    ents = man["entries"]
    fails += cf.stage_F1(man, log)
    keys = [manifest_key(e, inp["taus"]) for e in ents]

    deriv_proc = None
    deriv_out = a.deriv_log
    if deriv_out is None:
        os.makedirs(a.run_dir, exist_ok=True)
        deriv_out = os.path.join(a.run_dir, "deriv_containment_output.txt")
        deriv_proc = subprocess.Popen([sys.executable, "-u", "-B", DERIV, "--checker", CHECKER, "--certs", certdir],
                                      stdout=open(deriv_out, "w", encoding="utf-8"), stderr=subprocess.STDOUT, cwd=ROOT)
        log(f"STITCH DERIV: derivative-containment test started on these certificates (PID {deriv_proc.pid}), output "
            f"{rel(deriv_out, ROOT)}")

    patterns = DEFAULT_LOGS if a.logs is None else a.logs
    paths = sorted({os.path.abspath(p) for pat in patterns for p in (glob.glob(pat) or [pat]) if os.path.exists(p)})
    log(f"STITCH F2a: checker logs read: {len(paths)}")
    found, used = collect(paths, log)

    def status(q):
        rs = found.get(keys[q], [])
        if any(not r["proved"] for r in rs) and any(r["proved"] for r in rs):
            return "conflict", rs
        if any(r["proved"] for r in rs):
            return "proved", [r for r in rs if r["proved"]]
        if rs:
            return "not proved", rs
        return "missing", rs

    missing = [q for q in range(len(ents)) if status(q)[0] == "missing"]
    log(f"STITCH F2b: entries without a checker log: {missing if missing else 'none'}")
    new_logs = []
    if missing and a.dry_run:
        log("  --dry-run: nothing recomputed")
    if missing and not a.dry_run:
        os.makedirs(a.run_dir, exist_ok=True)
        procs = []
        stamp = time.strftime("%Y%m%d-%H%M%S")
        for k, sel in enumerate(shards(missing, a.jobs)):
            out = os.path.join(a.run_dir, f"new_shard{k + 1}_{stamp}.txt")
            p = subprocess.Popen([sys.executable, "-u", "-B", CHECKER, certdir, "--entries", ",".join(map(str, sel))],
                                 stdout=open(out, "w", encoding="utf-8"), stderr=subprocess.STDOUT, cwd=ROOT)
            log(f"  recomputing entries {sel} (PID {p.pid}) -> {rel(out, ROOT)}")
            procs.append((p, out))
            new_logs.append(out)
        for p, out in procs:
            p.wait()
            log(f"  {rel(out, ROOT)}: exit {p.returncode}")
        more, used2 = collect(new_logs, log)
        for k, v in more.items():
            found.setdefault(k, []).extend(v)
        used += used2

    if deriv_proc is not None:
        deriv_proc.wait()
    deriv_lines = open(deriv_out, encoding="utf-8", errors="replace").read().splitlines() if os.path.exists(deriv_out) else []
    deriv_ok = bool(deriv_lines) and deriv_lines[-1].startswith("DERIVATIVE CONTAINMENT PASS") and \
        f"md5 {FROZEN_MD5}" in deriv_lines[0]
    taus_named = {e["tau"] for e in ents}
    deriv_taus = all(any(f"tau {tn}:" in s for s in deriv_lines) for tn in taus_named)
    log(f"STITCH DERIV: {rel(deriv_out, ROOT)} sha256 {sha256_file(deriv_out) if deriv_lines else None}; "
        f"{deriv_lines[-1] if deriv_lines else 'no output'}; frozen checker: {f'md5 {FROZEN_MD5}' in (deriv_lines or [''])[0]}; "
        f"every tau of the manifest tested: {deriv_taus}{'' if deriv_proc else ' (reused log, not rerun)'}")
    if not (deriv_ok and deriv_taus):
        fails.append("DERIV: the derivative-containment test did not pass on every tau of the manifest")

    log("STITCH F2c: per entry (q, m3, tau, result, source log, (II') boxes / mass splits, (I) boxes, T <=, tau_u >=, "
        "k_g/r^2 >=, min Q.lo, time)")
    total_t, n_old, n_new = 0.0, 0, 0
    newset = {rel(p, ROOT) for p in new_logs}
    for q, e in enumerate(ents):
        st, rs = status(q)
        if st != "proved":
            fails.append(f"F2: entry {q} [{e['m'][0]}, {e['m'][1]}]: {st}" + (f" ({rs[0]['verdict']}, {rs[0]['log']})" if rs else ""))
            log(f"  {q} [{e['m'][0]}, {e['m'][1]}] {e['tau']}: {st.upper()}")
            continue
        r = rs[0]
        total_t += r["time"]
        if r["log"] in newset:
            n_new += 1
        else:
            n_old += 1
        log(f"  {q} [{e['m'][0]}, {e['m'][1]}] {e['tau']}: PROVED in {r['log']}; {r.get('nII')} / {r.get('mass_splits')}, "
            f"{r.get('nI')}, {r.get('maxT')}, {r.get('mintu')}, {r.get('mink')}, {r.get('minQ')}, {r['time']:.1f} s"
            + (f" ({len(rs)} logs agree)" if len(rs) > 1 else ""))
    log(f"  checker time summed over the entries: {total_t / 60:.1f} min; stitch wall time {time.time() - t0:.1f} s")
    claim = (f"for every m3 in [{man['cover'][0]}, {man['cover'][1]}] and masses (1, 1, m3), (a)-(c) of the family "
             f"proposition with the tau, rectangle and kappa = kreq of an entry containing m3")
    if fails:
        for f in fails:
            log("  FAIL " + f)
        log(f"STITCH F FAIL: {fails[0]}")
        sys.exit(1)
    log(f"STITCH F PASS: {claim}; F0 and F1 run now; F2 of all {len(ents)} entries by the checker md5 {FROZEN_MD5} "
        f"({n_old} from earlier checker logs, {n_new} recomputed now); derivative containment PASS")


if __name__ == "__main__":
    main()
