import importlib
import json
import os
import sys
import time

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "verify"))
W = importlib.import_module("waist_check")
F = importlib.import_module("waist_family_check")
G = importlib.import_module("waist_band_check")

TRIPLES = ["1_1_0.57", "1_1_0.6", "1_1_2", "1_0.5_0.45", "1_0.2_0.19"]
RNG = np.random.default_rng(20261225)
OUT = {}
T_START = time.time()
SCALES = dict(B=8, C=10, E=4, F=4, G=10)
CELLS = dict(II=90, I=50)
SC = [1]


def quiet(*a, **k):
    pass


def say(s):
    print(f"[{time.time() - T_START:7.1f} s] {s}", flush=True)


def put(prefix, **arrs):
    for k, v in arrs.items():
        OUT[f"{prefix}|{k}"] = np.asarray(v)


def pick(n_total, groups):
    chosen = []
    seen = set()
    tags = []
    for tag, idx in groups:
        for q in np.asarray(idx, dtype=np.int64).tolist():
            if q not in seen:
                seen.add(q)
                chosen.append(q)
                tags.append(tag)
    return np.array(chosen, dtype=np.int64), np.array(tags)


def smallest(vals, n):
    vals = np.asarray(vals)
    n = min(n * SC[0], vals.size)
    if n == 0:
        return np.zeros(0, np.int64)
    return np.argsort(vals, kind="stable")[:n]


def rand(n_total, n, scale=True):
    n = min(n * (SC[0] if scale else 1), n_total)
    return RNG.choice(n_total, size=n, replace=False) if n else np.zeros(0, np.int64)


def dyadic(g, idx, depth):
    root = idx >> depth
    lo, hi = g[root].copy(), g[root + 1].copy()
    for lev in range(int(depth.max()) if depth.size else 0):
        sel = depth > lev
        bit = ((idx >> np.maximum(depth - 1 - lev, 0)) & 1).astype(bool)
        mid = 0.5 * (lo + hi)
        lo = np.where(sel & bit, mid, lo)
        hi = np.where(sel & ~bit, mid, hi)
    return lo, hi


def stage_B():
    for tag in TRIPLES:
        t = time.time()
        tau = W.load(os.path.join(ROOT, "certificates", f"barrier_{tag}.json"))
        assert len(tau["pieces"]) == 1
        pc = tau["pieces"][0]
        m = tuple(tau["masses"])
        co = W.coeffs(m)
        fr = W.frames(co)
        z = np.load(os.path.join(ROOT, "run", f"cover_{tag}.npz"))
        n0 = int(z["n0"])
        x0, x1, y0, y1 = (float(v) for v in z["Q"])
        assert (x0, x1, y0, y1) == tuple(tau["Q"])
        gx, gy = np.linspace(x0, x1, n0 + 1), np.linspace(y0, y1, n0 + 1)
        d = z["d"].astype(np.int64)
        X0, X1 = dyadic(gx, z["i"].astype(np.int64), d)
        Y0, Y1 = dyadic(gy, z["j"].astype(np.int64), d)
        code = z["code"]
        pr = np.flatnonzero(code == W.CODE_PROVED)
        Tlo, Thi, tlo, thi, nh, taulo, tauhi = ([] for _ in range(7))
        CH = 200000
        for s in range(0, pr.size, CH):
            sl = pr[s:s + CH]
            T, tu, nrm = W.T_and_tu(co, fr, pc, X0[sl], X1[sl], Y0[sl], Y1[sl])
            tv = W.piece_tau_mv(pc, X0[sl], X1[sl], Y0[sl], Y1[sl])
            Tlo.append(T.lo), Thi.append(T.hi), tlo.append(tu.lo), thi.append(tu.hi), nh.append(nrm.hi)
            taulo.append(tv.lo), tauhi.append(tv.hi)
        Tlo, Thi, tlo, thi, nh, taulo, tauhi = (np.concatenate(a) for a in (Tlo, Thi, tlo, thi, nh, taulo, tauhi))
        kreq = tau["kreq"]
        ok = (Thi < 0) & (tlo > 0) & (-Thi >= kreq * nh)
        assert ok.all(), f"{tag}: recomputed numpy enclosures do not pass on {int((~ok).sum())} proved leaves"
        margin = -Thi - kreq * nh
        cx, cy = 0.5 * (X0[pr] + X1[pr]), 0.5 * (Y0[pr] + Y1[pr])
        r = np.hypot(cx, cy)
        near_s = np.flatnonzero(taulo < tau["t0"])
        idx, tags = pick(pr.size, [("margin", smallest(margin, 300)), ("T_max", smallest(-Thi, 100)),
                                   ("tu_min", smallest(tlo, 60)), ("C12", smallest(r, 120)),
                                   ("sigma0", near_s[rand(near_s.size, 200)]), ("random", rand(pr.size, 300))])
        g = pr[idx]
        put(f"B|{tag}", X0=X0[g], X1=X1[g], Y0=Y0[g], Y1=Y1[g], Tlo=Tlo[idx], Thi=Thi[idx], tulo=tlo[idx],
            tuhi=thi[idx], nrmhi=nh[idx], kreq=kreq, tag=tags, nproved=pr.size)
        di = np.flatnonzero(code == W.CODE_DISCARDED)
        tv = W.piece_tau_mv(pc, X0[di], X1[di], Y0[di], Y1[di])
        assert np.all(tv.hi < tau["t0"])
        idx2, tags2 = pick(di.size, [("tau_margin", smallest(tau["t0"] - tv.hi, 150)), ("random", rand(di.size, 100))])
        g2 = di[idx2]
        put(f"Bd|{tag}", X0=X0[g2], X1=X1[g2], Y0=Y0[g2], Y1=Y1[g2], taulo=tv.lo[idx2], tauhi=tv.hi[idx2], tag=tags2,
            ndisc=di.size)
        say(f"B {tag}: {pr.size} proved leaves re-read from the cover, sampled {idx.size}; {di.size} discarded, "
            f"sampled {idx2.size} ({time.time() - t:.1f} s)")


def cell_half_side(evalw, outside):
    Lk = 1.0
    while True:
        w = evalw(*W.ring_boxes(Lk, 256))
        if np.all(outside(w)):
            return Lk
        Lk *= 1.5


def stage_C():
    for tag in TRIPLES:
        t = time.time()
        tau = W.load(os.path.join(ROOT, "certificates", f"barrier_{tag}.json"))
        m = tuple(tau["masses"])
        co = W.coeffs(m)
        fr = W.frames(co)
        L = tau["Q"]
        for k in range(3):
            Lk = cell_half_side(lambda a, b, c, d: W.evaluate_Q(co, fr, k, a, b, c, d)[0],
                                lambda w: W.outside_cell(fr, k, w))
            X0, X1, Y0, Y1, I0, J0 = W.root_grid(W.exact_grid(-Lk, Lk, 64), W.exact_grid(-Lk, Lk, 64))
            good_rec, ins_rec = [], []
            depth = 0
            while X0.size:
                w, Q = W.evaluate_Q(co, fr, k, X0, X1, Y0, Y1)
                out = W.outside_cell(fr, k, w)
                ins = ~out & W.inside_D(tau, w, L)
                good = ~out & ~ins & (Q.lo > 0)
                good_rec.append((X0[good], X1[good], Y0[good], Y1[good], Q.lo[good], Q.hi[good]))
                ins_rec.append((X0[ins], X1[ins], Y0[ins], Y1[ins]))
                rest = ~(out | ins | good)
                if not rest.any():
                    break
                assert depth < W.C_SEARCH["maxdepth"]
                X0, X1, Y0, Y1, I0, J0 = W.split_children(X0[rest], X1[rest], Y0[rest], Y1[rest], I0[rest], J0[rest])
                depth += 1
            gX0, gX1, gY0, gY1, Qlo, Qhi = (np.concatenate([r[c] for r in good_rec]) for c in range(6))
            iX0, iX1, iY0, iY1 = (np.concatenate([r[c] for r in ins_rec]) for c in range(4))
            if gX0.size:
                cxy = np.hypot(0.5 * (gX0 + gX1), 0.5 * (gY0 + gY1))
                idx, tags = pick(gX0.size, [("Q_min", smallest(Qlo, 150)), ("Q_rel_min", smallest(Qlo / np.maximum(Qhi, 1e-300), 40)),
                                            ("random", rand(gX0.size, 150))])
                put(f"C|{tag}|{k}", X0=gX0[idx], X1=gX1[idx], Y0=gY0[idx], Y1=gY1[idx], Qlo=Qlo[idx], Qhi=Qhi[idx],
                    tag=tags, nproved=gX0.size, Lk=Lk)
            if iX0.size:
                j = rand(iX0.size, 40)
                put(f"Cd|{tag}|{k}", X0=iX0[j], X1=iX1[j], Y0=iY0[j], Y1=iY1[j], nins=iX0.size)
            say(f"C {tag} chart {W.NAMES[k]}: {gX0.size} proved, {iX0.size} set aside in D ({time.time() - t:.1f} s)")


def stage_E():
    for tag in TRIPLES:
        t = time.time()
        data = W.load_stutter(os.path.join(ROOT, "certificates", f"stutter_{tag}.json"))
        m = tuple(data["masses"])
        co = W.coeffs(m)
        fr = W.frames(co)
        for ia, arc in enumerate(data["arcs"]):
            for lower in (False, True):
                for k in range(3):
                    a, b, sigma, cen = W.arc_in_chart(arc, k, fr)
                    Lk = W.cell_square(co, fr, k)
                    ny = 32
                    gy = W.exact_grid(-Lk, 0.0, ny) if lower else W.exact_grid(0.0, Lk, ny)
                    X0, X1, Y0, Y1, I0, J0 = W.root_grid(W.exact_grid(-Lk, Lk, 64), gy)
                    rec = []
                    depth = 0
                    while X0.size:
                        X, Y = W.Iv(X0, X1), W.Iv(Y0, Y1)
                        out = W.outside_cell(fr, k, W.box_w(fr, k, X, Y))
                        Q = W.Q_box(co, fr, k, X, Y, a, b, sigma, cen)
                        good = ~out & (Q.lo > 0)
                        rec.append((X0[good], X1[good], Y0[good], Y1[good], Q.lo[good], Q.hi[good]))
                        rest = ~(out | good)
                        if not rest.any():
                            break
                        assert depth < 18
                        X0, X1, Y0, Y1, I0, J0 = W.split_children(X0[rest], X1[rest], Y0[rest], Y1[rest], I0[rest],
                                                                  J0[rest])
                        depth += 1
                    gX0, gX1, gY0, gY1, Qlo, Qhi = (np.concatenate([r[c] for r in rec]) for c in range(6))
                    at0 = np.flatnonzero((gX0 <= 0) & (gX1 >= 0) & ((gY0 <= 0) & (gY1 >= 0)))
                    nq, nr = (40, 30) if not lower else (5, 8)
                    idx, tags = pick(gX0.size, [("Q_min", smallest(Qlo, nq)), ("collision", at0[:6]),
                                                ("random", rand(gX0.size, nr))])
                    put(f"E|{tag}|{ia}|{int(lower)}|{k}", X0=gX0[idx], X1=gX1[idx], Y0=gY0[idx], Y1=gY1[idx],
                        Qlo=Qlo[idx], Qhi=Qhi[idx], tag=tags, nproved=gX0.size, a=a.f(), b=b.f(), sigma=sigma,
                        cen=int(cen))
        say(f"E {tag} ({time.time() - t:.1f} s)")


def family_II_cells(m, tau, L, kreq, cells):
    co = F.coeffs(m)
    fr = F.frames(co)
    t0 = float(tau["t0"])
    mlo, mhi = float(m[2][0]), float(m[2][1])
    gx, gy = F.root_grid(L[0], L[1], 64), F.root_grid(L[2], L[3], 64)
    ci, cj = cells[:, 0].astype(np.int64), cells[:, 1].astype(np.int64)
    X0, X1, Y0, Y1 = gx[ci], gx[ci + 1], gy[cj], gy[cj + 1]
    I0, J0 = ci.copy(), cj.copy()
    M0, M1 = np.full(X0.size, mlo), np.full(X0.size, mhi)
    SL, ML, KK = (np.zeros(X0.size, np.int64) for _ in range(3))
    rec = []
    while X0.size:
        tv = F.tau_mv(tau, X0, X1, Y0, Y1)
        keep = ~(tv.hi < t0)
        X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = (a[keep] for a in (X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK))
        tlo = tv.lo[keep]
        if not X0.size:
            break
        coP = F.coeffs((m[0], m[1], (M0, M1)))
        T, tu, nrm = F.T_and_tu(coP, fr, tau, X0, X1, Y0, Y1)
        mm = 0.5 * (M0 + M1)
        mc = dict(co=coP, co_c=F.coeffs((m[0], m[1], mm)), cod=F.coeffs_dm3((m[0], m[1], (M0, M1))),
                  dM=F.Iv(F._down(M0 - mm), F._up(M1 - mm)))
        Ta, Tc, nrmc = F.T_mass_centred(mc, fr, tau, X0, X1, Y0, Y1)
        T = F.Iv(np.maximum(T.lo, Ta.lo), np.minimum(T.hi, Ta.hi))
        cex = (tlo >= t0) & ((T.lo > 0) | (tu.hi < 0) | (Tc.lo > 0))
        assert not cex.any()
        gd = (T.hi < 0) & (tu.lo > 0) & (-T.hi >= kreq * nrm.hi)
        msplit = ~gd & (Tc.hi < 0) & (tu.lo > 0) & (-Tc.hi >= kreq * nrmc.hi) & (M1 > M0) & (ML < 24)
        rec.append((X0[gd], X1[gd], Y0[gd], Y1[gd], M0[gd], M1[gd], T.lo[gd], T.hi[gd], tu.lo[gd], tu.hi[gd],
                    nrm.hi[gd], tlo[gd]))
        rest = ~gd
        if not rest.any():
            break
        sp = rest & ~msplit
        ms = rest & msplit
        assert not np.any(SL[sp] >= F.SEARCH_II["maxdepth"])
        X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = F.refine(ms, sp, X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK)
    return [np.concatenate([r[c] for r in rec]) for c in range(12)]


def family_I_cells(m, tau, L, k, ncells):
    mlo, mhi = float(m[2][0]), float(m[2][1])
    Lk = 1.0
    while True:
        tt = np.linspace(-Lk, Lk, 257)
        RX0 = np.concatenate([tt[:-1], tt[:-1], np.full(256, -Lk), np.full(256, Lk - 2 * Lk / 256)])
        RY0 = np.concatenate([np.full(256, -Lk), np.full(256, Lk - 2 * Lk / 256), tt[:-1], tt[:-1]])
        hh = 2 * Lk / 256
        allout = True
        for mp in F.mass_pieces(m, 32):
            cp = F.coeffs(mp)
            fp = F.frames(cp)
            w, _ = F.evaluate_Q(cp, fp, k, RX0, RX0 + hh, RY0, RY0 + hh)
            allout &= bool(np.all(F.outside_cell(fp, k, w)))
        if allout:
            break
        Lk *= 1.5
    g = F.root_grid(-Lk, Lk, 64)
    allc = np.array([(i, j) for i in range(64) for j in range(64)])
    co0 = F.coeffs(m)
    fr0 = F.frames(co0)
    X0a, X1a, Y0a, Y1a = g[allc[:, 0]], g[allc[:, 0] + 1], g[allc[:, 1]], g[allc[:, 1] + 1]
    w, _ = F.evaluate_Q(co0, fr0, k, X0a, X1a, Y0a, Y1a)
    live = np.flatnonzero(~F.outside_cell(fr0, k, w) & ~F.inside_D(tau, w, L))
    sel = allc[live[rand(live.size, ncells, scale=False)]]
    ci, cj = sel[:, 0].astype(np.int64), sel[:, 1].astype(np.int64)
    X0, X1, Y0, Y1 = g[ci], g[ci + 1], g[cj], g[cj + 1]
    I0, J0 = ci.copy(), cj.copy()
    M0, M1 = np.full(X0.size, mlo), np.full(X0.size, mhi)
    SL, ML, KK = (np.zeros(X0.size, np.int64) for _ in range(3))
    rec = []
    while X0.size:
        co = F.coeffs((m[0], m[1], (M0, M1)))
        fr = F.frames(co)
        w, Q = F.evaluate_Q(co, fr, k, X0, X1, Y0, Y1)
        out = F.outside_cell(fr, k, w)
        ins = ~out & F.inside_D(tau, w, L)
        good = ~out & ~ins & (Q.lo > 0)
        rec.append((X0[good], X1[good], Y0[good], Y1[good], M0[good], M1[good], Q.lo[good], Q.hi[good]))
        rest = ~(out | ins | good)
        if not rest.any():
            break
        mm = 0.5 * (M0 + M1)
        cc = F.coeffs((m[0], m[1], mm))
        fc = F.frames(cc)
        wc, Qc = F.evaluate_Q(cc, fc, k, X0, X1, Y0, Y1)
        resc = F.outside_cell(fc, k, wc) | F.inside_D(tau, wc, L) | (Qc.lo > 0)
        ms = rest & resc & (M1 > M0) & (ML < 24)
        sp = rest & ~ms
        assert not np.any(SL[sp] >= F.SEARCH_I["maxdepth"])
        X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK = F.refine(ms, sp, X0, X1, Y0, Y1, M0, M1, SL, ML, I0, J0, KK)
    return [np.concatenate([r[c] for r in rec]) for c in range(8)]


def stage_F():
    fdir = os.path.join(ROOT, "certificates", "family")
    man = json.load(open(os.path.join(fdir, "manifest.json"), encoding="utf-8"))
    ents = man["entries"]
    chosen = sorted({0, len(ents) - 1, 18, 20} | set(RNG.choice(np.arange(1, len(ents) - 1), size=12, replace=False).tolist()))
    for ie in chosen:
        t = time.time()
        e = ents[ie]
        tau, _ = F.load_tau(os.path.join(fdir, e["tau"]))
        _, _, flo, fhi = F.exact_bounds(*e["m"])
        u = float(RNG.uniform(0.0, 7.0 / 8.0))
        a = flo + (fhi - flo) * u
        b = a + (fhi - flo) / 8.0
        if ie == 0:
            a, b = flo, flo + (fhi - flo) / 8.0
        m = (1.0, 1.0, (a, b))
        L = tuple(float(v) for v in e["L"])
        kreq = float(e["kreq"])
        cells = set()
        for i in (31, 32):
            for j in (31, 32):
                cells.add((i, j))
        allc = [(i, j) for i in range(64) for j in range(64)]
        for q in RNG.choice(len(allc), size=CELLS["II"], replace=False):
            cells.add(allc[q])
        cells = np.array(sorted(cells))
        X0, X1, Y0, Y1, M0, M1, Tlo, Thi, tlo, thi, nh, taulo = family_II_cells(m, tau, L, kreq, cells)
        margin = -Thi - kreq * nh
        r = np.hypot(0.5 * (X0 + X1), 0.5 * (Y0 + Y1))
        near_s = np.flatnonzero(taulo < tau["t0"])
        idx, tags = pick(X0.size, [("margin", smallest(margin, 70)), ("C12", smallest(r, 30)),
                                   ("sigma0", near_s[rand(near_s.size, 30)]), ("random", rand(X0.size, 60))])
        put(f"F|{ie}", X0=X0[idx], X1=X1[idx], Y0=Y0[idx], Y1=Y1[idx], M0=M0[idx], M1=M1[idx], Tlo=Tlo[idx],
            Thi=Thi[idx], tulo=tlo[idx], tuhi=thi[idx], nrmhi=nh[idx], kreq=kreq, tag=tags, nproved=X0.size,
            tau=e["tau"], mint=np.array([a, b]), cells=cells.shape[0])
        say(f"F entry {ie} [{e['m'][0]}, {e['m'][1]}] sub-interval [{a!r}, {b!r}]: (II') {X0.size} proved leaves in "
            f"{cells.shape[0]} root cells, sampled {idx.size} ({time.time() - t:.1f} s)")
        t = time.time()
        X0, X1, Y0, Y1, M0, M1, Qlo, Qhi = family_I_cells(m, tau, L, 1, CELLS["I"])
        idx, tags = pick(X0.size, [("Q_min", smallest(Qlo, 40)), ("random", rand(X0.size, 40))])
        put(f"FI|{ie}", X0=X0[idx], X1=X1[idx], Y0=Y0[idx], Y1=Y1[idx], M0=M0[idx], M1=M1[idx], Qlo=Qlo[idx],
            Qhi=Qhi[idx], tag=tags, nproved=X0.size, tau=e["tau"], k=1, cells=CELLS["I"])
        say(f"F entry {ie}: (I) chart C13, {X0.size} proved leaves in {CELLS['I']} root cells, sampled {idx.size} "
            f"({time.time() - t:.1f} s)")


def stage_G():
    t = time.time()
    inp, fails = G.stage_G0(os.path.join(ROOT, "certificates", "band"), quiet)
    assert not fails
    e = inp["man"]["entry"]
    _, _, flo, fhi = G.exact_bounds(*e["m"])
    mfl = (float(inp["m1"]), float(inp["m2"]), (flo, fhi))
    tau = inp["tau"]
    gxc, gyc = G.centre_grids(inp)
    res = G.check_centre(mfl, tau, gxc, gyc, log=quiet, **G.SEARCH_C)
    assert res["ok"]
    lv = G.join_leaves(res["leaves"])
    acc = res["accepted"]
    n = lv["X0"].size
    idx, tags = pick(n, [("Tyy_max", smallest(-acc["Tyy"][1], 60)), ("det_min", smallest(acc["det"][0], 60)),
                         ("Txx_max", smallest(-acc["Txx"][1], 30)), ("random", rand(n, 250))])
    put("Gc", X0=lv["X0"][idx], X1=lv["X1"][idx], Y0=lv["Y0"][idx], Y1=lv["Y1"][idx], M0=lv["M0"][idx],
        M1=lv["M1"][idx], tag=tags, nproved=n, **{f"{k}lo": acc[k][0][idx] for k in G.CENTRE_KEYS},
        **{f"{k}hi": acc[k][1][idx] for k in G.CENTRE_KEYS})
    say(f"G centre: {n} accepted B0 pieces, sampled {idx.size} ({time.time() - t:.1f} s)")
    t = time.time()
    cap = []
    orig = G.check_cover

    def capture(lvv, *a, **k):
        cap.append({kk: np.array(v) for kk, v in lvv.items()})
        return orig(lvv, *a, **k)
    G.check_cover = capture
    r = G.check_II(mfl, tau, inp["L"], kreq=float(e["kreq"]), log=quiet, centre=inp["centre"], **G.SEARCH_II)
    assert r["ok"]
    lv = cap[-1]
    pr = np.flatnonzero(lv["code"] == G.CODE_PROVED)
    X0, X1, Y0, Y1, M0, M1 = (lv[c][pr] for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
    fr = G.frames(G.coeffs(mfl))
    coP = G.coeffs((mfl[0], mfl[1], (M0, M1)))
    T, tu, nrm = G.T_and_tu(coP, fr, tau, X0, X1, Y0, Y1)
    mm = 0.5 * (M0 + M1)
    mc = dict(co=coP, co_c=G.coeffs((mfl[0], mfl[1], mm)), cod=G.coeffs_dm3((mfl[0], mfl[1], (M0, M1))),
              dM=G.Iv(G._down(M0 - mm), G._up(M1 - mm)))
    Ta, _, _ = G.T_mass_centred(mc, fr, tau, X0, X1, Y0, Y1)
    Tlo, Thi = np.maximum(T.lo, Ta.lo), np.minimum(T.hi, Ta.hi)
    assert np.all((Thi < 0) & (tu.lo > 0))
    tv = G.tau_mv(tau, X0, X1, Y0, Y1)
    r0 = np.hypot(0.5 * (X0 + X1), 0.5 * (Y0 + Y1))
    near_s = np.flatnonzero(tv.lo < tau["t0"])
    idx, tags = pick(X0.size, [("T_max", smallest(-Thi, 250)), ("next_to_B0", smallest(r0, 100)),
                               ("sigma0", near_s[rand(near_s.size, 80)]), ("random", rand(X0.size, 200))])
    put("G", X0=X0[idx], X1=X1[idx], Y0=Y0[idx], Y1=Y1[idx], M0=M0[idx], M1=M1[idx], Tlo=Tlo[idx], Thi=Thi[idx],
        tulo=tu.lo[idx], tuhi=tu.hi[idx], nrmhi=nrm.hi[idx], kreq=float(e["kreq"]), tag=tags, nproved=X0.size)
    say(f"G (II'): {X0.size} proved leaves captured, sampled {idx.size} ({time.time() - t:.1f} s)")
    t = time.time()
    cap.clear()
    okI, nI, minQ, _ = G.check_I((mfl[0], mfl[1], (flo, fhi)), tau, inp["L"], log=quiet, **G.SEARCH_I)
    assert okI
    G.check_cover = orig
    for k, lvk in zip((0, 1), cap):
        pr = np.flatnonzero(lvk["code"] == G.CODE_PROVED)
        if not pr.size:
            continue
        X0, X1, Y0, Y1, M0, M1 = (lvk[c][pr] for c in ("X0", "X1", "Y0", "Y1", "M0", "M1"))
        co = G.coeffs((mfl[0], mfl[1], (M0, M1)))
        _, Q = G.evaluate_Q(co, G.frames(co), k, X0, X1, Y0, Y1)
        assert np.all(Q.lo > 0)
        idx, tags = pick(X0.size, [("Q_min", smallest(Q.lo, 200)), ("random", rand(X0.size, 200))])
        put(f"GI|{k}", X0=X0[idx], X1=X1[idx], Y0=Y0[idx], Y1=Y1[idx], M0=M0[idx], M1=M1[idx], Qlo=Q.lo[idx],
            Qhi=Q.hi[idx], tag=tags, nproved=X0.size)
        say(f"G (I) chart {G.NAMES[k]}: {X0.size} proved leaves captured, sampled {idx.size}")
    say(f"G (I) done ({time.time() - t:.1f} s)")


def main():
    stages = sys.argv[1] if len(sys.argv) > 1 else "BCEFG"
    if len(sys.argv) > 2 and sys.argv[2] == "small":
        SCALES.update(B=1, C=1, E=1, F=1, G=1)
    if len(sys.argv) > 3:
        CELLS["II"], CELLS["I"] = int(sys.argv[3]), int(sys.argv[4])
    np.seterr(all="ignore")
    say(f"sampler: numpy {np.__version__}; stages {stages}; output {HERE}/samples_<stage>.npz")
    for s in stages:
        OUT.clear()
        SC[0] = SCALES[s]
        say(f"stage {s}: sample scale {SC[0]}, family root cells {CELLS}")
        {"B": stage_B, "C": stage_C, "E": stage_E, "F": stage_F, "G": stage_G}[s]()
        np.savez_compressed(os.path.join(HERE, f"samples_{s}.npz"), **OUT)
        say(f"stage {s}: {len(OUT)} arrays written")
    say("sampler done")


if __name__ == "__main__":
    main()
