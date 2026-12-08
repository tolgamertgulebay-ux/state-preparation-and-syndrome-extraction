"""Complete classification, up to GL(R,2), of the spanning point sets D of PG(R-1,2) with t_min(D) >= T (Section 6.2 of the paper).

Why the search is finite and complete: for x on a line of D, t_min(D - x) >= t_min(D) (Lemma 12(a)). So the family
F_T = {D spanning : t_min(D) >= T} is closed under deleting on-line points, and every member is reached from a
line-free set (a cap) of F_T by adding on-line points one at a time without leaving F_T.
  caps     every cap of PG(R-1,2) up to GL(R,2), breadth first by size (subsets of caps are caps)
  classes   level d = spanning caps of size d with t_min >= T, plus every D + x (x on a line of D + x, t_min >= T) for D
          of level d - 1; classes are separated by a canonical form
  summary    exact t_min, def and automorphism group size of every class; orbit totals (= number of subsets) per t and d
  stuck  every def-0 set D + x (D a class with a one-point helper x) is tested for a removable point; a set without
          one is a "stuck" set (Section 5.3). No hit = every def-0 set of rank R is constructible (Lemma 16(c)).
  moves   exact brute-force search of a good move (Section 4.3) for every class with t_min >= TMIN
  selftest  self-test of the canonical form (invariance under random elements of GL(R,2))

Canonical form: BLISS (igraph) canonical labelling of the point-hyperplane incidence graph of PG(R-1,2) with the points
of D coloured; with points and hyperplanes coloured apart its automorphism group is GL(R,2).
Duplicate saving: classify6.exe emits D + x only when x has the least GL-invariant key among the on-line points of D + x.
Every class C has such a point x0, C - x0 is in F_T and (by induction) its class is in the previous level, so C is found.

Usage: classes6.py caps R [W] | classes R T [W] | summary R T [W] | stuck R T [W] | moves R T TMIN [W] | selftest R
       classes6.py compare R T OTHER_SUFFIX [W]   (compare with a run made under CLASSIFY6_SUFFIX=OTHER_SUFFIX)
Files: caps_r<R>.txt ("size rank mask"), family_r<R>_T<T>_d<d>.txt (one mask per line), family_r<R>_T<T>.jsonl,
       family_r<R>_T<T>_summary.json, family_r<R>_T<T>_stuck.json, family_r<R>_T<T>_moves.jsonl / _moves.json
"""
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
# CLASSIFY6_EXE / CLASSIFY6_SUFFIX: another build of the tool and a suffix for the output files (independent re-runs)
EXE = str(HERE / os.environ.get("CLASSIFY6_EXE", "classify6.exe"))
SUFFIX = os.environ.get("CLASSIFY6_SUFFIX", "")

_G = None
_E = None
_N = None
_R = None


def setup(R):
    global _G, _E, _N, _R
    import igraph
    import numpy as np
    _R = R
    _N = N = (1 << R) - 1
    par = [bin(i).count("1") & 1 for i in range(1 << R)]
    edges = [(p - 1, N + f - 1) for p in range(1, N + 1) for f in range(1, N + 1) if par[p & f] == 0]
    _G = igraph.Graph(n=2 * N, edges=edges)
    _E = np.array(edges, dtype=np.int64)


def colours(mask):
    col = [1] * _N + [2] * _N
    m = mask >> 1
    p = 0
    while m:
        if m & 1:
            col[p] = 0
        m >>= 1
        p += 1
    return col


def cert(mask):
    """canonical certificate of the set (16 bytes); igraph returns labelling[new] = old, hence the inversion"""
    import numpy as np
    perm = _G.canonical_permutation(color=colours(mask))
    inv = np.empty(2 * _N, dtype=np.int64)
    inv[np.array(perm, dtype=np.int64)] = np.arange(2 * _N, dtype=np.int64)
    Q = inv[_E]
    code = np.sort(Q[:, 0] * 128 + Q[:, 1]).astype(np.uint16)
    return hashlib.blake2b(code.tobytes(), digest_size=16).digest()


def aut_size(mask):
    return int(_G.count_automorphisms(color=colours(mask)))


def run_exe(args, masks):
    out = subprocess.run([EXE] + [str(a) for a in args], input="\n".join(map(str, masks)) + "\n",
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if out.returncode != 0:
        raise RuntimeError(f"classify6.exe {args}: exit code {out.returncode} {out.stderr[:200]}")
    return out.stdout


def _children_block(a):
    args, masks = a
    kids = set(int(x) for x in run_exe(args, masks).split())
    res = {}
    for m in kids:
        c = cert(m)
        if c not in res or m < res[c]:
            res[c] = m
    return list(res.items()), len(kids)


def _cert_block(masks):
    return [cert(m) for m in masks]


def _aut_block(masks):
    return [(m, aut_size(m)) for m in masks]


def _exe_block(a):
    args, masks = a
    return run_exe(args, masks)


def blocks(seq, size):
    return [seq[i:i + size] for i in range(0, len(seq), size)]


def rank_of(mask, R):
    basis = [0] * R
    rk = 0
    p = 1
    m = mask >> 1
    while m:
        if m & 1:
            v = p
            for b in range(R - 1, -1, -1):
                if not (v >> b) & 1:
                    continue
                if not basis[b]:
                    basis[b] = v
                    rk += 1
                    break
                v ^= basis[b]
        m >>= 1
        p += 1
    return rk


def gl_order(R):
    g = 1
    for i in range(R):
        g *= (1 << R) - (1 << i)
    return g


def level_file(R, T, d):
    return HERE / f"family_r{R}_T{T}{SUFFIX}_d{d}.txt"


def write_atomic(path, text):
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(text, encoding="utf8")
    os.replace(tmp, path)


def read_levels(R, T):
    out = {}
    for d in range(R + 1, (1 << R)):
        f = level_file(R, T, d)
        if not f.exists():
            break
        out[d] = [int(x) for x in f.read_text(encoding="utf8").split()]
    return out


def main():
    mode = sys.argv[1]
    R = int(sys.argv[2])
    N = (1 << R) - 1
    t0 = time.time()
    from multiprocessing import Pool

    if mode == "selftest":
        import random
        setup(R)
        rng = random.Random(5)
        bad = tot = 0
        ts = []
        for d in range(R, min(N, 40) + 1, 3):
            for _ in range(20):
                D = rng.sample(range(1, N + 1), d)
                while True:
                    cols = [rng.randrange(1, N + 1) for _ in range(R)]
                    if rank_of(sum(1 << c for c in set(cols)), R) == R and len(set(cols)) == R:
                        break
                img = []
                for p in D:
                    q = 0
                    for i in range(R):
                        if (p >> i) & 1:
                            q ^= cols[i]
                    img.append(q)
                m1, m2 = sum(1 << p for p in D), sum(1 << p for p in img)
                t1 = time.time()
                c1 = cert(m1)
                ts.append(time.time() - t1)
                tot += 1
                bad += c1 != cert(m2) or aut_size(m1) != aut_size(m2)
        print(f"selftest r={R}: {tot} sets, invariance failures {bad}, canonical form {1e3 * sum(ts) / len(ts):.2f} ms on average")
        return

    if mode == "caps":
        W = int(sys.argv[3]) if len(sys.argv) > 3 else 4
        cur = [2]  # the single point {1}
        rows = [(1, 1, 2)]
        with Pool(W, initializer=setup, initargs=(R,)) as pool:
            s = 1
            while cur:
                nxt = {}
                gen = 0
                for items, n in pool.imap_unordered(_children_block, [(["capchildren", R], b) for b in blocks(cur, 200)]):
                    gen += n
                    for c, m in items:
                        if c not in nxt or m < nxt[c]:
                            nxt[c] = m
                s += 1
                cur = sorted(nxt.values())
                rows += [(s, rank_of(m, R), m) for m in cur]
                if cur:
                    print(f"  Status [{time.time() - t0:6.0f}s] caps r={R} size {s}: {len(cur)} classes (generated {gen}), "
                          f"spanning {sum(1 for m in cur if rank_of(m, R) == R)}", flush=True)
        write_atomic(HERE / f"caps_r{R}.txt", "".join(f"{s} {rk} {m}\n" for s, rk, m in rows))
        print(f"done caps r={R}: {len(rows)} classes, largest size {max(r[0] for r in rows)}, {time.time() - t0:.0f} s", flush=True)
        return

    T = int(sys.argv[3])
    if mode == "classes":
        W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
        caps = [x.split() for x in (HERE / f"caps_r{R}.txt").read_text(encoding="utf8").splitlines() if x.strip()]
        span_caps = [int(m) for s, rk, m in caps if int(rk) == R and int(s) > R]
        roots = {}
        for line in run_exe(["filter", R, T], span_caps).splitlines():
            m, rk, df, t = line.split()
            if int(t) >= T:
                roots.setdefault(bin(int(m)).count("1"), []).append(int(m))
        max_root = max(roots) if roots else 0
        print(f"roots (spanning caps with t_min >= {T}): {sum(len(v) for v in roots.values())} classes, "
              f"sizes {min(roots) if roots else '-'}..{max_root}", flush=True)
        done = read_levels(R, T)
        total = sum(len(v) for v in done.values())
        d = max(done) + 1 if done else R + 1
        prev = done.get(d - 1, [])
        if done:
            print(f"resuming: {len(done)} levels present (d <= {d - 1}), {total} classes", flush=True)
        with Pool(W, initializer=setup, initargs=(R,)) as pool:
            while d <= N and (prev or d <= max_root):
                cur = {}
                gen = 0
                bl = blocks(prev, 500 if T == 1 else 100)
                for i, (items, n) in enumerate(pool.imap_unordered(_children_block, [(["children", R, T], b) for b in bl]), 1):
                    gen += n
                    for c, m in items:
                        if c not in cur or m < cur[c]:
                            cur[c] = m
                    if i % 100 == 0:
                        print(f"    [{time.time() - t0:6.0f}s] d={d}: block {i}/{len(bl)}, classes {len(cur)}", flush=True)
                level = sorted(set(cur.values()) | set(roots.get(d, [])))
                write_atomic(level_file(R, T, d), "".join(f"{m}\n" for m in level))
                total += len(level)
                print(f"  Status [{time.time() - t0:6.0f}s] r={R} T={T} d={d}: {len(level)} classes (roots {len(roots.get(d, []))}, "
                      f"children {len(cur)}, generated {gen}); total {total}", flush=True)
                prev = level
                d += 1
        if d <= N:
            write_atomic(level_file(R, T, d), "")
        print(f"done classes r={R} T={T}: {total} classes, last nonempty level d={d - 1}, {time.time() - t0:.0f} s", flush=True)
        return

    levels = read_levels(R, T)
    allm = [m for d in sorted(levels) for m in levels[d]]
    if mode == "compare":
        # the same classification from another run (file suffix given): the two lists must hold the same classes
        global SUFFIX
        other = sys.argv[4]
        W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
        keep, SUFFIX = SUFFIX, other
        theirs = [m for d, v in sorted(read_levels(R, T).items()) for m in v]
        SUFFIX = keep
        with Pool(W, initializer=setup, initargs=(R,)) as pool:
            c1 = set(c for res in pool.imap_unordered(_cert_block, blocks(allm, 500)) for c in res)
            c2 = set(c for res in pool.imap_unordered(_cert_block, blocks(theirs, 500)) for c in res)
        print(f"done compare r={R} T={T}: '{SUFFIX}' {len(allm)} classes ({len(c1)} distinct), '{other}' {len(theirs)} classes "
              f"({len(c2)} distinct), common {len(c1 & c2)}, in one list only {len(c1 ^ c2)}", flush=True)
        return
    if mode == "summary":
        W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
        G = gl_order(R)
        info = {}
        with Pool(W, initializer=setup, initargs=(R,)) as pool:
            for out in pool.imap_unordered(_exe_block, [(["filter", R, 6], b) for b in blocks(allm, 2000)]):
                for line in out.splitlines():
                    m, rk, df, t = line.split()
                    info[int(m)] = [int(df), int(t)]
            for res in pool.imap_unordered(_aut_block, blocks(allm, 2000)):
                for m, a in res:
                    info[m].append(a)
        by = {}
        with open(HERE / f"family_r{R}_T{T}{SUFFIX}.jsonl", "w", encoding="utf8") as f:
            for m in allm:
                df, t, a = info[m]
                d = bin(m).count("1")
                f.write(json.dumps({"d": d, "mask": m, "def": df, "t": t, "aut": a}) + "\n")
                b = by.setdefault(str(t), {"classes": 0, "subsets": 0, "by_d": {}})
                b["classes"] += 1
                b["subsets"] += G // a
                e = b["by_d"].setdefault(str(d), [0, 0])
                e[0] += 1
                e[1] += G // a
        res = {"r": R, "T": T, "classes": len(allm), "gl_order": G, "by_t": by, "seconds": round(time.time() - t0, 1)}
        write_atomic(HERE / f"family_r{R}_T{T}{SUFFIX}_summary.json", json.dumps(res, indent=1))
        print("done summary " + json.dumps({"r": R, "T": T, "classes": len(allm),
                                           "by_t": {t: [b["classes"], b["subsets"]] for t, b in sorted(by.items())}}), flush=True)
        return

    if mode == "stuck":
        W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
        tot = Counter()
        hits = []
        bl = blocks(allm, 2000)
        with Pool(W) as pool:
            for i, out in enumerate(pool.imap_unordered(_exe_block, [(["stuck", R], b) for b in bl]), 1):
                for line in out.splitlines():
                    p = line.split()
                    if p[0] == "STUCK":
                        hits.append([int(p[1]), int(p[2])])
                        print(f"  STUCK set: D = {p[1]} + point {p[2]}", flush=True)
                    elif p[0] == "summary":
                        for k, v in zip(p[1::2], p[2::2]):
                            tot[k] += int(v)
                if i % 100 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] stuck r={R}: block {i}/{len(bl)}, {dict(tot)}", flush=True)
        res = {"r": R, "T": T, "classes": len(allm), "totals": dict(tot), "hits": hits, "seconds": round(time.time() - t0, 1)}
        write_atomic(HERE / f"family_r{R}_T{T}{SUFFIX}_stuck.json", json.dumps(res, indent=1))
        print("done stuck " + json.dumps({k: v for k, v in res.items() if k != "hits"}) + f" hits {len(hits)}", flush=True)
        return

    if mode == "moves":
        tmin = int(sys.argv[4])
        W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
        rows = [json.loads(x) for x in open(HERE / f"family_r{R}_T{T}{SUFFIX}.jsonl", encoding="utf8") if x.strip()]
        todo = [x["mask"] for x in rows if x["t"] >= tmin]
        tfile = {x["mask"]: x["t"] for x in rows}
        st = Counter()
        # one tool start costs seconds on a loaded machine, a t = 1 class about a millisecond: large blocks for T < 3
        bl = blocks(todo, 20 if tmin >= 3 else 200 if tmin == 2 else 2000)
        with open(HERE / f"family_r{R}_T{T}{SUFFIX}_moves.jsonl", "w", encoding="utf8") as f, Pool(W) as pool:
            for i, out in enumerate(pool.imap_unordered(_exe_block, [(["moves", R, 7], b) for b in bl]), 1):
                for line in out.splitlines():
                    p = line.split()
                    m, t, kind = int(p[0]), int(p[1]), p[2]
                    rec = {"mask": m, "d": bin(m).count("1"), "t": t, "move": kind, "args": [int(x) for x in p[3:]]}
                    if t != tfile[m]:
                        rec["move"] = kind = "T_MISMATCH"
                    f.write(json.dumps(rec) + "\n")
                    st[f"t{t}_{kind}"] += 1
                    if kind not in ("A", "T"):
                        print(f"  {kind}: mask {m} d={rec['d']} t={t}", flush=True)
                if i % 50 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] moves r={R}: block {i}/{len(bl)}, {dict(sorted(st.items()))}", flush=True)
        res = {"r": R, "T": T, "tmin": tmin, "classes": len(todo), "status": dict(sorted(st.items())), "seconds": round(time.time() - t0, 1)}
        write_atomic(HERE / f"family_r{R}_T{T}{SUFFIX}_moves.json", json.dumps(res, indent=1))
        print("done moves " + json.dumps(res), flush=True)
        return


if __name__ == "__main__":
    main()
