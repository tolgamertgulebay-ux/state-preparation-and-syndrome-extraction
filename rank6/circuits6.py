"""Explicit optimal circuits for the classes of a classes6.py classification, checked with stim (Section 6.2 of the paper).

For every class D (spanning, rank R) "classify6.exe chain" gives a chain of good moves down to a basis. Read backwards
it is a circuit on d = |D| wires: H on R wires, then
  A x y z   a new wire (starts in |0>) receives CNOTs from the wires holding y and z, its value becomes x = y + z
  T x u h   CNOT from the wire holding u onto the wire holding h, whose value becomes x = h + u
This script builds the circuit and checks, for every class,
  1. the number of CNOTs is 2(d - R) + t                                   (t = t_min(D) as computed by the tool),
  2. the final wire values are exactly the points of D, each once,
  3. stim: the circuit prepares the CSS state whose X-generator matrix has the points of D as columns
     (every X-stabilizer and every Z-stabilizer has expectation +1; canonical stabilizers compared).
Together with the lower bound (Theorem 1) and the exactness of t this certifies opt = 2(d - R) + t for the reduced state.

Usage: circuits6.py classes R T [PER_LEVEL=0] [SEED=1] [W=4]      classes of the list (PER_LEVEL = 0: all of them)
       circuits6.py zero R COUNT SEED DMIN DMAX [W=4]          uniform random d-subsets with def = 0 (t_min = 0),
                                                                   which no list holds: circuits with 2(d - R) CNOTs
Output: family_r<R>_T<T>_circuits.json / family_r<R>_zero_circuits.json (appended runs), a few circuits in ..._circuits_sample.jsonl
"""
import json
import random
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "stuck_sets"))
from stuck_search import stim_ok  # noqa: E402

EXE = str(HERE / "classify6.exe")


def kernel(rows, n):
    """basis of {v : <v, row> = 0 for every row} over GF(2); rows are ints with bit q = wire q"""
    rows = [x for x in rows]
    piv = []
    r = 0
    for q in range(n):
        p = next((i for i in range(r, len(rows)) if (rows[i] >> q) & 1), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(len(rows)):
            if i != r and (rows[i] >> q) & 1:
                rows[i] ^= rows[r]
        piv.append(q)
        r += 1
    free = [q for q in range(n) if q not in piv]
    out = []
    for f in free:
        v = 1 << f
        for i, q in enumerate(piv):
            if (rows[i] >> f) & 1:
                v |= 1 << q
        out.append(v)
    return out, r


def build(R, mask, t, moves, basis_mask):
    """circuit from the chain; returns (ok, reason, n, basis wires, cnots)"""
    D = [p for p in range(1, 1 << R) if (mask >> p) & 1]
    d = len(D)
    val = [p for p in range(1, 1 << R) if (basis_mask >> p) & 1]
    if len(val) != R:
        return False, "basis size", 0, [], []
    basis_q = list(range(R))
    where = {v: q for q, v in enumerate(val)}
    cnots = []
    for kind, x, a, b in reversed(moves):
        if kind == "A":
            if a not in where or b not in where or x in where or a ^ b != x:
                return False, "bad A move", 0, [], []
            q = len(val)
            val.append(x)
            where[x] = q
            cnots += [(where[a], q), (where[b], q)]
        else:
            u, h = a, b
            if u not in where or h not in where or x in where or h ^ u != x:
                return False, "bad T move", 0, [], []
            q = where.pop(h)
            val[q] = x
            where[x] = q
            cnots.append((where[u], q))
    if sorted(val) != D:
        return False, "final values differ from D", 0, [], []
    if len(cnots) != 2 * (d - R) + t:
        return False, f"{len(cnots)} CNOTs, expected {2 * (d - R) + t}", 0, [], []
    n = d
    G = [sum(1 << q for q in range(n) if (val[q] >> j) & 1) for j in range(R)]
    H, rk = kernel(G, n)
    if rk != R or len(H) != n - R:
        return False, "rank of G", 0, [], []
    if not stim_ok(n, basis_q, cnots, G, H):
        return False, "stim: stabilizers differ", 0, [], []
    return True, "", n, basis_q, cnots


def _block(a):
    R, masks, want_t, keep = a
    out = subprocess.run([EXE, "chain", str(R)], input="\n".join(map(str, masks)) + "\n", stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True)
    if out.returncode != 0:
        return {"error": f"exit code {out.returncode}"}
    st = Counter()
    bad = []
    sample = []
    seen = 0
    for line in out.stdout.splitlines():
        p = line.split()
        m, t = int(p[0]), int(p[1])
        seen += 1
        d = bin(m).count("1")
        if want_t is not None and t != want_t:
            bad.append([m, f"t = {t}, expected {want_t}"])
            continue
        if p[2] != "OK":
            bad.append([m, " ".join(p[2:])])
            continue
        k = int(p[3])
        moves = [(p[4 + 4 * i], int(p[5 + 4 * i]), int(p[6 + 4 * i]), int(p[7 + 4 * i])) for i in range(k)]
        basis_mask = int(p[4 + 4 * k + 1])
        ok, why, n, basis_q, cnots = build(R, m, t, moves, basis_mask)
        if not ok:
            bad.append([m, why])
            continue
        st["verified"] += 1
        st[f"t{t}"] += 1
        st["cnots"] += len(cnots)
        st[f"d{d}"] += 1
        if len(sample) < keep:
            sample.append({"mask": m, "d": d, "t": t, "n": n, "h": basis_q, "cx": cnots})
    if seen != len(masks):
        bad.append([0, f"{len(masks) - seen} sets without an answer"])
    return {"st": dict(st), "bad": bad, "sample": sample}


def blocks(seq, size):
    return [seq[i:i + size] for i in range(0, len(seq), size)]


def append_json(path, rec):
    old = json.loads(path.read_text(encoding="utf8")) if path.exists() else []
    old.append(rec)
    path.write_text(json.dumps(old, indent=1), encoding="utf8")


def _zero_block(a):
    """uniform random d-subsets, those with t_min = 0 kept (classify6.exe filter R 1), then the same circuit check"""
    R, d, count, seed = a
    rng = random.Random(seed)
    N = (1 << R) - 1
    masks = []
    for _ in range(count):
        m = 0
        for p in rng.sample(range(1, N + 1), d):
            m |= 1 << p
        masks.append(m)
    out = subprocess.run([EXE, "filter", str(R), "1"], input="\n".join(map(str, masks)) + "\n", stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True)
    keep = []
    for line in out.stdout.splitlines():
        m, rk, df, t = line.split()
        if int(rk) == R and int(t) == 0:
            keep.append(int(m))
    res = _block((R, keep, 0, 1)) if keep else {"st": {}, "bad": [], "sample": []}
    res["drawn"] = count
    res["d"] = d
    return res


def main():
    mode, R = sys.argv[1], int(sys.argv[2])
    t0 = time.time()
    from multiprocessing import Pool
    tot = Counter()
    bad = []
    sample = []
    if mode == "classes":
        T = int(sys.argv[3])
        per_level = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
        W = int(sys.argv[6]) if len(sys.argv) > 6 else 4
        rng = random.Random(seed)
        masks = []
        for d in range(R + 1, 1 << R):
            f = HERE / f"family_r{R}_T{T}_d{d}.txt"
            if not f.exists():
                break
            v = [int(x) for x in f.read_text(encoding="utf8").split()]
            masks += v if not per_level or len(v) <= per_level else rng.sample(v, per_level)
        bl = blocks(masks, 250)
        with Pool(W) as pool:
            for i, res in enumerate(pool.imap_unordered(_block, [(R, b, None, 1) for b in bl]), 1):
                if "error" in res:
                    bad.append([0, res["error"]])
                    print(f"  ERROR: {res['error']}", flush=True)
                    continue
                tot.update(res["st"])
                for m, why in res["bad"]:
                    bad.append([m, why])
                    print(f"  ERROR no circuit: mask {m}: {why}", flush=True)
                if len(sample) < 400:
                    sample += res["sample"]
                if i % 400 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] circuits r={R} T={T}: block {i}/{len(bl)}, verified "
                          f"{tot['verified']}, failed {len(bad)}", flush=True)
        rec = {"mode": mode, "r": R, "T": T, "per_level": per_level, "seed": seed, "classes": len(masks),
               "verified": tot["verified"], "failed": len(bad), "failed_masks": bad[:50], "cnots_total": tot["cnots"],
               "by_t": {k[1:]: v for k, v in sorted(tot.items()) if k[0] == "t"},
               "by_d": {k[1:]: v for k, v in sorted(tot.items(), key=lambda kv: (len(kv[0]), kv[0])) if k[0] == "d"},
               "seconds": round(time.time() - t0, 1)}
        stem = f"family_r{R}_T{T}"
    elif mode == "zero":
        count, seed, dmin, dmax = (int(x) for x in sys.argv[3:7])
        W = int(sys.argv[7]) if len(sys.argv) > 7 else 4
        per = 500
        jobs = [(R, d, min(per, count - i), seed * 1000003 + d * 7919 + i) for d in range(dmin, dmax + 1)
                for i in range(0, count, per)]
        by_d = {}
        with Pool(W) as pool:
            for i, res in enumerate(pool.imap_unordered(_zero_block, jobs), 1):
                e = by_d.setdefault(res["d"], [0, 0])
                e[0] += res["drawn"]
                e[1] += res["st"].get("verified", 0)
                tot.update(res["st"])
                for m, why in res["bad"]:
                    bad.append([m, why])
                    print(f"  ERROR no circuit (set with t_min = 0): mask {m}: {why}", flush=True)
                if len(sample) < 100:
                    sample += res["sample"]
                if i % 200 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] circuits zero r={R}: job {i}/{len(jobs)}, verified "
                          f"{tot['verified']}, failed {len(bad)}", flush=True)
        rec = {"mode": mode, "r": R, "count_per_size": count, "seed": seed, "dmin": dmin, "dmax": dmax,
               "verified": tot["verified"], "failed": len(bad), "failed_masks": bad[:50], "cnots_total": tot["cnots"],
               "by_d": {str(d): v for d, v in sorted(by_d.items())}, "seconds": round(time.time() - t0, 1)}
        stem = f"family_r{R}_zero"
    else:
        raise SystemExit("mode?")
    append_json(HERE / f"{stem}_circuits.json", rec)
    with open(HERE / f"{stem}_circuits_sample.jsonl", "w", encoding="utf8") as f:
        for x in sample[:400]:
            f.write(json.dumps(x) + "\n")
    print("done circuits " + json.dumps({k: v for k, v in rec.items() if k not in ("by_d", "failed_masks")}), flush=True)


if __name__ == "__main__":
    main()
