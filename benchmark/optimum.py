"""Optimum of every code of the benchmark of Section 9.4 of the paper whose smaller side has rank
r = min(k, n - k) <= 6, with an explicit optimal circuit that is verified.

For each such code:
  1. The side of smaller rank is taken (S if k <= n - k, otherwise S-perp). D is the set of distinct nonzero columns
     of a generator matrix of this side (its point set, Section 2.2), a the number of nonzero columns, d = |D|.
  2. t = t_min(D) is computed by two separately written programs:
        ../rank6/classify6.exe chain     (it also returns a chain of good moves down to a basis, Lemma 13)
        ../rank6/independent6.exe        (table of lines, plain enumeration of all helper sets)
     The two values have to agree.
  3. B = a + d - 2r + t. By Theorem 1 no circuit has fewer than B CNOT gates.
  4. The chain read backwards is a circuit for the point set D with 2(d - r) + t CNOT gates; repeated columns are
     copied (a - d gates, Lemma 10); the circuit is dualised when the side is S-perp (Lemma 6). The circuit has to
     have exactly B CNOT gates and to prepare the state (forward simulation over GF(2), function verify).
So the optimum of the code is B, certified for each code by its own t_min and its own verified circuit.

Usage: optimum.py [--count=1000000] [--rmin=1] [--rmax=6] [--workers=6] [--block=2500] [--out=run]
Output (in this folder, NAME is the value of --out):
        NAME.jsonl.gz            [idx, family, k, m, r, side, a, d, t_min, optimum] per code
        NAME_circuits.jsonl.gz   {"idx", "h", "cx"}: wires with a Hadamard gate, CNOT gates [control, target]
        NAME_summary.json        totals
--count=N takes the first N codes of the benchmark only. The rows are compared with the file optimum.jsonl.gz of this
folder. Its rows have one more entry, the CNOT count of the best of the five reference circuits of Section 9.4; the
reference circuits need other programs and are not recomputed here.
The two executables are built from the sources in ../rank6 (see README.txt).
"""
import gzip
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import generate  # noqa: E402

CHAIN = str(HERE.parent / "rank6" / "classify6.exe")
SECOND = str(HERE.parent / "rank6" / "independent6.exe")
STORED = HERE / "optimum.jsonl.gz"


# ----------------------------------------------------------------------------- linear algebra over GF(2)
def _reduce(v, piv):
    while v:
        p = v.bit_length() - 1
        if p in piv:
            v ^= piv[p]
        else:
            return v
    return 0


def _echelon(vecs):
    piv = {}
    for v in vecs:
        v = _reduce(v, piv)
        if v:
            piv[v.bit_length() - 1] = v
    return piv


def basis(vecs):
    """a maximal independent subfamily of vecs, in the given order"""
    piv = {}
    out = []
    for v in vecs:
        w = _reduce(v, piv)
        if w:
            piv[w.bit_length() - 1] = w
            out.append(v)
    return out


def columns(gens, n):
    """the n columns of a generator matrix of span(gens), as integers, and its rank"""
    B = basis(gens)
    return [sum(((B[i] >> w) & 1) << i for i in range(len(B))) for w in range(n)], len(B)


def sides(k, m, rows):
    """generators of S (rows of [I_k | A]) and of S-perp (rows of [A^T | I_m])"""
    S = [(1 << i) | (rows[i] << k) for i in range(k)]
    Sp = [sum(((rows[i] >> j) & 1) << i for i in range(k)) | (1 << (k + j)) for j in range(m)]
    return {"S": S, "Sperp": Sp}


def reverse_dual(c, n):
    """Lemma 6: a circuit for S-perp gives one for S with the same number of CNOT gates"""
    h = sorted(set(range(n)) - set(c["h"]))
    return {"h": h, "cx": [[b, a] for a, b in c["cx"]]}


def verify(k, m, rows, circuit):
    """Forward simulation over GF(2): True iff H on the wires circuit["h"] followed by the CNOT gates circuit["cx"]
    prepares the uniform superposition of S = row space of [I_k | A]."""
    n = k + m
    h, cx = circuit["h"], circuit["cx"]
    if len(h) != k or len(set(h)) != k or not all(0 <= q < n for q in h):
        return False
    vecs = [1 << q for q in h]
    for a, b in cx:
        if not (0 <= a < n and 0 <= b < n and a != b):
            return False
        vecs = [v ^ (((v >> a) & 1) << b) for v in vecs]
    target = _echelon(sides(k, m, rows)["S"])
    return len(target) == k and not any(_reduce(v, target) for v in vecs) and len(_echelon(vecs)) == k


# ----------------------------------------------------------------------------- the two programs
def run_tool(cmd, masks):
    """stdout lines of a program fed with one mask per line; None when it fails (exit code, or a missing answer)"""
    out = subprocess.run(cmd, input="\n".join(map(str, masks)) + "\n", stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True)
    lines = out.stdout.splitlines()
    if out.returncode != 0 or len(lines) != len(masks):
        return None
    return lines


def chains(r, masks):
    """mask -> (t, moves, basis values); moves is None when the program reports no chain"""
    lines = run_tool([CHAIN, "chain", str(r)], masks)
    if lines is None:
        return {}
    res = {}
    for line in lines:
        p = line.split()
        m, t = int(p[0]), int(p[1])
        if p[2] != "OK":
            res[m] = (t, None, None)
            continue
        k = int(p[3])
        moves = [(p[4 + 4 * i], int(p[5 + 4 * i]), int(p[6 + 4 * i]), int(p[7 + 4 * i])) for i in range(k)]
        bm = int(p[4 + 4 * k + 1])
        res[m] = (t, moves, [q for q in range(1, 1 << r) if (bm >> q) & 1])
    return res


def second_t(r, masks):
    """mask -> (rank, def, t) from the second implementation"""
    lines = run_tool([SECOND, str(r), "6"], masks)
    if lines is None:
        return {}
    res = {}
    for line in lines:
        m, rk, df, t, wit, hits = line.split()
        res[int(m)] = (int(rk), int(df), int(t))
    return res


def circuit_from_chain(cols, r, moves, start):
    """circuit {"h", "cx"} on the wires of cols: the circuit for the point set on one wire per point, then copies"""
    rep = {}
    for q, c in enumerate(cols):
        if c and c not in rep:
            rep[c] = q
    val = list(start)                       # reduced wire -> current value
    where = {v: j for j, v in enumerate(val)}
    red = []                                # CNOTs between reduced wires
    for kind, x, a, b in reversed(moves):
        if kind == "A":                     # A x y z : a new wire receives CNOTs from the wires holding y and z
            if a not in where or b not in where or x in where or a ^ b != x:
                return None
            j = len(val)
            val.append(x)
            where[x] = j
            red += [(where[a], j), (where[b], j)]
        else:                               # T x u h : CNOT from the wire holding u onto the wire holding h
            if a not in where or b not in where or x in where or a ^ b != x:
                return None
            j = where.pop(b)
            val[j] = x
            where[x] = j
            red.append((where[a], j))
    if sorted(val) != sorted(rep):
        return None
    wire = [rep[v] for v in val]            # reduced wire -> wire of the code
    cx = [[wire[a], wire[b]] for a, b in red]
    for q, c in enumerate(cols):
        if c and q != rep[c]:
            cx.append([rep[c], q])
    return {"h": sorted(wire[j] for j in range(r)), "cx": cx}


def side_data(k, m, rows):
    n = k + m
    side = "S" if k <= m else "Sperp"
    cols, r = columns(sides(k, m, rows)[side], n)
    D = sorted(set(c for c in cols if c))
    return side, cols, r, D


def work(block):
    """rows [idx, family, k, m, r, side, a, d, t, B, status, circuit] for a block of codes"""
    pre = []
    by_r = {}
    for idx, fam, k, m, rows in block:
        side, cols, r, D = side_data(k, m, rows)
        mask = sum(1 << c for c in D)
        pre.append((idx, fam, k, m, rows, side, cols, r, D, mask))
        if r >= 2:
            by_r.setdefault(r, set()).add(mask)
    ch, st = {}, {}
    for r, ms in by_r.items():
        ms = sorted(ms)
        for mk, v in chains(r, ms).items():
            ch[(r, mk)] = v
        for mk, v in second_t(r, ms).items():
            st[(r, mk)] = v
    out = []
    for idx, fam, k, m, rows, side, cols, r, D, mask in pre:
        n = k + m
        a, d = sum(1 for c in cols if c), len(D)
        t = B = -1
        c = None
        if r != min(k, m):
            status = "RANK_DIFFERS"
        elif r == 1:
            t, moves, start, status = 0, [], list(D), None
        elif (r, mask) not in ch or (r, mask) not in st:
            status = "PROGRAM_FAILED"
        else:
            t, moves, start = ch[(r, mask)]
            rk2, df2, t2 = st[(r, mask)]
            status = "NO_CHAIN" if moves is None else "T_DIFFERS" if (t2 != t or rk2 != r) else None
        if status is None:
            B = a + d - 2 * r + t
            c = circuit_from_chain(cols, r, moves, start)
            if c is not None and side == "Sperp":
                c = reverse_dual(c, n)
            if c is None or len(c["cx"]) != B or not verify(k, m, rows, c):
                status, c = "CIRCUIT_FAILED", None
            else:
                status = "ok"
        out.append([idx, fam, k, m, r, side, a, d, t, B, status, c])
    return out


# ----------------------------------------------------------------------------- totals
KEYS = ("codes", "sum_optimum", "sum_reference", "reference_optimal", "reference_above", "reference_cnots_above",
        "reference_below_optimum")


def summarize(rows):
    """totals of rows [idx, family, k, m, r, side, a, d, t, optimum, reference]; reference may be None"""
    tot, by_r, by_fam, by_t = Counter(), {}, {}, Counter()
    for idx, fam, k, m, r, side, a, d, t, B, ref in rows:
        by_t[t] += 1
        for cnt in (tot, by_r.setdefault(r, Counter()), by_fam.setdefault(fam, Counter())):
            cnt["codes"] += 1
            cnt["sum_optimum"] += B
            if ref is not None:
                cnt["with_reference"] += 1
                cnt["sum_reference"] += ref
                cnt["reference_optimal"] += ref == B
                cnt["reference_above"] += ref > B
                cnt["reference_cnots_above"] += max(0, ref - B)
                cnt["reference_below_optimum"] += ref < B           # has to be 0 (Theorem 1)
    keys = KEYS if tot["with_reference"] == tot["codes"] else KEYS[:2]
    return {"totals": {k: tot[k] for k in keys},
            "by_t_min": {str(k): v for k, v in sorted(by_t.items())},
            "by_rank": {str(r): {k: v[k] for k in keys} for r, v in sorted(by_r.items())},
            "by_family": {f: {k: v[k] for k in keys} for f, v in sorted(by_fam.items())}}


def main():
    opts = dict(x[2:].split("=", 1) for x in sys.argv[1:] if x.startswith("--") and "=" in x)
    count = int(opts.get("count", 1000000))
    rmax, rmin = int(opts.get("rmax", 6)), int(opts.get("rmin", 1))
    W, bsize = int(opts.get("workers", 6)), int(opts.get("block", 2500))
    name = opts.get("out", "run")
    for exe in (CHAIN, SECOND):
        if not Path(exe).exists():
            raise SystemExit(f"missing {exe}: build the two programs of ../rank6 first (see README.txt)")
    t0 = time.time()
    items = [code for code in generate.codes(count) if rmin <= min(code[2], code[3]) <= rmax]
    stored = {}
    if STORED.exists():
        with gzip.open(STORED, "rt", encoding="utf8") as f:
            for line in f:
                row = json.loads(line)
                stored[row[0]] = row
    print(f"optimum: first {count} codes of the benchmark, {len(items)} with min(k, m) in {rmin}..{rmax}, "
          f"{W} workers, {len(stored)} stored rows [{time.time() - t0:.0f}s]", flush=True)
    blocks = [items[i:i + bsize] for i in range(0, len(items), bsize)]
    st = Counter()
    good, bad = [], []
    from multiprocessing import Pool
    f_rows, f_circ = HERE / f"{name}.jsonl.gz", HERE / f"{name}_circuits.jsonl.gz"
    with gzip.open(f_circ, "wt", encoding="utf8") as gc, Pool(W) as pool:
        for i, rows in enumerate(pool.imap_unordered(work, blocks), 1):
            for idx, fam, k, m, r, side, a, d, t, B, status, c in rows:
                st["codes"] += 1
                if status != "ok":
                    st["failed"] += 1
                    st[status] += 1
                    if len(bad) < 100:
                        bad.append([idx, k, m, status])
                    print(f"  ERROR {status}: idx {idx} (k={k}, m={m}, r={r})", flush=True)
                    continue
                st["verified"] += 1
                row = [idx, fam, k, m, r, side, a, d, t, B]
                ref = None
                if idx in stored:
                    same = stored[idx][:10] == row
                    st["same_as_stored"] += same
                    st["different_from_stored"] += not same
                    if not same:
                        print(f"  ERROR DIFFERENT: {row} stored {stored[idx]}", flush=True)
                    elif len(stored[idx]) > 10:
                        ref = stored[idx][10]
                else:
                    st["not_stored"] += 1
                good.append(row + [ref])
                gc.write(json.dumps({"idx": idx, "h": c["h"], "cx": c["cx"]}) + "\n")
            if i % 4 == 0 or i == len(blocks):
                print(f"  Status [{time.time() - t0:6.0f}s] block {i}/{len(blocks)}: verified {st['verified']}, failed "
                      f"{st['failed']}, same as stored {st['same_as_stored']}, different "
                      f"{st['different_from_stored']}", flush=True)
    good.sort()
    with gzip.open(f_rows, "wt", encoding="utf8") as g:
        for row in good:
            g.write(json.dumps(row[:10]) + "\n")
    rec = {"count": count, "rmin": rmin, "rmax": rmax, "codes": st["codes"], "verified": st["verified"],
           "failed": st["failed"], "failed_kinds": {k: v for k, v in st.items() if k.isupper()},
           "failed_examples": bad[:20], "same_as_stored": st["same_as_stored"],
           "different_from_stored": st["different_from_stored"], "not_stored": st["not_stored"]}
    rec.update(summarize(good))
    rec["seconds"] = round(time.time() - t0, 1)
    (HERE / f"{name}_summary.json").write_text(json.dumps(rec, indent=1), encoding="utf8")
    print("done optimum " + json.dumps({k: v for k, v in rec.items() if k not in ("by_rank", "by_family")}),
          flush=True)


if __name__ == "__main__":
    main()
