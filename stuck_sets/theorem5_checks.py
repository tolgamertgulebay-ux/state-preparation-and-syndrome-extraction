"""Numerical checks of Section 8 of the paper (Lemma 23, Lemma 24, Lemma 25, Theorem 5). The proofs are on paper; this script
only tests the statements on examples, so that a slip in a proof would show up.

1. Lemma 24 on random line sets of PG(r-1, 2), r = 3 .. 6 (all lines inside a random point set, and arbitrary random
   line sets): with E = dimension of the dependency space and rho(x) = E(L) - E(L minus the lines through x),
       sum_x rho(x) >= 3E + 3 if E >= 1,   >= 3E + 5 if E >= 2.
   The smallest value of sum_x rho(x) - 3E that occurs is reported for E = 1 and for E >= 2.
2. Parity fact on random point sets: the points lying on an odd number of lines of the set sum to zero.
3. Known stuck sets (stuck_search_r7.jsonl, stuck_search_r8.jsonl): stuck (def(D) = 0, def(D - x) >= 1 for every x),
   d = 3r - 3E + sum_x (deg(x) - 2), deg(x) - 2 >= rho(x), odd-degree points sum to zero, and Theorem 5:
   d >= 3r + 4, and d >= 3r + 5 when E >= 1.
Usage: theorem5_checks.py [seed=1] [trials=1500]
Output: theorem5_checks.json; any failure is printed as ERROR.
"""
import json
import random
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rank(vs):
    piv = {}
    for v in vs:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return len(piv)


def all_lines(r):
    N = 1 << r
    return [(x, y, x ^ y) for x in range(1, N) for y in range(x + 1, N) if (x ^ y) > y]


def lines_in(D):
    S = set(D)
    return [(x, y, x ^ y) for x in S for y in S if x < y and (x ^ y) > y and (x ^ y) in S]


def excess(lines):
    pts = sorted({p for l in lines for p in l})
    idx = {p: i for i, p in enumerate(pts)}
    return len(lines) - rank([(1 << idx[a]) | (1 << idx[b]) | (1 << idx[c]) for a, b, c in lines])


def rho(lines, x, E):
    return E - excess([l for l in lines if x not in l])


def deficiency(D, r):
    D = sorted(D)
    idx = {p: i for i, p in enumerate(D)}
    L = lines_in(D)
    return len(D) - rank(D) - rank([(1 << idx[a]) | (1 << idx[b]) | (1 << idx[c]) for a, b, c in L])


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    trials = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
    rng = random.Random(seed)
    t0 = time.time()
    bad = []
    # 1. Lemma 24
    st = Counter()
    low = {"E=1": None, "E>=2": None}
    for r in (3, 4, 5, 6):
        L = all_lines(r)
        N = 1 << r
        for trial in range(trials if r < 6 else trials // 3):
            if trial % 2 == 0:
                D = set(rng.sample(range(1, N), rng.randint(6, N - 1)))
                lines = [l for l in L if l[0] in D and l[1] in D and l[2] in D]
            else:
                lines = rng.sample(L, rng.randint(4, min(len(L), 40)))
            if not lines:
                continue
            E = excess(lines)
            st["line_sets"] += 1
            if E == 0:
                st["E=0"] += 1
                continue
            tot = sum(rho(lines, x, E) for x in sorted({p for l in lines for p in l}))
            key = "E=1" if E == 1 else "E>=2"
            st[key] += 1
            slack = tot - 3 * E
            low[key] = slack if low[key] is None else min(low[key], slack)
            if slack < (3 if E == 1 else 5):
                bad.append(["lemma_24", E, tot, lines])
    # 2. parity
    par = 0
    for trial in range(2000):
        r = rng.choice((4, 5, 6))
        N = 1 << r
        D = rng.sample(range(1, N), rng.randint(5, N - 1))
        deg = Counter(p for l in lines_in(D) for p in l)
        s = 0
        for p, v in deg.items():
            if v & 1:
                s ^= p
        par += 1
        if s:
            bad.append(["parity", sorted(D)])
    # 3. known stuck sets
    known = []
    sources = []
    for name in ("stuck_search_r7.jsonl", "stuck_search_r8.jsonl"):
        p = HERE / name
        if not p.exists():
            continue
        for line in open(p, encoding="utf8"):
            if line.strip():
                x = json.loads(line)
                sources.append((name, x["r"], sorted(x["D"])))
    for name, r, D in sources:
        if True:
            d = len(D)
            L = lines_in(D)
            E = excess(L)
            deg = Counter(p for l in L for p in l)
            stuck = (rank(D) == r and deficiency(D, r) == 0
                     and all(deficiency([p for p in D if p != y], r) >= 1 and rank([p for p in D if p != y]) == r
                             for y in D))
            rhos = {y: rho(L, y, E) for y in D}
            odd = 0
            for y in D:
                if deg[y] & 1:
                    odd ^= y
            rec = {"file": name, "r": r, "d": d, "E": E, "lines": len(L), "stuck": stuck,
                   "count_identity": d == 3 * r - 3 * E + sum(deg[y] - 2 for y in D),
                   "local": all(deg[y] - 2 >= rhos[y] for y in D), "parity": odd == 0,
                   "theorem_5": d >= 3 * r + 4 + (1 if E >= 1 else 0), "d_minus_3r": d - 3 * r}
            known.append(rec)
            if not all(rec[k] for k in ("stuck", "count_identity", "local", "parity", "theorem_5")):
                bad.append(["known", rec])
    out = {"seed": seed, "lemma_24": {"sets": dict(st), "smallest_sum_rho_minus_3E": low},
           "parity_sets": par, "known_stuck_sets": known, "failures": len(bad), "failure_examples": bad[:10],
           "seconds": round(time.time() - t0, 1)}
    (HERE / "theorem5_checks.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    for b in bad[:10]:
        print("ERROR", b)
    print("done theorem5_checks " + json.dumps({k: v for k, v in out.items() if k not in ("known_stuck_sets",
                                                                                         "failure_examples")}))
    print("known stuck sets (r, d, E, d - 3r): " + ", ".join(
        f"({k['r']}, {k['d']}, {k['E']}, {k['d_minus_3r']})" for k in known))


if __name__ == "__main__":
    main()
