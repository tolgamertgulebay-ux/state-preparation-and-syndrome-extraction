"""Exact lazy SAT search (CaDiCaL via python-sat) for the configurations of Proposition 21 of the paper at rank r (Section 6.4).

Pure CNF encoding with complete symmetry breaking:
  * y_l <-> x_a & x_b & x_c (lines are induced); "x_p -> at least 2 lines through p" as one clause per line through p
    (drop any one line, another one must remain); sum(y) + sum(not x) = (2^r - 1) - r (i.e. |L| = d - r) by a totalizer.
  * d range: d >= 3r + 4 (Theorem 5) and d <= dmax, where dmax is the largest d with
    (C(d,2) - (2^(r-1) - 1)(2^r - 1 - d)) / 3 <= d - r. Proof: every pair of points of D spans one line; a line with
    all three points in D carries 3 pairs, a line with exactly two carries 1 pair and is counted once by its unique
    outside point, which lies on 2^(r-1) - 1 lines. So |L| >= (C(d,2) - (2^(r-1) - 1)(#outside)) / 3.
  * Symmetry breaking (every solution has an image under GL(r, 2) satisfying it): the sum of all lines is a non-zero
    dependency of weight >= 4 (weight 3 would be a line, i.e. a dependency among the lines), so >= 4 points have odd
    degree, hence degree >= 3. Map such a point p to e1 and three of its lines {p, a_i, p + a_i} to {e1, e_i, e1 + e_i}
    (i = 2, 3, 4): p, a1, a2, a3 are independent, since otherwise the third line lies in the plane <p, a1, a2> and all
    seven points of that plane are in D, giving dependent lines. D spans, so two more points of D extend this to a
    basis; map them to e5, ..., e_r.
  * Pasch bans, once per (plane, missing point).
  * Parity: o_p = XOR of the lines through p (Tseitin chain); sum(o_p) >= 4 and o_e1 = 1 (e1 was chosen among the
    >= 4 odd-degree points). This alone removes every model whose lines sum to 0.
  * Lazy part: for a model D, a basis of the dependencies among its lines is reduced greedily (symmetric differences)
    to small point supports, and each support S gives the clause "not all points of S in D" (valid for every superset
    because lines are induced).
A model whose lines are independent satisfies the criterion; it is re-checked by stuck_search.verify (S-perp witness,
stim circuit). UNSAT means: no configuration of this kind at rank r (other kinds of counterexample are not ruled out).
Usage: stuck_sat.py r [d_exact (0 = whole range)] [max_hits]
Output: stuck_sat_r<r>.jsonl (hits and the final status), stuck_search_log.txt (progress).
"""
import json
import sys
import time
from math import comb
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stuck_search as ea  # noqa: E402


def d_upper(r):
    N = (1 << r) - 1
    best = None
    for d in range(1, N + 1):
        if (comb(d, 2) - ((1 << (r - 1)) - 1) * (N - d)) / 3 <= d - r:
            best = d
    return best


def planes(r):
    """all 2-dim subspaces as frozensets of their 7 points"""
    N = 1 << r
    seen = set()
    out = []
    for a in range(1, N):
        for b in range(a + 1, N):
            ab = a ^ b
            if ab < b:
                continue
            for c in range(1, N):
                P = frozenset((a, b, ab, c, a ^ c, b ^ c, ab ^ c))
                if c not in (a, b, ab) and P not in seen:
                    seen.add(P)
                    out.append(P)
    return out


def dependencies(D):
    """basis of the dependencies among the lines of D, each as a list of lines, greedily reduced"""
    T = ea.triangles_of(D)
    idx = {p: j for j, p in enumerate(sorted(D))}
    piv = {}
    kern = []
    for li, (a, b, c) in enumerate(T):
        v = (1 << idx[a]) | (1 << idx[b]) | (1 << idx[c])
        cb = 1 << li
        while v:
            h = v.bit_length() - 1
            if h in piv:
                pv, pc = piv[h]
                v ^= pv
                cb ^= pc
            else:
                piv[h] = (v, cb)
                break
        if not v:
            kern.append(cb)

    def support(cb):
        s = 0
        q = cb
        while q:
            low = q & -q
            a, b, c = T[low.bit_length() - 1]
            s |= (1 << idx[a]) | (1 << idx[b]) | (1 << idx[c])
            q ^= low
        return s

    sup = [bin(support(k)).count("1") for k in kern]
    improved = True
    while improved:
        improved = False
        for i in range(len(kern)):
            for j in range(len(kern)):
                if i == j:
                    continue
                cand = kern[i] ^ kern[j]
                if not cand:
                    continue
                w = bin(support(cand)).count("1")
                if w < sup[i]:
                    kern[i], sup[i] = cand, w
                    improved = True
    pts = sorted(D)
    out = []
    for k in kern:
        s = support(k)
        out.append([pts[j] for j in range(len(pts)) if (s >> j) & 1])
    return T, out


def build(r, d_exact=0, parity=True, sym=True, slack=0, pasch=True, dmin_override=None):
    """CNF of the static part; returns (clauses, points, lines, dmin, dmax, number of Pasch bans)"""
    N = 1 << r
    pts = list(range(1, N))
    L, through = ea.all_lines(r)
    Y = lambda i: N + i  # noqa: E731
    top = N + len(L) - 1
    cls = []
    for i, (a, b, c) in enumerate(L):
        cls += [[-Y(i), a], [-Y(i), b], [-Y(i), c], [Y(i), -a, -b, -c]]
    for p in pts:
        th = through[p]
        for i in th:
            cls.append([-p] + [Y(j) for j in th if j != i])
    lits = [Y(i) for i in range(len(L))] + [-p for p in pts]
    enc = CardEnc.equals(lits=lits, bound=(N - 1) - r + slack, top_id=top, encoding=EncType.totalizer)
    cls += enc.clauses
    top = max(top, enc.nv)
    dmin, dmax = (dmin_override or 3 * r + 4), d_upper(r)
    if d_exact:
        dmin = dmax = d_exact
    neg = [-p for p in pts]
    for bound, kind in (((N - 1) - dmin, "atmost"), ((N - 1) - dmax, "atleast")):
        e = getattr(CardEnc, kind)(lits=neg, bound=bound, top_id=top, encoding=EncType.totalizer)
        cls += e.clauses
        top = max(top, e.nv)
    fixed = [1 << i for i in range(r)] + [1 | (1 << i) for i in (1, 2, 3)]
    cls += [[p] for p in fixed] if sym else []
    odd = {}
    for p in (pts if parity else []):
        th = through[p]
        cur = Y(th[0])
        for j in th[1:]:
            top += 1
            a, b, c = cur, Y(j), top
            cls += [[-c, a, b], [-c, -a, -b], [c, -a, b], [c, a, -b]]
            cur = c
        odd[p] = cur
    if parity:
        e = CardEnc.atleast(lits=[odd[p] for p in pts], bound=4, top_id=top, encoding=EncType.totalizer)
        cls += e.clauses
        top = max(top, e.nv)
        if sym:
            cls.append([odd[1]])
    npasch = 0
    for P in (planes(r) if pasch else []):
        for q in P:
            cls.append([-p for p in P if p != q])
            npasch += 1
    return cls, pts, L, dmin, dmax, npasch


def main():
    r = int(sys.argv[1])
    d_exact = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    max_hits = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    cls, pts, L, dmin, dmax, npasch = build(r, d_exact)
    tag = f"_d{d_exact}" if d_exact else ""
    outp = HERE / f"stuck_sat_r{r}{tag}.jsonl"
    ea.log(f"stuck_sat r={r}{tag}: {len(pts)} points, {len(L)} lines, {npasch} Pasch bans, d {dmin}..{dmax}, "
           f"{len(cls)} clauses")
    s = Solver(name="cadical195", bootstrap_with=cls)
    t0 = time.time()
    it = hits = cuts = 0
    last = time.time()
    while True:
        ok = s.solve()
        it += 1
        if not ok:
            ea.log(f"stuck_sat r={r}{tag}: UNSAT after {it} rounds, {cuts} cuts, {hits} hits, {time.time() - t0:.0f} s")
            with open(outp, "a", encoding="utf8") as f:
                f.write(json.dumps({"r": r, "status": "unsat", "rounds": it, "cuts": cuts, "hits": hits,
                                    "dmin": dmin, "dmax": dmax, "seconds": round(time.time() - t0)}) + "\n")
            return
        m = s.get_model()
        D = sorted(p for p in pts if m[p - 1] > 0)
        T, deps = dependencies(D)
        if not deps:
            res = ea.verify(D, r)
            hits += 1
            with open(outp, "a", encoding="utf8") as f:
                f.write(json.dumps(res) + "\n")
            ea.log(f"stuck_sat r={r}{tag}: HIT d={len(D)} lines {len(T)} criterion {res['criterion']} formula "
                   f"{res.get('formula_max')} opt {res.get('opt_exact')} stim {res.get('circuit', {}).get('stim_ok')}")
            if hits >= max_hits:
                with open(outp, "a", encoding="utf8") as f:
                    f.write(json.dumps({"r": r, "status": "hits", "rounds": it, "cuts": cuts, "hits": hits,
                                        "seconds": round(time.time() - t0)}) + "\n")
                return
            s.add_clause([-p for p in D])
            continue
        for S in deps:
            s.add_clause([-p for p in S])
            cuts += 1
        if time.time() - last > 300:
            ea.log(f"stuck_sat r={r}{tag}: Status {it} rounds, {cuts} cuts, last model d={len(D)}, "
                   f"dependencies {len(deps)} (smallest support {min(len(S) for S in deps)}), {time.time() - t0:.0f} s")
            last = time.time()


if __name__ == "__main__":
    main()
