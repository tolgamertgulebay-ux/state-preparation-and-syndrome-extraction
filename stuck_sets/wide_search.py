"""Broad search for t_min = 0 obstructions at rank r (generalizes the criterion of Proposition 21 of the paper).

Setting: D in F_2^r \ {0} spans, columns distinct (a = d), def(D) = 0 (the lines inside D span all dependencies of D),
so B(S) = 2(d - r). D is "constructible" if some basis B in D and some order add every further element as the sum of two
elements already present. A circuit with 2(d - r) CNOTs exists iff D is constructible (Proposition 14), so a
non-constructible D has opt >= 2(d - r) + 1. On the S-perp side, the chain witness on ANY line basis gives
B(S-perp) <= 2r + 4m - 2d = 2m = B(S) once it has def = 0 (checked numerically). So every non-constructible D is a
counterexample; the criterion of Proposition 21 is the special case "the lines are independent".

Constructibility is decided exactly by peeling: delete a point lying on a line of the current set, keeping def = 0, until
r points remain. A point on exactly one line can always be deleted first (Lemma 15), a point on no line is a coloop and
stays. With all degrees >= 2, every deletion lowers the excess E = #lines - rank(lines) by deg - 1 >= 1, so the search
branches at most E times.

Annealing over subsets: cost = def + #(points on < 2 lines) + 2 (r - rank) + [constructible] (1 + 0.5 min(E, 10)). A state of cost 0 is a
non-constructible core and is fully verified: S-perp chain witness, a circuit with one 4-term step (2(d - r) + 1 CNOTs),
GF(2) simulation and stim.
Usage: wide_search.py r seconds seed dmin dmax
Output: wide_search_r<r>.jsonl (hits), stuck_search_log.txt (progress and near-miss statistics).
"""
import itertools
import json
import math
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from stuck_search import State, all_lines, log, rank, stim_ok, triangles_of  # noqa: E402


def lines_info(S):
    T = triangles_of(S)
    idx = {p: j for j, p in enumerate(S)}
    vecs = [(1 << idx[a]) | (1 << idx[b]) | (1 << idx[c]) for a, b, c in T]
    deg = {p: 0 for p in S}
    for t in T:
        for p in t:
            deg[p] += 1
    return T, rank(vecs), deg


def constructible(D, r, limit=200000):
    """exact peeling search; returns (True, deletion order) or (False, None); raises TimeoutError past limit nodes"""
    memo = set()
    nodes = [0]

    def rec(S):
        nodes[0] += 1
        if nodes[0] > limit:
            raise TimeoutError
        if len(S) == r:
            return []
        if S in memo:
            return None
        T, rk, deg = lines_info(S)
        if len(S) - r - rk != 0:
            memo.add(S)
            return None
        ones = [p for p in S if deg[p] == 1]
        if ones:
            p = ones[0]
            res = rec(tuple(q for q in S if q != p))
            if res is None:
                memo.add(S)
                return None
            return [p] + res
        if len(T) - rk == 0:
            memo.add(S)
            return None
        for p in S:
            if deg[p] >= 2:
                res = rec(tuple(q for q in S if q != p))
                if res is not None:
                    return [p] + res
        memo.add(S)
        return None

    order = rec(tuple(sorted(D)))
    return (order is not None), order


def circuit_one_quad(D, r, limit=300000):
    """deletion order using lines and exactly one 4-term relation, keeping def(lines) <= quads left; or None"""
    memo = set()
    nodes = [0]

    def rec(S, qleft):
        nodes[0] += 1
        if nodes[0] > limit:
            raise TimeoutError
        if len(S) == r:
            return [] if qleft == 0 else None
        key = (S, qleft)
        if key in memo:
            return None
        T, rk, deg = lines_info(S)
        if len(S) - r - rk > qleft:
            memo.add(key)
            return None
        Sset = set(S)
        moves = []
        for (a, b, c) in T:
            for p, rel in ((a, (b, c)), (b, (a, c)), (c, (a, b))):
                moves.append((deg[p], p, rel))
        moves.sort()
        tried = set()
        for _, p, rel in moves:
            if (p, rel) in tried:
                continue
            tried.add((p, rel))
            res = rec(tuple(q for q in S if q != p), qleft)
            if res is not None:
                return [(p, rel)] + res
        if qleft:
            for p in S:
                others = [q for q in S if q != p]
                for a, b in itertools.combinations(others, 2):
                    c = p ^ a ^ b
                    if c in Sset and c != p and c > b and c not in (a, b):
                        res = rec(tuple(q for q in S if q != p), 0)
                        if res is not None:
                            return [(p, (a, b, c))] + res
        memo.add(key)
        return None

    try:
        return rec(tuple(sorted(D)), 1)
    except TimeoutError:
        return "timeout"


def sperp_witness(D, r, rng, tries=20):
    """chain witness on random line bases; returns the best (smallest) B(S-perp) upper bound found with def = 0"""
    from stuck_search import deficiency
    D = sorted(D)
    d = len(D)
    m = d - r
    T = triangles_of(D)
    idx = {p: j for j, p in enumerate(D)}
    best = None
    for _ in range(tries):
        order = T[:]
        rng.shuffle(order)
        piv, basis = {}, []
        for t in order:
            v = (1 << idx[t[0]]) | (1 << idx[t[1]]) | (1 << idx[t[2]])
            while v:
                h = v.bit_length() - 1
                if h in piv:
                    v ^= piv[h]
                else:
                    piv[h] = v
                    basis.append(t)
                    break
        if len(basis) != m:
            return None
        h = [0] * d
        faces_of = [[] for _ in range(d)]
        for ti, t in enumerate(basis):
            for p in t:
                h[idx[p]] |= 1 << ti
                faces_of[idx[p]].append(ti)
        W = set(1 << ti for ti in range(m))
        for j in range(d):
            rng.shuffle(faces_of[j])
            s = 0
            for q, ti in enumerate(faces_of[j]):
                s ^= 1 << ti
                if 2 <= q + 1 <= len(faces_of[j]) - 1:
                    W.add(s)
        Dp = set(h)
        if 0 in Dp:
            continue
        helpers = W - Dp
        defp = deficiency(sorted(Dp | helpers), m)
        if defp != 0:
            continue
        ub = d + len(Dp) - 2 * m + len(helpers)
        if best is None or ub < best["B_Sperp_upper"]:
            Grows = [0] * r
            for j, x in enumerate(D):
                for i in range(r):
                    if (x >> i) & 1:
                        Grows[i] |= 1 << j
            Hrows = [0] * m
            for j in range(d):
                for ti in range(m):
                    if (h[j] >> ti) & 1:
                        Hrows[ti] |= 1 << j
            orth = all(bin(g & hh).count("1") % 2 == 0 for g in Grows for hh in Hrows)
            best = {"m": m, "basis": [list(t) for t in basis], "helpers": len(helpers), "distinct": len(Dp),
                    "def_with_helpers": defp, "orthogonal": orth, "rank_H": rank(Hrows), "B_Sperp_upper": ub,
                    "Grows": Grows, "Hrows": Hrows}
    return best


def verify_wide(D, r, seed=0):
    rng = random.Random(seed)
    D = sorted(D)
    d = len(D)
    T, rk, deg = lines_info(tuple(D))
    out = {"r": r, "d": d, "D": D, "lines": len(T), "rank_lines": rk, "rank_D": rank(D), "excess": len(T) - rk,
           "def_S": d - rank(D) - rk, "min_degree": min(deg.values()), "degree_hist": {}}
    for v in deg.values():
        out["degree_hist"][v] = out["degree_hist"].get(v, 0) + 1
    if out["rank_D"] != r or out["def_S"] != 0:
        out["counterexample"] = False
        return out
    g, _ = constructible(D, r)
    out["constructible"] = g
    out["B_S"] = 2 * (d - r)
    if g:
        out["counterexample"] = False
        return out
    sp = sperp_witness(D, r, rng)
    if sp is None:
        out["counterexample"] = False
        out["Sperp"] = None
        return out
    Grows, Hrows = sp.pop("Grows"), sp.pop("Hrows")
    out["Sperp"] = sp
    out["formula_max"] = max(out["B_S"], sp["B_Sperp_upper"])
    circ = circuit_one_quad(D, r)
    if circ and circ != "timeout":
        idx = {p: j for j, p in enumerate(D)}
        created = [p for p, _ in circ]
        basis = [p for p in D if p not in set(created)]
        val = {p: (p if p in basis else 0) for p in D}
        cn = []
        for p, rel in reversed(circ):
            for q in rel:
                cn.append((idx[q], idx[p]))
                val[p] ^= val[q]
        gf2 = all(val[p] == p for p in D) and rank(basis) == r and len(basis) == r
        st = stim_ok(d, [idx[p] for p in basis], cn, Grows, Hrows)
        out["circuit"] = {"cnots": len(cn), "gf2_ok": gf2, "stim_ok": st, "cx": cn, "h": [idx[p] for p in basis]}
        if gf2 and st and len(cn) == out["B_S"] + 1:
            out["opt_exact"] = len(cn)
    else:
        out["circuit"] = circ
    out["counterexample"] = bool(sp["orthogonal"] and sp["rank_H"] == d - r and out["formula_max"] == out["B_S"])
    return out


def anneal(r, seconds, seed, dmin, dmax):
    rng = random.Random(seed)
    L, through = all_lines(r)
    N = 1 << r
    pts = list(range(1, N))
    t_end = time.time() + seconds
    gen_cache = {}
    plateau = {}            # excess -> number of distinct constructible cores seen
    hits = restarts = 0
    best_ever = None
    last_log = time.time()
    outp = HERE / f"wide_search_r{r}.jsonl"

    def cost(st):
        c0, (dep, dfc, free, rdef) = st.cost()
        base = dfc + free + 2 * rdef
        if base:
            return base, False
        key = tuple(sorted(st.D))
        if key not in gen_cache:
            try:
                g, _ = constructible(key, r, limit=50000)
            except TimeoutError:
                g = True
            gen_cache[key] = g
            if g:
                plateau[dep] = plateau.get(dep, 0) + 1
        # constructible cores cost 1 plus a small charge per extra line, steering towards low excess
        return ((1 + 0.5 * min(dep, 10)) if gen_cache[key] else 0), not gen_cache[key]

    while time.time() < t_end:
        restarts += 1
        st = State(r, L, through, rng.sample(pts, rng.randint(dmin, dmax)))
        c, _ = cost(st)
        best = c
        steps = 30000
        T0, T1 = 1.5, 0.05
        for s in range(steps):
            Tm = T0 * (T1 / T0) ** (s / steps)
            mv = rng.random()
            Dl = list(st.D)
            if mv < 0.5 or not (dmin < len(Dl) < dmax):
                p = rng.choice(Dl)
                q = rng.choice(pts)
                while st.inD[q]:
                    q = rng.choice(pts)
                st.remove(p)
                st.add(q)
                undo = ("swap", p, q)
            elif mv < 0.75:
                p = rng.choice(Dl)
                st.remove(p)
                undo = ("rem", p, None)
            else:
                q = rng.choice(pts)
                while st.inD[q]:
                    q = rng.choice(pts)
                st.add(q)
                undo = ("add", None, q)
            c2, hit = cost(st)
            if c2 <= c or rng.random() < math.exp(-(c2 - c) / Tm):
                c = c2
            else:
                kind, p, q = undo
                if kind == "swap":
                    st.remove(q)
                    st.add(p)
                elif kind == "rem":
                    st.add(p)
                else:
                    st.remove(q)
                hit = False
            best = min(best, c)
            if hit:
                res = verify_wide(sorted(st.D), r, seed)
                hits += 1
                with open(outp, "a", encoding="utf8") as f:
                    f.write(json.dumps(res) + "\n")
                log(f"wide r={r} seed={seed}: HIT d={res['d']} lines {res['lines']} excess {res['excess']} "
                    f"constructible {res.get('constructible')} formula {res.get('formula_max')} circuit "
                    f"{(res.get('circuit') or {}).get('cnots') if isinstance(res.get('circuit'), dict) else res.get('circuit')}"
                    f" -> COUNTEREXAMPLE {res.get('counterexample')} opt {res.get('opt_exact')}")
                break
        if best_ever is None or best < best_ever:
            log(f"wide r={r} seed={seed}: Status best cost {best_ever} -> {best} (restart {restarts})")
            best_ever = best
        if time.time() - last_log > 1200:
            log(f"wide r={r} seed={seed}: Status {restarts} restarts, hits {hits}, constructible cores "
                f"(excess lines -> number) {dict(sorted(plateau.items()))}")
            last_log = time.time()
    log(f"wide r={r} seed={seed}: done; {restarts} restarts, hits {hits}, constructible cores "
        f"{dict(sorted(plateau.items()))}")
    return hits


if __name__ == "__main__":
    r = int(sys.argv[1])
    seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 3600
    seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    dmin = int(sys.argv[4]) if len(sys.argv) > 4 else 2 * r
    dmax = int(sys.argv[5]) if len(sys.argv) > 5 else 5 * r + 10
    anneal(r, seconds, seed, dmin, dmax)
