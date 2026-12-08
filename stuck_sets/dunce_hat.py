"""Is the bound max(B(S), B(S-perp)) of Theorem 1 attained in every rank?  Test with a topological obstruction (the dunce hat).

Fact used (Proposition 14 of the paper): for a reduced state D with t_min(D) = 0, a circuit with exactly B_red = 2d - 2r
CNOTs exists iff D is "constructible": some basis B of D generates all of D by repeatedly adding x + y (x, y already
present, x + y in D). Each step uses one triangle {x, y, x+y} of D and adds one new value.

Graph states: for a graph G, let D = {e_u + e_v : uv edge} (rank |V| - 1). Triangles of D = 3-cycles of G.
Take G = 1-skeleton of the barycentric subdivision of a triangulated dunce hat K (flag complex, so the 3-cycles of G
are exactly the faces). Then
  * H_1(K; F_2) = 0 and chi = 1, so the faces span the cycle space and #faces = d - r: def(D) = 0, t_min = 0;
  * a constructive sequence uses d - r distinct triangles = ALL faces; the value added last lies in exactly one face;
  * but in the dunce hat every edge lies in >= 2 faces (no free edge).
So D is not constructible, no circuit has 2d - 2r CNOTs, and opt >= B(S) + 1. If B(S-perp) <= B(S) as well, the formula
opt = max(B(S), B(S-perp)) fails for this state. This script builds K, checks every hypothesis by computation and bounds
t_min on the S-perp side greedily.
Usage: dunce_hat.py [N=4]      Output: dunce_hat_N<N>.json (all numbers) and printed lines.
The greedy search on the S-perp side need not reach deficiency zero (for N = 4 it does not), so this script alone
does not decide whether the state is an example. The examples of Section 7.3 of the paper are produced by
dunce_exact.py, which uses the triangulations defined here and an explicit witness on the S-perp side.
"""
import itertools
import json
import random
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def rank_gf2(vs):
    piv = {}
    for v0 in vs:
        v = v0
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                break
    return len(piv)


# ----------------------------------------------------------------------------- the complex
def dunce_hat(N=4):
    """Disk: boundary cycle b_0..b_{3N-1}, inner cycle u_0..u_{3N-1} (u_i joined to b_i, b_{i+1}), centre c.
    Boundary word a a a^-1 (sides b_0->b_N, b_N->b_2N are a; b_2N->b_3N=b_0 is a^-1): b_j ~ b_{N+j} ~ b_{3N-j}."""
    def bnd(i):
        i %= 3 * N
        if i <= N:
            return ("a", i % N)
        if i <= 2 * N:
            return ("a", (i - N) % N)
        return ("a", (3 * N - i) % N)
    tris = set()
    for i in range(3 * N):
        j = (i + 1) % (3 * N)
        tris.add(frozenset([bnd(i), bnd(i + 1), ("u", i)]))
        tris.add(frozenset([("u", i), bnd(i + 1), ("u", j)]))
        tris.add(frozenset([("c",), ("u", i), ("u", j)]))
    return tris


def check_complex(tris, name):
    tris = list(tris)
    assert all(len(t) == 3 for t in tris), f"{name}: degenerate triangle"
    assert len(set(tris)) == len(tris), f"{name}: repeated triangle"
    verts = sorted({v for t in tris for v in t}, key=str)
    edges = sorted({frozenset(e) for t in tris for e in itertools.combinations(sorted(t, key=str), 2)}, key=str)
    vi = {v: i for i, v in enumerate(verts)}
    ei = {e: i for i, e in enumerate(edges)}
    # boundary maps over F_2; H_1 = E - rank d1 - rank d2
    d1 = [(1 << vi[a]) | (1 << vi[b]) for a, b in (sorted(e, key=str) for e in edges)]
    d2 = [sum(1 << ei[frozenset(e)] for e in itertools.combinations(sorted(t, key=str), 2)) for t in tris]
    r1, r2 = rank_gf2(d1), rank_gf2(d2)
    V, E, F = len(verts), len(edges), len(tris)
    h1 = E - r1 - r2
    h2 = F - r2
    per_edge = [0] * E
    for t in tris:
        for e in itertools.combinations(sorted(t, key=str), 2):
            per_edge[ei[frozenset(e)]] += 1
    info = {"V": V, "E": E, "F": F, "chi": V - E + F, "H1_F2": h1, "H2_F2": h2,
            "min_faces_per_edge": min(per_edge), "free_edges": sum(1 for x in per_edge if x == 1)}
    print(f"{name}: {info}", flush=True)
    return verts, edges, tris, info


def barycentric(tris):
    out = set()
    for t in tris:
        for v in t:
            for w in t:
                if w == v:
                    continue
                e = frozenset([v, w])
                out.add(frozenset([("V", v), ("E", e), ("F", t)]))
    return out


def flag_check(verts, edges, tris):
    adj = {v: set() for v in verts}
    for e in edges:
        a, b = tuple(e)
        adj[a].add(b)
        adj[b].add(a)
    cyc = set()
    for e in edges:
        a, b = tuple(e)
        for c in adj[a] & adj[b]:
            cyc.add(frozenset([a, b, c]))
    faces = set(tris)
    return {"three_cycles": len(cyc), "faces": len(faces), "flag": cyc == faces}


# ----------------------------------------------------------------------------- the CSS state of the graph
def graph_values(verts, edges):
    vi = {v: i for i, v in enumerate(verts)}
    return [(1 << vi[a]) | (1 << vi[b]) for a, b in (tuple(e) for e in edges)]


def triangles(V):
    pos = {v: i for i, v in enumerate(V)}
    T = []
    for i, x in enumerate(V):
        for y in V[i + 1:]:
            z = x ^ y
            j = pos.get(z)
            if j is not None and z > y:
                T.append((1 << i) | (1 << pos[y]) | (1 << j))
    return T


def deficiency(V, r):
    return len(V) - r - rank_gf2(triangles(V))


def closure(Bset, Dset):
    have = set(Bset)
    lst = list(have)
    changed = True
    while changed:
        changed = False
        cur = list(have)
        for i, x in enumerate(cur):
            for y in cur[i + 1:]:
                z = x ^ y
                if z in Dset and z not in have:
                    have.add(z)
                    changed = True
    return len(have)


def random_basis(D, r, rng):
    vs = D[:]
    rng.shuffle(vs)
    piv, B = {}, []
    for v0 in vs:
        v = v0
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                B.append(v0)
                break
        if len(B) == r:
            break
    return B


def cycle_side(verts, edges):
    """columns of a generator matrix of S-perp = cycle space: fundamental cycles of a BFS spanning tree"""
    adj = {v: [] for v in verts}
    for k, e in enumerate(edges):
        a, b = tuple(e)
        adj[a].append((b, k))
        adj[b].append((a, k))
    root = verts[0]
    par = {root: (None, None)}
    order = [root]
    for v in order:
        for w, k in adj[v]:
            if w not in par:
                par[w] = (v, k)
                order.append(w)
    tree = {k for v, (p, k) in par.items() if k is not None}
    depth = {root: 0}
    for v in order[1:]:
        depth[v] = depth[par[v][0]] + 1
    cols = [0] * len(edges)
    j = 0
    for k, e in enumerate(edges):
        if k in tree:
            continue
        cols[k] |= 1 << j
        a, b = tuple(e)
        while a != b:                       # tree path a..b
            if depth[a] < depth[b]:
                a, b = b, a
            pa, ka = par[a]
            cols[ka] |= 1 << j
            a = pa
        j += 1
    return cols, j


def greedy_helpers(Dp, m, rng, sample=3000, limit=400):
    """upper bound on t_min: add helpers w = x + y greedily (largest deficiency drop on a random candidate sample)"""
    V = list(Dp)
    Vset = set(V)
    basis = {}

    def reduce(v):
        while v:
            h = v.bit_length() - 1
            if h in basis:
                v ^= basis[h]
            else:
                return v
        return 0

    def add(v):
        v = reduce(v)
        if v:
            basis[v.bit_length() - 1] = v
            return 1
        return 0
    pos = {v: i for i, v in enumerate(V)}
    for t in triangles(V):
        add(t)
    defc = len(V) - m - len(basis)
    W = []
    while defc > 0 and len(W) < limit:
        cands = set()
        for _ in range(sample):
            x, y = rng.sample(V, 2)
            z = x ^ y
            if z and z not in Vset:
                cands.add(z)
        best, bestgain = None, -1
        newi = len(V)
        for w in cands:
            tris = []
            for x in V:
                y = x ^ w
                if y in Vset and x < y:
                    tris.append((1 << newi) | (1 << pos[x]) | (1 << pos[y]))
            if not tris:
                continue
            t0 = tris[0]
            gain = 0
            loc = dict(basis)

            def red(v):
                while v:
                    h = v.bit_length() - 1
                    if h in loc:
                        v ^= loc[h]
                    else:
                        return v
                return 0
            for t in tris[1:]:
                v = red(t ^ t0)
                if v:
                    loc[v.bit_length() - 1] = v
                    gain += 1
            if gain > bestgain:
                best, bestgain = (w, tris), gain
        if best is None:
            break
        w, tris = best
        V.append(w)
        Vset.add(w)
        pos[w] = newi
        inc = sum(add(t) for t in tris)
        defc = len(V) - m - len(basis)
        W.append(w)
    return W, defc


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    t00 = time.time()
    K = dunce_hat(N)
    _, _, _, infoK = check_complex(K, f"dunce hat (N={N})")
    S = barycentric(K)
    verts, edges, tris, infoS = check_complex(S, "barycentric subdivision")
    fl = flag_check(verts, edges, tris)
    print("flag:", fl, flush=True)
    D = graph_values(verts, edges)
    d, r = len(D), rank_gf2(D)
    T = triangles(D)
    rT = rank_gf2(T)
    defD = d - r - rT
    per = {v: 0 for v in D}
    pos = {v: i for i, v in enumerate(D)}
    for t in T:
        for i in range(d):
            if (t >> i) & 1:
                per[D[i]] += 1
    minper = min(per.values())
    BS = 2 * d - 2 * r            # reduced state: a = d, t_min = 0 (when defD == 0)
    print(f"S side: d={d}, r={r}, triangles {len(T)} (rank {rT}), def(D)={defD}, d-r={d - r}, "
          f"min triangles per value {minper} -> B(S) = {BS}", flush=True)
    # obstruction (counting argument): #triangles == d - r and every value in >= 2 triangles -> not constructible
    obstruction = defD == 0 and len(T) == d - r and minper >= 2
    print(f"obstruction holds (no tight circuit, opt >= {BS + 1}): {obstruction}", flush=True)
    # empirical: closure from random bases (must never reach d)
    rng = random.Random(1)
    Dset = set(D)
    best_cl = 0
    for _ in range(200):
        B = random_basis(D, r, rng)
        best_cl = max(best_cl, closure(B, Dset))
    print(f"closure from 200 random bases: largest {best_cl} of {d}", flush=True)
    # S-perp side
    cols, m = cycle_side(verts, edges)
    a2 = sum(1 for c in cols if c)
    Dp = sorted(set(c for c in cols if c))
    d2 = len(Dp)
    def2 = deficiency(Dp, m)
    W, defleft = greedy_helpers(Dp, m, random.Random(2))
    tup = len(W) if defleft == 0 else None
    BSp_upper = None if tup is None else a2 + d2 - 2 * m + tup
    print(f"S-perp side: m={m}, a'={a2}, d'={d2}, def(D')={def2}, greedy helpers {len(W)} (def left {defleft}) "
          f"-> B(S-perp) <= {BSp_upper}", flush=True)
    counter = obstruction and BSp_upper is not None and BSp_upper <= BS
    print(f"COUNTEREXAMPLE to opt = max(B(S), B(S-perp)): {counter}  "
          f"(max(B(S), B(S-perp)) = {BS} but opt >= {BS + 1}); n = {d} qubits, k = {r}", flush=True)
    out = {"N": N, "complex": infoK, "subdivision": infoS, "flag": fl, "n_qubits": d, "k": r, "m": d - r,
           "S": {"d": d, "r": r, "triangles": len(T), "triangle_rank": rT, "def": defD, "min_triangles_per_value": minper,
                 "B": BS},
           "obstruction": obstruction, "closure_best_random_basis": best_cl,
           "Sperp": {"m": m, "a": a2, "d": d2, "def": def2, "greedy_helpers": len(W), "def_left": defleft,
                     "B_upper": BSp_upper},
           "counterexample": counter, "seconds": round(time.time() - t00, 1),
           "edges": [sorted(map(str, e)) for e in edges]}
    (HERE / f"dunce_hat_N{N}.json").write_text(json.dumps(out), encoding="utf8")


if __name__ == "__main__":
    main()
