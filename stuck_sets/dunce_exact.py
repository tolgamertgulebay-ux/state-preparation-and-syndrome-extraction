"""Exact counterexample check for opt(S) = max(B(S), B(S-perp)) on a flag dunce hat (graph-state code).

Code: n = E qubits (one per edge), S = row space of the vertex-edge incidence matrix with the root row removed
(k = V - 1), S-perp = cycle space of the graph (m = E - V + 1 = F, because the complex is F2-acyclic).

S side (proof, checked here):  values = edge vectors, all distinct and nonzero, triangles = 3-cycles = faces (flag),
  def(D) = 0 and #faces = d - r, so B(S) = 2(d - r).  A circuit with B(S) CNOTs would create every non-tree edge once
  from a face, each face used once; reversed, that is a collapse of the whole complex.  The complex has no free edge,
  so no such circuit exists: opt >= B(S) + 1.
S-perp side (explicit witness, checked here): in the face basis the value of edge e is h_e = sum of u_F over the faces
  F containing e.  W = {u_F} plus, for each edge, the partial sums of its faces (in a fixed order).  Every final value
  h_e lies in exactly one chain triangle (the last of its chain), so the chain triangles are independent and fill the
  dependency space: def(D' + W) = 0.  Hence t_min(D') <= |W| and B(S-perp) <= a' + d' - 2m + |W|.
Upper bound (explicit circuit): one square step.  If (K - F0) + Q collapses to a spanning tree for a face F0 and a
  4-cycle Q, the reversed collapse is a circuit with 2(d - r) + 1 CNOTs (the square costs 3).  It is simulated over
  GF(2) and checked with stim against the CSS stabilizers.
Usage: dunce_exact.py [N ...]      Output: dunce_exact_N<N>.json (+ _circuit.txt with the CNOT list)
"""
import itertools
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dunce_hat as kd  # noqa: E402
from dunce_flag import make_flag  # noqa: E402


def edge_vectors(verts, edges):
    """root = first vertex; value of edge uv = e_u + e_v over the other vertices (root coordinate dropped)"""
    root = verts[0]
    idx = {v: i for i, v in enumerate(v for v in verts if v != root)}
    vec = {}
    for e in edges:
        x = 0
        for v in e:
            if v != root:
                x ^= 1 << idx[v]
        vec[e] = x
    return vec, len(idx)


def greedy_collapse(faces):
    """faces: dict name -> frozenset of edges. Returns (order [(edge, face)], remaining face count)."""
    inc = {}
    for f, es in faces.items():
        for e in es:
            inc.setdefault(e, set()).add(f)
    alive = set(faces)
    order = []
    stack = [e for e, s in inc.items() if len(s) == 1]
    while stack:
        e = stack.pop()
        if len(inc[e]) != 1:
            continue
        (f,) = tuple(inc[e])
        order.append((e, f))
        alive.discard(f)
        for e2 in faces[f]:
            inc[e2].discard(f)
            if len(inc[e2]) == 1:
                stack.append(e2)
        inc[e] = set()
    return order, len(alive)


def four_cycles(adj):
    out = set()
    vs = sorted(adj, key=str)
    for a in vs:
        for b, c in itertools.combinations(sorted(adj[a], key=str), 2):
            for d in adj[b] & adj[c]:
                if d != a:
                    cyc = frozenset([frozenset([a, b]), frozenset([b, d]), frozenset([d, c]), frozenset([c, a])])
                    out.add(cyc)
    return sorted(out, key=lambda q: sorted(sorted(map(str, e)) for e in q))


def stim_check(n, tree_q, cnots, Xrows, Zrows):
    import stim
    c = stim.Circuit()
    for q in tree_q:
        c.append("H", [q])
    for a, b in cnots:
        c.append("CX", [a, b])
    got = stim.TableauSimulator()
    got.do(c)
    have = got.canonical_stabilizers()
    exp = []
    for row in Xrows:
        exp.append(stim.PauliString("".join("X" if (row >> q) & 1 else "_" for q in range(n))))
    for row in Zrows:
        exp.append(stim.PauliString("".join("Z" if (row >> q) & 1 else "_" for q in range(n))))
    ref = stim.Tableau.from_stabilizers(exp, allow_redundant=True, allow_underconstrained=False)
    sim = stim.TableauSimulator()
    sim.set_inverse_tableau(ref.inverse())
    return [str(p) for p in have] == [str(p) for p in sim.canonical_stabilizers()]


def run(N):
    t0 = time.time()
    K = kd.dunce_hat(N)
    K2, steps = make_flag(K)
    verts, edges, tris, info = kd.check_complex(K2, f"N={N} flag ({steps} subdivisions)")
    fl = kd.flag_check(verts, edges, tris)
    edges = sorted(edges, key=lambda e: sorted(map(str, e)))
    tris = sorted(tris, key=lambda t: sorted(map(str, t)))
    E, V, F = len(edges), len(verts), len(tris)
    eid = {e: i for i, e in enumerate(edges)}
    tri_edges = [frozenset(frozenset(p) for p in itertools.combinations(sorted(t, key=str), 2)) for t in tris]
    vec, r = edge_vectors(verts, edges)
    D = [vec[e] for e in edges]
    res = {"N": N, "flag_steps": steps, "complex": info, "flag": fl, "n": E, "V": V, "F": F}
    ok_S = (len(set(D)) == E and 0 not in D and kd.rank_gf2(D) == r and fl["flag"]
            and info["free_edges"] == 0 and info["H1_F2"] == 0 and info["H2_F2"] == 0)
    defS = kd.deficiency(D, r)
    BS = 2 * E - 2 * r
    res["S"] = {"k": r, "a": E, "d": E, "def": defS, "faces": F, "d_minus_r": E - r, "B_S": BS,
                "obstruction": bool(ok_S and defS == 0 and F == E - r and info["min_faces_per_edge"] >= 2)}
    print(f"N={N}: n={E}, k={r}, m={F}; S side: def {defS}, faces {F} = d-r {E - r}, no free edge "
          f"{info['free_edges'] == 0}, flag {fl['flag']} -> B(S)={BS}, opt >= {BS + 1}: {res['S']['obstruction']}",
          flush=True)
    # S-perp in the face basis: h_e = sum of u_F over faces F containing e
    m = F
    h = [0] * E
    faces_of = [[] for _ in range(E)]
    for fi, te in enumerate(tri_edges):
        for e in te:
            h[eid[e]] |= 1 << fi
            faces_of[eid[e]].append(fi)
    Grows = [0] * r
    for j, x in enumerate(D):
        for i in range(r):
            if (x >> i) & 1:
                Grows[i] |= 1 << j
    Hrows = [0] * m
    for j in range(E):
        for fi in range(m):
            if (h[j] >> fi) & 1:
                Hrows[fi] |= 1 << j
    orth = all(bin(g & hh).count("1") % 2 == 0 for g in Grows for hh in Hrows)
    rankH = kd.rank_gf2(Hrows)
    cols, mc = kd.cycle_side(verts, edges)
    Crows = [0] * mc
    for j, x in enumerate(cols):
        for i in range(mc):
            if (x >> i) & 1:
                Crows[i] |= 1 << j
    same_space = kd.rank_gf2(Hrows + Crows) == rankH == kd.rank_gf2(Crows) == E - r
    Dp = h
    W = set(1 << fi for fi in range(m))
    for j in range(E):
        s = 0
        fs = faces_of[j]
        for q, fi in enumerate(fs):
            s ^= 1 << fi
            if 2 <= q + 1 <= len(fs) - 1:
                W.add(s)
    W = sorted(W)
    disjoint = not (set(W) & set(Dp))
    a2 = sum(1 for x in Dp if x)
    d2 = len(set(Dp))
    defSp = kd.deficiency(sorted(set(Dp)) + W, m)
    defSp0 = kd.deficiency(sorted(set(Dp)), m)
    base2 = a2 + d2 - 2 * m
    res["Sperp"] = {"m": m, "a": a2, "d": d2, "base": base2, "H_orthogonal_to_S": orth, "rank_H": rankH,
                    "same_row_space_as_cycle_matrix": same_space, "def_without_helpers": defSp0,
                    "helpers": len(W), "helpers_disjoint_from_D": disjoint, "def_with_helpers": defSp,
                    "B_Sperp_upper": base2 + len(W)}
    print(f"   S-perp side: m={m}, base {base2}, H.G^T=0 {orth}, rank {rankH}, same space as cycle matrix "
          f"{same_space}; def(D') {defSp0} -> def(D' + W) {defSp} with |W| = {len(W)} -> B(S-perp) <= "
          f"{base2 + len(W)}", flush=True)
    formula = max(BS, base2 + len(W)) if defSp == 0 else None
    res["formula_max_upper"] = formula
    res["counterexample"] = bool(res["S"]["obstruction"] and orth and same_space and disjoint and defSp == 0
                                 and formula is not None and formula < BS + 1)
    print(f"   formula max(B(S), B(S-perp)) <= {formula} < opt lower bound {BS + 1}: COUNTEREXAMPLE "
          f"{res['counterexample']}", flush=True)
    # upper bound: one square step
    _, adj = kd_graph(edges)
    Q4 = four_cycles(adj)
    found = None
    tried = 0
    for qi, Q in enumerate(Q4):
        for f0 in range(F):
            tried += 1
            faces = {("t", fi): tri_edges[fi] for fi in range(F) if fi != f0}
            faces[("q", qi)] = Q
            order, left = greedy_collapse(faces)
            if left == 0:
                found = (qi, f0, order)
                break
        if found:
            break
    res["square_search"] = {"four_cycles": len(Q4), "tried": tried, "found": found is not None}
    if found:
        qi, f0, order = found
        faces = {("t", fi): tri_edges[fi] for fi in range(F) if fi != f0}
        faces[("q", qi)] = Q4[qi]
        created = [e for e, _ in order]
        tree = [e for e in edges if e not in set(created)]
        tree_ok = len(tree) == r and kd.rank_gf2([vec[e] for e in tree]) == r
        val = {e: (vec[e] if e in set(tree) else 0) for e in edges}
        cnots = []
        for e, f in reversed(order):
            for p in sorted(faces[f] - {e}, key=lambda x: eid[x]):
                cnots.append((eid[p], eid[e]))
                val[e] ^= val[p]
        sim_ok = all(val[e] == vec[e] for e in edges)
        st = stim_check(E, [eid[e] for e in tree], cnots, Grows, Hrows)
        res["circuit"] = {"cnots": len(cnots), "tree_is_basis": tree_ok, "gf2_values_ok": sim_ok,
                          "stim_ok": st, "square": sorted(sorted(map(str, e)) for e in Q4[qi]),
                          "unused_face": sorted(map(str, tris[f0]))}
        (HERE / f"dunce_exact_N{N}_circuit.txt").write_text(
            f"# n={E} qubits (edges, index order below), H on tree qubits, then CNOT control target\n"
            + "H " + " ".join(str(eid[e]) for e in tree) + "\n"
            + "\n".join(f"CX {a} {b}" for a, b in cnots) + "\n"
            + "# edges: " + "; ".join(f"{i}:{sorted(map(str, e))}" for i, e in enumerate(edges)) + "\n",
            encoding="utf8")
        print(f"   circuit: {len(cnots)} CNOTs (square + unused face), tree basis {tree_ok}, GF(2) values {sim_ok}, "
              f"stim {st} -> opt = {len(cnots) if (st and sim_ok and len(cnots) == BS + 1) else '?'}", flush=True)
        if st and sim_ok and tree_ok and len(cnots) == BS + 1 and res["S"]["obstruction"]:
            res["opt_exact"] = BS + 1
    else:
        print(f"   no one-square circuit among {tried} (square, face) pairs", flush=True)
    res["seconds"] = round(time.time() - t0, 1)
    (HERE / f"dunce_exact_N{N}.json").write_text(json.dumps(res, default=str, indent=1), encoding="utf8")
    return res


def kd_graph(edges):
    adj = {}
    for e in edges:
        a, b = tuple(e)
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    return edges, adj


if __name__ == "__main__":
    for N in [int(x) for x in sys.argv[1:]] or [4]:
        try:
            run(N)
        except Exception as ex:  # report and continue with the next N
            print(f"N={N}: {type(ex).__name__}: {ex}", flush=True)
