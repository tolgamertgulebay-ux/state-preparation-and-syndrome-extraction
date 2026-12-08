"""Independent second check of every counterexample to opt = max(B(S), B(S-perp)) found so far.
Different code path from stuck_search.verify / dunce_exact: numpy GF(2) elimination, brute-force triple scan,
own S-perp basis (null space), own stim reference.

For each configuration D (r-bit integers, the code's columns; n = d, each value once):
  criterion (proves opt >= 2(d - r) + 1):  rank D = r, triples {x, y, z} in D with x ^ y ^ z = 0 number d - r and are
                                            independent, every value lies in >= 2 of them;
  B(S) = 2(d - r)  (a = d, def(D) = 0);
  S-perp: the null space of the r x d matrix, written in the triangle basis, and the explicit helper set
          (unit vectors + chain partial sums) give def = 0, so B(S-perp) <= 2d - 2m + |W| = 2(d - r);
  circuit: the stored CNOT list is replayed in stim and compared with the CSS state built from the null space.
Usage: verify_examples.py            Output: verify_examples.json and a printed table.
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def gf2_rank(M):
    A = np.array(M, dtype=np.uint8) % 2
    if A.size == 0:
        return 0
    A = A.copy()
    rows, cols = A.shape
    rk = 0
    for c in range(cols):
        piv = None
        for i in range(rk, rows):
            if A[i, c]:
                piv = i
                break
        if piv is None:
            continue
        A[[rk, piv]] = A[[piv, rk]]
        for i in range(rows):
            if i != rk and A[i, c]:
                A[i] ^= A[rk]
        rk += 1
        if rk == rows:
            break
    return rk


def null_space(A):
    """basis of {x : A x = 0} over GF(2), A is (r x d)"""
    A = np.array(A, dtype=np.uint8) % 2
    r, d = A.shape
    R = A.copy()
    pivcols = []
    row = 0
    for c in range(d):
        p = None
        for i in range(row, r):
            if R[i, c]:
                p = i
                break
        if p is None:
            continue
        R[[row, p]] = R[[p, row]]
        for i in range(r):
            if i != row and R[i, c]:
                R[i] ^= R[row]
        pivcols.append(c)
        row += 1
        if row == r:
            break
    free = [c for c in range(d) if c not in pivcols]
    basis = []
    for f in free:
        x = np.zeros(d, dtype=np.uint8)
        x[f] = 1
        for i, pc in enumerate(pivcols):
            if R[i, f]:
                x[pc] = 1
        basis.append(x)
    return np.array(basis, dtype=np.uint8)


def triples(vals):
    S = {}
    for i, v in enumerate(vals):
        S[v] = i
    out = []
    for i, j, k in itertools.combinations(range(len(vals)), 3):
        if vals[i] ^ vals[j] ^ vals[k] == 0:
            out.append((i, j, k))
    return out


def deficiency(vals, dim):
    T = triples(vals)
    M = np.zeros((len(T), len(vals)), dtype=np.uint8)
    for q, (i, j, k) in enumerate(T):
        M[q, [i, j, k]] = 1
    return len(vals) - dim - gf2_rank(M)


def check(D, r, cx=None, h=None):
    D = list(D)
    d = len(D)
    G = np.array([[(x >> i) & 1 for x in D] for i in range(r)], dtype=np.uint8)      # r x d
    out = {"r": r, "n": d, "rank_G": gf2_rank(G), "distinct_nonzero": len(set(D)) == d and 0 not in D}
    T = triples(D)
    M = np.zeros((len(T), d), dtype=np.uint8)
    for q, (i, j, k) in enumerate(T):
        M[q, [i, j, k]] = 1
    deg = M.sum(axis=0)
    out.update({"triangles": len(T), "rank_triangles": gf2_rank(M), "min_degree": int(deg.min()),
                "B_S": 2 * (d - r)})
    out["criterion"] = bool(out["rank_G"] == r and out["distinct_nonzero"] and len(T) == d - r
                            and out["rank_triangles"] == d - r and deg.min() >= 2)
    # S-perp: null space of G; the triangle rows lie in it and (criterion) form a basis of it
    N = null_space(G)
    m = N.shape[0]
    tri_in_null = bool(((M @ G.T) % 2 == 0).all()) if len(T) else True
    same = gf2_rank(np.vstack([N, M])) == m == gf2_rank(M)
    out.update({"m": int(m), "triangles_span_Sperp": bool(tri_in_null and same)})
    # values of S-perp in the triangle basis: h_j = set of triangles containing value j
    hvals = [sum(1 << q for q in range(len(T)) if M[q, j]) for j in range(d)]
    W = set(1 << q for q in range(len(T)))
    for j in range(d):
        s = 0
        fs = [q for q in range(len(T)) if M[q, j]]
        for c, q in enumerate(fs):
            s ^= 1 << q
            if 2 <= c + 1 <= len(fs) - 1:
                W.add(s)
    W -= set(hvals)
    V = sorted(set(hvals)) + sorted(W)
    out["Sperp_helpers"] = len(W)
    out["Sperp_def_with_helpers"] = deficiency(V, len(T)) if out["triangles_span_Sperp"] else None
    out["B_Sperp_upper"] = 2 * d - 2 * m + len(W)
    out["formula"] = max(out["B_S"], out["B_Sperp_upper"]) if out["Sperp_def_with_helpers"] == 0 else None
    if cx is not None:
        import stim
        c = stim.Circuit()
        for q in h:
            c.append("H", [q])
        for a, b in cx:
            c.append("CX", [a, b])
        sim = stim.TableauSimulator()
        sim.do(c)
        exp = [stim.PauliString("".join("X" if G[i, q] else "_" for q in range(d))) for i in range(r)]
        exp += [stim.PauliString("".join("Z" if N[i, q] else "_" for q in range(d))) for i in range(m)]
        ref = stim.Tableau.from_stabilizers(exp, allow_redundant=True, allow_underconstrained=False)
        s2 = stim.TableauSimulator()
        s2.set_inverse_tableau(ref.inverse())
        ok = [str(p) for p in sim.canonical_stabilizers()] == [str(p) for p in s2.canonical_stabilizers()]
        out["circuit_cnots"] = len(cx)
        out["circuit_ok"] = ok
        out["only_H_and_CX"] = True
    out["counterexample"] = bool(out["criterion"] and out["formula"] == out["B_S"])
    if out.get("circuit_ok") and out["counterexample"] and out["circuit_cnots"] == out["B_S"] + 1:
        out["opt_exact"] = out["B_S"] + 1
    return out


def dunce(N):
    sys.path.insert(0, str(HERE))
    import dunce_hat as kd
    from dunce_flag import make_flag
    K2, _ = make_flag(kd.dunce_hat(N))
    verts, edges, tris, info = kd.check_complex(K2, f"N={N}")
    edges = sorted(edges, key=lambda e: sorted(map(str, e)))
    root = verts[0]
    idx = {v: i for i, v in enumerate(v for v in verts if v != root)}
    D = []
    for e in edges:
        x = 0
        for v in e:
            if v != root:
                x ^= 1 << idx[v]
        D.append(x)
    circ = None
    p = HERE / f"dunce_exact_N{N}_circuit.txt"
    if p.exists():
        h, cx = [], []
        for line in p.read_text(encoding="utf8").splitlines():
            if line.startswith("H "):
                h = [int(t) for t in line.split()[1:]]
            elif line.startswith("CX "):
                a, b = line.split()[1:3]
                cx.append((int(a), int(b)))
        circ = (cx, h)
    return D, len(idx), circ


def main():
    rows = []
    for N in (3, 4):
        D, r, circ = dunce(N)
        res = check(D, r, *(circ if circ else (None, None)))
        res["source"] = f"dunce hat N={N}"
        rows.append(res)
    for p in sorted(HERE.glob("stuck_search_r*.jsonl")):
        for line in p.read_text(encoding="utf8").splitlines():
            x = json.loads(line)
            c = x.get("circuit") or {}
            res = check(x["D"], x["r"], c.get("cx"), c.get("h"))
            res["source"] = f"{p.name} d={x['d']}"
            rows.append(res)
    print(f"{'source':34} {'n':>3} {'k':>3} {'m':>3} {'crit.':>6} {'B(S)':>5} {'Sp def':>7} {'bound':>6} {'gates':>6} "
          f"{'stim':>5} {'opt':>4}")
    for x in rows:
        print(f"{x['source']:34} {x['n']:3} {x['r']:3} {x['m']:3} {str(x['criterion']):>6} {x['B_S']:5} "
              f"{str(x['Sperp_def_with_helpers']):>7} {str(x['formula']):>6} {str(x.get('circuit_cnots')):>6} "
              f"{str(x.get('circuit_ok')):>5} {str(x.get('opt_exact')):>4}")
    (HERE / "verify_examples.json").write_text(json.dumps(rows, indent=1), encoding="utf8")
    good = [x for x in rows if x.get("opt_exact")]
    print(f"independent check: {len(good)}/{len(rows)} examples with opt = max(B(S), B(S-perp)) + 1")


if __name__ == "__main__":
    main()
