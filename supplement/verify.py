"""Checks for the supplementary data (Python 3 standard library only; run: python verify.py).

Part 1. Each QASM file in this folder prepares the logical |0> of the [[23,1,7]] quantum Golay code:
        Hadamard gates on 11 qubits of |0>^23 followed by CNOT gates only. The script tracks the X-type
        stabilizer generators through the circuit, checks that they span a self-orthogonal [23,11] code whose dual
        has the weight enumerator of the binary Golay code (every binary [23,12,7] code is equivalent to it) and
        that the all-ones word lies in the dual (logical Z = +1). It prints the CNOT count and the CNOT depth.

Part 2. The 25-qubit state of Section 7.2: the set D of 25 nonzero vectors of F_2^7 (integers, lowest bit = first
        coordinate) spans F_2^7, contains exactly 18 lines {x, y, x+y}, these are linearly independent, and
        every vector lies on at least two of them. Hence B(S) = 36. The witness in the proof of Proposition 14
        gives B(S-perp) <= 36. The 37-CNOT circuit prepares the state whose generator matrix has the vectors of
        D as columns.

In the code the lines {x, y, x+y} of a point set are called triangles.
"""
import glob
import os

HERE = os.path.dirname(os.path.abspath(__file__))
GOLAY_ENUMERATOR = {0: 1, 7: 253, 8: 506, 11: 1288, 12: 1288, 15: 506, 16: 253, 23: 1}


# ---------------------------------------------------------------- linear algebra over F_2 (integers as bit rows)
def reduce_rows(rows):
    """Fully reduced basis as a dict {pivot bit: row}."""
    piv = {}
    for r in rows:
        for c, pr in piv.items():
            if r >> c & 1:
                r ^= pr
        if r:
            c = r.bit_length() - 1
            for c2 in piv:
                if piv[c2] >> c & 1:
                    piv[c2] ^= r
            piv[c] = r
    return piv


def rank(rows):
    return len(reduce_rows(rows))


def nullspace(rows, n):
    """Basis of {v in F_2^n : <v, r> = 0 for every row r}."""
    piv = reduce_rows(rows)
    basis = []
    for f in range(n):
        if f in piv:
            continue
        v = 1 << f
        for c, pr in piv.items():
            if pr >> f & 1:
                v |= 1 << c
        basis.append(v)
    return basis


def span(basis):
    words = [0]
    for b in basis:
        words += [w ^ b for w in words]
    return words


def parity(x):
    return bin(x).count("1") & 1


# ---------------------------------------------------------------- circuits
def read_qasm(path):
    n, hs, cxs = None, [], []
    for line in open(path, encoding="ascii"):
        line = line.strip().rstrip(";")
        if line.startswith("qreg"):
            n = int(line[line.index("[") + 1:line.index("]")])
        elif line.startswith("h "):
            assert not cxs, "a Hadamard after a CNOT"
            hs.append(int(line[line.index("[") + 1:line.index("]")]))
        elif line.startswith("cx "):
            a, b = line[3:].split(",")
            cxs.append((int(a[a.index("[") + 1:a.index("]")]), int(b[b.index("[") + 1:b.index("]")])))
    return n, hs, cxs


def x_generators(n, hs, cxs):
    """Images of the operators X_q (q with a Hadamard) under the CNOTs: the rows of a generator matrix of S."""
    assert len(set(hs)) == len(hs)
    xs = [1 << q for q in hs]
    for c, t in cxs:
        assert c != t and 0 <= c < n and 0 <= t < n
        xs = [x ^ (1 << t) if x >> c & 1 else x for x in xs]
    return xs


def cnot_depth(n, cxs):
    free = [0] * n
    for c, t in cxs:
        layer = max(free[c], free[t])
        free[c] = free[t] = layer + 1
    return max(free)


def check_golay(path):
    n, hs, cxs = read_qasm(path)
    xs = x_generators(n, hs, cxs)
    ok = n == 23 and len(hs) == 11 and rank(xs) == 11
    dual = nullspace(xs, n)                      # the Z-type stabilizers of the state span the dual of S
    words = span(dual)
    enum = {}
    for w in words:
        enum[bin(w).count("1")] = enum.get(bin(w).count("1"), 0) + 1
    ok = ok and len(dual) == 12 and enum == GOLAY_ENUMERATOR
    ok = ok and all(parity(x & y) == 0 for x in xs for y in xs)          # S is self-orthogonal, so S = C-perp
    ok = ok and all(parity(x & (2 ** 23 - 1)) == 0 for x in xs)          # the all-ones word is in the dual
    print(f"{'PASS' if ok else 'FAIL'}  {os.path.basename(path)}: {len(cxs)} CNOT, depth {cnot_depth(n, cxs)}, "
          f"{len(hs)} Hadamard; logical |0> of the [[23,1,7]] Golay code")
    return ok


# ---------------------------------------------------------------- the 25-qubit example
R = 7
D = [5, 10, 13, 14, 15, 17, 21, 22, 31, 44, 45, 47, 54, 57, 79, 80, 82, 87, 92, 96, 97, 108, 113, 122, 124]
H_WIRES = [1, 13, 15, 19, 20, 23, 24]
CX = [(15, 9), (24, 9), (9, 6), (13, 6), (1, 8), (6, 8), (8, 14), (15, 14), (14, 11), (19, 11), (11, 7), (13, 7),
      (7, 21), (23, 21), (20, 2), (21, 2), (2, 22), (24, 22), (19, 5), (22, 5), (5, 3), (8, 3), (3, 0), (22, 0),
      (23, 0), (0, 4), (1, 4), (4, 12), (13, 12), (12, 17), (20, 17), (17, 10), (23, 10), (10, 18), (22, 18),
      (3, 16), (18, 16)]


def triangles(values):
    s = set(values)
    return [(x, y, x ^ y) for i, x in enumerate(values) for y in values[i + 1:] if (x ^ y) in s and (x ^ y) > y]


def deficiency(values, r):
    """def(V) = (|V| - r) - rank of the incidence vectors of the triangles of V."""
    index = {v: i for i, v in enumerate(values)}
    vecs = [(1 << index[x]) | (1 << index[y]) | (1 << index[z]) for x, y, z in triangles(sorted(values))]
    return len(values) - r - rank(vecs)


def check_example():
    ok = True

    def say(cond, text):
        nonlocal ok
        ok = ok and cond
        print(f"{'PASS' if cond else 'FAIL'}  {text}")

    d = len(D)
    tri = triangles(D)
    index = {v: i for i, v in enumerate(D)}
    vecs = [(1 << index[x]) | (1 << index[y]) | (1 << index[z]) for x, y, z in tri]
    deg = {v: sum(v in t for t in tri) for v in D}
    say(len(set(D)) == d == 25 and 0 not in D and rank(D) == R, "25 distinct nonzero vectors spanning F_2^7")
    say(len(tri) == d - R == 18, f"exactly d - r = 18 lines: {' '.join('(%d,%d,%d)' % t for t in tri)}")
    say(rank(vecs) == 18, "the lines are linearly independent (deficiency 0)")
    say(min(deg.values()) >= 2, f"every vector lies on at least two lines "
        f"(in two: {sum(v == 2 for v in deg.values())}, in three: {sum(v == 3 for v in deg.values())})")
    odd = [v for v in D if deg[v] % 2]
    x = 0
    for v in odd:
        x ^= v
    say(x == 0, f"the vectors of odd degree {odd} sum to zero (Lemma 25)")
    say(deficiency(D, R) == 0, "B(S) = a + d - 2k + t_min(D) = 25 + 25 - 14 + 0 = 36")

    # dual side: the triangles are a basis of S-perp; column of wire e = set of triangles through e
    m = len(tri)
    col = {v: sum(1 << j for j, t in enumerate(tri) if v in t) for v in D}
    dual_cols = sorted(set(col.values()))
    helpers = {1 << j for j in range(m)}
    for v in D:
        through = [j for j, t in enumerate(tri) if v in t]
        s = 1 << through[0]
        for j in through[1:-1]:                  # partial sums with 2 .. f - 1 terms
            s ^= 1 << j
            helpers.add(s)
    helpers -= set(dual_cols)
    say(len(dual_cols) == 25 and 0 not in dual_cols, "dual side: 25 distinct nonzero columns in F_2^18")
    say(deficiency(sorted(set(dual_cols) | helpers), m) == 0,
        f"dual side: {len(helpers)} helpers give deficiency 0, so "
        f"B(S-perp) <= 25 + 25 - 36 + {len(helpers)} = {25 + 25 - 2 * m + len(helpers)}")

    # the circuit: 7 Hadamards and 37 CNOTs on 25 wires; wire q carries the vector D[q] up to a change of basis
    xs = x_generators(25, H_WIRES, CX)
    target = [sum(1 << q for q in range(25) if D[q] >> i & 1) for i in range(R)]   # rows of the matrix with columns D
    say(len(CX) == 37 and rank(xs) == R and rank(xs + target) == R,
        "the 37-CNOT circuit prepares the state with column set D (row spaces equal)")
    return ok


if __name__ == "__main__":
    good = True
    for f in sorted(glob.glob(os.path.join(HERE, "golay_*.qasm"))):
        good = check_golay(f) and good
    good = check_example() and good
    print("RESULT:", "all checks passed" if good else "SOME CHECK FAILED")
