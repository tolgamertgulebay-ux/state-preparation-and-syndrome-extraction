"""Checks the preparation circuits of Section 11 (Python standard library only).

Every file NAME.json of this folder holds

  checks    the rows of a check matrix H, each row as the list of its qubits (H_X for a logical zero state);
  h         the qubits that receive a Hadamard gate;
  layers    the CNOT gates as pairs [control, target], layer by layer;
  cnot, depth, fanout    the numbers quoted in the paper;
  definition    (bivariate bicycle codes and hypergraph products) the data from which H is rebuilt.

The circuit acts on the all-zero state: Hadamard gates on the qubits h, then the layers in the given order.

For every file the script checks that
  (1) no qubit occurs twice in a layer, so the number of layers is the depth of the circuit as stored;
  (2) the number of gates and the number of layers are the stored "cnot" and "depth";
  (3) the circuit prepares the uniform superposition of the row space of H. After the Hadamard gates the X-type
      stabilizers are the products of X on subsets of h, and a CNOT gate maps an X-type operator to an X-type
      operator (an X on the control spreads to the target). So a row of H stabilizes the final state exactly when
      the row, carried backwards through the circuit, is supported on h. This is tested for every row. The final
      state has as many independent X-type stabilizers as there are Hadamard gates, so when in addition
      rank H = |h| its X-type stabilizers are exactly the row space of H;
  (4) the fan-out count, the sum of (weight - 1) over those rows of H that do not lie in the span of the rows
      before them, is the stored "fanout";
  (5) where the file has a "definition", the rows of H are the rows that the definition gives.

Usage:  python check_circuits.py              all files of the folder
        python check_circuits.py NAME ...     selected files (names without .json)
"""
import json
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def bb_rows(l, m, A, B, side):
    """Rows of H_X = [A | B] (side "x") or H_Z = [B^T | A^T] (side "z") of a bivariate bicycle code.

    Cell (i, j) of the l x m torus has the index i m + j; the left block holds the qubits 0 .. lm - 1 and the right
    block lm .. 2lm - 1. A and B are lists of exponent pairs (a, b) of the monomials x^a y^b, and x^a y^b carries the
    cell (i, j) to the cell (i + a, j + b)."""
    h = l * m

    def idx(i, j):
        return (i % l) * m + (j % m)
    rows = []
    for i in range(l):
        for j in range(m):
            if side == "x":
                rows.append(sorted([idx(i + a, j + b) for a, b in A] + [h + idx(i + a, j + b) for a, b in B]))
            else:
                rows.append(sorted([idx(i - a, j - b) for a, b in B] + [h + idx(i - a, j - b) for a, b in A]))
    return rows


def hgp_rows(n1, m1, h1):
    """Rows of H_X = [H1 (x) I | I (x) H1^T] for a classical check matrix H1 with m1 rows and n1 columns, given by
    the supports of its rows. Left qubit (c, j) has the index c n1 + j, right qubit (i, b) the index n1^2 + i m1 + b;
    the row (i, j) has the left qubits (c, j) with c in row i of H1 and the right qubits (i, b) with j in row b."""
    by_col = [[b for b in range(m1) if j in set(h1[b])] for j in range(n1)]
    rows = []
    for i in range(m1):
        for j in range(n1):
            rows.append(sorted([c * n1 + j for c in h1[i]] + [n1 * n1 + i * m1 + b for b in by_col[j]]))
    return rows


def check(path):
    d = json.loads(path.read_text(encoding="utf8"))
    n, rows, hq, layers = d["n"], d["checks"], d["h"], d["layers"]
    errors = []
    # (1), (2)
    gates = 0
    for k, layer in enumerate(layers):
        used = [q for g in layer for q in g]
        if len(used) != len(set(used)):
            errors.append(f"layer {k} uses a qubit twice")
        if any(not (0 <= q < n) for q in used) or any(c == t for c, t in layer):
            errors.append(f"layer {k} has an invalid gate")
        gates += len(layer)
    if gates != d["cnot"]:
        errors.append(f"{gates} gates, stored {d['cnot']}")
    if len(layers) != d["depth"]:
        errors.append(f"{len(layers)} layers, stored {d['depth']}")
    if len(set(hq)) != len(hq) or any(not (0 <= q < n) for q in hq):
        errors.append("invalid list of Hadamard qubits")
    # (3) rows of H carried backwards through the circuit; col[q] has bit r set when row r acts on qubit q
    col = [0] * n
    for r, sup in enumerate(rows):
        for q in sup:
            col[q] ^= 1 << r
    for layer in reversed(layers):
        for c, t in layer:
            col[t] ^= col[c]
    hset = set(hq)
    outside = sum(1 for q in range(n) if q not in hset and col[q])
    if outside:
        errors.append(f"{outside} qubits without a Hadamard gate carry a pulled-back check")
    # rank of H and (4) the fan-out count: elimination of the rows in the given order
    pivot = {}
    rank = fan = 0
    for sup in rows:
        v = 0
        for q in sup:
            v ^= 1 << q
        while v:
            p = v.bit_length() - 1
            w = pivot.get(p)
            if w is None:
                pivot[p] = v
                rank += 1
                fan += len(sup) - 1
                break
            v ^= w
    if rank != len(hq):
        errors.append(f"rank {rank}, but {len(hq)} Hadamard gates")
    if fan != d["fanout"]:
        errors.append(f"fan-out count {fan}, stored {d['fanout']}")
    # (5)
    df = d.get("definition")
    defined = "-"
    if df and "A" in df:
        side = "x" if d["state"] == "zero" else "z"
        defined = "yes" if bb_rows(df["l"], df["m"], df["A"], df["B"], side) == [sorted(r) for r in rows] else "NO"
    elif df and "h1" in df:
        defined = "yes" if hgp_rows(df["n1"], df["m1"], df["h1"]) == [sorted(r) for r in rows] else "NO"
    if defined == "NO":
        errors.append("the rows of H differ from the definition")
    weights = Counter(len(r) for r in rows)
    return d, rank, fan, defined, weights, errors


def main():
    names = sys.argv[1:]
    files = [HERE / (x + ".json") for x in names] if names else sorted(HERE.glob("*.json"))
    print(f"{'file':24s} {'n':>6s} {'rows':>6s} {'rank':>6s} {'H':>6s} {'CNOT':>7s} {'depth':>6s} {'fan-out':>8s} "
          f"{'defined':>8s}  row weights           result")
    bad = 0
    t0 = time.time()
    for f in files:
        d, rank, fan, defined, weights, errors = check(f)
        ws = " ".join(f"{w}:{c}" for w, c in sorted(weights.items()))
        print(f"{f.stem:24s} {d['n']:6d} {len(d['checks']):6d} {rank:6d} {len(d['h']):6d} {d['cnot']:7d} "
              f"{d['depth']:6d} {fan:8d} {defined:>8s}  {ws:20s}  {'correct' if not errors else 'FAILED'}",
              flush=True)
        for e in errors:
            print("      " + e)
        bad += bool(errors)
    print(f"{len(files)} files, {len(files) - bad} correct, {bad} failed ({time.time() - t0:.0f} s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
