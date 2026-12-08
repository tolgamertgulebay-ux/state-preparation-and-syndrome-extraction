"""Checks the schedule with six gate steps for the [[108,12,6]] code of Section 14.4 (Python standard library only).

  six_steps_108_12_6.json   "x"[g] and "z"[g]: the six gates of X check g and of Z check g as [data qubit, step]
  codes.json                the code: "l", "m" and the exponent pairs of the monomials of A and B

Numbering. The monomial x^i y^j has the number i m + j. The data qubits of the left block have the numbers
0 .. l m - 1, those of the right block l m .. 2 l m - 1. X check g = x^i y^j acts on the left qubits g a for the
terms a of A and on the right qubits g b for the terms b of B (H_X = [A | B]); Z check g acts on the left qubits
g / b and on the right qubits g / a (H_Z = [B^T | A^T]). The check qubit of an X check is the control of its six
gates, the check qubit of a Z check is the target of its six gates. All check qubits are reset before step 0 and
measured after step 5, so a round has six gate steps and one step with measurements and resets.

The script tests that
  1. the matrices built from the polynomials have 108 columns, rows and columns of weight six and three,
     H_X H_Z^T = 0, and 12 logical qubits;
  2. the gates of the schedule are exactly the pairs (check, qubit) of the two matrices, each of them once;
  3. the steps are 0 .. 5 and no qubit, data or check, has two gates in one step;
  4. every measurement measures its check: the X on the check qubit of X check g, taken backwards through all
     gates, is that X times the X check g on the data qubits and nothing else, and the same holds for Z.
It also prints which of the nine products A_i B_j coincide and whether the schedule is uniform.

Usage:  python check_six_steps.py
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAME = "[[108,12,6]]"


def rank(rows):
    rows, r = list(rows), 0
    for bit in range(max(rows).bit_length() if rows else 0):
        piv = next((i for i in range(r, len(rows)) if rows[i] >> bit & 1), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> bit & 1:
                rows[i] ^= rows[r]
        r += 1
    return r


def main():
    code = next(c for c in json.loads((HERE / "codes.json").read_text(encoding="utf8")) if c["code"] == NAME)
    sched = json.loads((HERE / "six_steps_108_12_6.json").read_text(encoding="utf8"))
    assert sched["code"] == NAME
    l, m, A, B, T = code["l"], code["m"], code["A"], code["B"], sched["steps"]
    half = l * m
    n = 2 * half

    def num(i, j):
        return (i % l) * m + j % m

    # 1. the code
    hx = [{num(i + a, j + b) for a, b in A} | {half + num(i + a, j + b) for a, b in B}
          for i in range(l) for j in range(m)]
    hz = [{num(i - a, j - b) for a, b in B} | {half + num(i - a, j - b) for a, b in A}
          for i in range(l) for j in range(m)]
    bits = [[sum(1 << q for q in row) for row in h] for h in (hx, hz)]
    k = n - rank(bits[0]) - rank(bits[1])
    row_weights = sorted({len(row) for row in hx + hz})
    col_weights = sorted({sum(q in row for row in h) for h in (hx, hz) for q in range(n)})
    commute = all(len(a & b) % 2 == 0 for a in hx for b in hz)
    print(f"code {NAME}: l = {l}, m = {m}, n = {n}, k = {k}, row weights {row_weights}, "
          f"column weights of H_X and of H_Z {col_weights}, H_X H_Z^T = 0: {commute}")
    assert n == 108 and k == 12 and row_weights == [6] and col_weights == [3] and commute

    # the nine products A_i B_j
    prod = {}
    for i, (a1, a2) in enumerate(A):
        for j, (b1, b2) in enumerate(B):
            prod.setdefault(((a1 + b1) % l, (a2 + b2) % m), []).append(f"A_{i + 1} B_{j + 1}")
    same = [" = ".join(v) + f" = x^{e[0]} y^{e[1]}" for e, v in sorted(prod.items()) if len(v) > 1]
    overlaps = sorted({len(a & b) for a in hx for b in hz})
    print(f"products A_i B_j: {len(prod)} different values; coinciding: {'; '.join(same) if same else 'none'}; "
          f"sizes of the overlaps of an X check with a Z check: {overlaps}")

    # 2. and 3. the gates
    x, z = sched["x"], sched["z"]
    assert len(x) == half and len(z) == half
    edges = all(sorted(q for q, _ in x[g]) == sorted(hx[g]) for g in range(half)) and \
        all(sorted(q for q, _ in z[g]) == sorted(hz[g]) for g in range(half))
    steps = sorted({t for part in (x, z) for gates in part for _, t in gates})
    busy, clashes = set(), 0
    for kind, part in (("x", x), ("z", z)):
        for g, gates in enumerate(part):
            for q, t in gates:
                for qubit in ((kind, g), q):
                    clashes += (qubit, t) in busy
                    busy.add((qubit, t))
    print(f"gates: {sum(map(len, x))} of X checks, {sum(map(len, z))} of Z checks; exactly the pairs of the check "
          f"matrices: {edges}; steps {steps}; qubits with two gates in one step: {clashes}")
    assert edges and steps == list(range(T)) and T == 6 and clashes == 0

    # 4. backward propagation. CNOT(c, t) maps X_c to X_c X_t and Z_t to Z_c Z_t; it is its own inverse.
    gates = sorted([(t, ("x", g), q) for g in range(half) for q, t in x[g]] +
                   [(t, q, ("z", g)) for g in range(half) for q, t in z[g]], key=lambda e: e[0])
    bad = 0
    for g in range(half):
        sup = {("x", g)}
        for _, c, t in reversed(gates):
            if c in sup:
                sup ^= {t}
        bad += sup != {("x", g)} | hx[g]
        sup = {("z", g)}
        for _, c, t in reversed(gates):
            if t in sup:
                sup ^= {c}
        bad += sup != {("z", g)} | hz[g]
    print(f"measurements: {2 * half - bad} of {2 * half} measure exactly their check")
    assert bad == 0

    # uniform or not: the list of (term, step) of every check
    def terms(part, kind):
        out = set()
        for g in range(half):
            i, j = divmod(g, m)
            row = []
            for q, t in part[g]:
                side, e = divmod(q, half)
                d = ((e // m - i) % l, (e % m - j) % m) if kind == "x" else ((i - e // m) % l, (j - e % m) % m)
                row.append((side, d, t))
            out.add(tuple(sorted(row)))
        return len(out)
    ux, uz = terms(x, "x"), terms(z, "z")
    print(f"different lists of (term, step): {ux} among the {half} X checks, {uz} among the {half} Z checks "
          f"(a uniform schedule has one of each)")
    print(f"valid schedule with {T} gate steps for the {NAME} code: True")


if __name__ == "__main__":
    main()
