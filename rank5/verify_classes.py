"""Independent re-verification of the certificates of rank at most five (classes_r<R>.jsonl, Proposition 19 of the
paper). The script shares no code with the programs that produced the lists:
  1. t_min(D) by brute force: helper sets W (W disjoint from D, nonzero) by increasing size, deficiency computed from
     scratch (GF(2) rank of the triangle vectors of D u W, compared with |D u W| - r).
  2. the certificate circuit is simulated with stim's tableau simulator: H on the listed wires, then the CNOTs; every
     X stabiliser of the target and every Z stabiliser of its orthogonal complement must have expectation +1.
  3. its CNOT count must equal 2d - 2r + t_min (the bound of the reduced state, Theorem 1).
  4. the classes must cover all spanning subsets: sum of orbit sizes = number of spanning subsets of PG(r-1, 2).
Usage: verify_classes.py R [R ...]
"""
import itertools
import json
import sys
from pathlib import Path

import stim

HERE = Path(__file__).resolve().parent


def rank_vecs(vs):
    piv = {}
    for v0 in vs:
        v = v0
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                piv[h] = v
                break
            v ^= piv[h]
    return len(piv)


def deficiency(V, r):
    V = sorted(V)
    pos = {v: i for i, v in enumerate(V)}
    tri = set()
    for x, y in itertools.combinations(V, 2):
        z = x ^ y
        if z in pos:
            tri.add(sum(1 << pos[w] for w in (x, y, z)))
    return len(V) - r - rank_vecs(list(tri))


def tmin_brute(D, r):
    rest = [v for v in range(1, 1 << r) if v not in D]
    for t in range(len(rest) + 1):
        for W in itertools.combinations(rest, t):
            if deficiency(set(D) | set(W), r) == 0:
                return t, list(W)
    raise AssertionError("no helper set")


def std_values(rows, r, m):
    """wire values (columns) of the reduced state [I_r | R] in its own coordinates"""
    cols = [1 << i for i in range(r)]
    for j in range(m):
        cols.append(sum(((rows[i] >> j) & 1) << i for i in range(r)))
    return cols


def check_circuit(rows, r, m, circ):
    n = r + m
    srows = [(1 << i) | sum(((rows[i] >> j) & 1) << (r + j) for j in range(m)) for i in range(r)]
    sim = stim.TableauSimulator()
    sim.set_num_qubits(n)
    for q in circ["h"]:
        sim.h(q)
    for c, t in circ["cx"]:
        sim.cx(c, t)
    for s in srows:
        if sim.peek_observable_expectation(stim.PauliString("".join("X" if (s >> q) & 1 else "_"
                                                                     for q in range(n)))) != 1:
            return False
    # orthogonal complement: for each extra wire j, Z on wire r+j and on the pivots i with R[i][j] = 1
    for j in range(m):
        z = (1 << (r + j)) | sum(((rows[i] >> j) & 1) << i for i in range(r))
        if sim.peek_observable_expectation(stim.PauliString("".join("Z" if (z >> q) & 1 else "_"
                                                                     for q in range(n)))) != 1:
            return False
    return len(circ["h"]) == r


def main():
    for r in map(int, sys.argv[1:]):
        recs = [json.loads(line) for line in open(HERE / f"classes_r{r}.jsonl", encoding="utf8")]
        # certificates of a second pass (classes_r<R>_recheck.jsonl) replace uncertified first-pass records; they are checked the
        # same way below (stim simulation, CNOT count = bound from the brute-force t_min)
        extra = HERE / f"classes_r{r}_recheck.jsonl"
        merged = 0
        if extra.exists():
            fix = {}
            for line in extra.read_text(encoding="utf8").splitlines():
                y = json.loads(line)
                if y["status"] == "certified":
                    fix[y["mask"]] = y
            for x in recs:
                if x["status"] != "certified" and x["mask"] in fix:
                    x["status"], x["circuit"] = "certified", fix[x["mask"]]["circuit"]
                    x["S_t"] = fix[x["mask"]]["S_t"]
                    merged += 1
        N = (1 << r) - 1
        if r <= 4:      # direct count
            spanning = sum(1 for mask in range(1, 1 << N)
                           if rank_vecs([i + 1 for i in range(N) if (mask >> i) & 1]) == r)
        else:           # Moebius inversion on the subspace lattice (checked against the direct count for r <= 4)
            def qb(n, k):
                num = den = 1
                for i in range(k):
                    num *= 2 ** (n - i) - 1
                    den *= 2 ** (i + 1) - 1
                return num // den
            spanning = sum(qb(r, j) * (-1) ** (r - j) * 2 ** ((r - j) * (r - j - 1) // 2) * 2 ** (2 ** j - 1)
                           for j in range(r + 1))
        cover = sum(x["orbit"] for x in recs)
        ok = bad = 0
        for x in recs:
            if x["status"] != "certified":
                continue
            cols = std_values(x["rows"], r, x["m"])
            D = sorted(set(cols))
            t, W = tmin_brute(D, r)
            bound = 2 * len(D) - 2 * r + t
            good = check_circuit(x["rows"], r, x["m"], x["circuit"]) and len(x["circuit"]["cx"]) == bound \
                and t == x["S_t"]
            ok += good
            bad += not good
            if not good:
                print("  ERROR", r, x["mask"], t, x["S_t"], bound, len(x["circuit"]["cx"]))
        print(f"r={r}: {len(recs)} classes, sum of orbit sizes {cover} / spanning sets {spanning} "
              f"({'complete' if cover == spanning else 'INCOMPLETE'}), certificates correct {ok}, wrong {bad}, "
              f"uncertified {sum(1 for x in recs if x['status'] != 'certified')} "
              f"(taken from the second pass: {merged})", flush=True)


if __name__ == "__main__":
    main()
