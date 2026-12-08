"""Section 9.5: CNOT circuits for a linear map with free order of the output wires.

A basis X of F_2^n (a set of n vectors, written as integers: bit i is coordinate i) stands for the linear maps whose
output wires carry the elements of X in some order.  E is the set of unit vectors.  Proposition 27 of the paper:
every CNOT circuit for X has at least |X - E| + t_min(E u X) gates, where t_min(D) is the least number of points
that must be added to D to obtain a set of deficiency zero (Section 2.2).

Data: linear_n<n>.txt for n = 2 .. 6, one line per orbit of bases under permutations of the coordinates:

    v_1 .. v_n  optimum  orbit_size  t_min  w_1 .. w_t

v_1 .. v_n   the lexicographically smallest image of the basis (sorted), as printed by bfs_bases.cpp
optimum      least number of CNOT gates, by the breadth-first search of bfs_bases.cpp
orbit_size   number of bases in the orbit
t_min        least number of helpers of E u X, by complete enumeration (../helper_search/brute_force.cpp)
w_1 .. w_t   one set of t_min helpers

    python check_linear.py                      checks the files and prints the numbers of Section 9.5
    python check_linear.py --bfs                also recomputes the optima for n <= 5 by a search in Python
    python check_linear.py --bfs-file F         also compares the lines of linear_n6.txt with F = output of "bfs_bases 6"
    python check_linear.py --tmin [--jobs J]    also recomputes every t_min: with ../helper_search/brute_force.exe if
                                                it has been built (seconds), otherwise in Python (n = 6: about two
                                                minutes with --jobs 6, correspondingly longer on one core)
    python check_linear.py --ordered            also the count for a prescribed order of the outputs, n = 4

Checked without options: every listed set is a basis, the orbit sizes add up to |GL(n,2)| / n!, every helper set
gives deficiency zero and is disjoint from E u X, bound <= optimum, and the numbers of Section 9.5.
Exit code 1 if a check fails.
"""
import itertools
import math
import subprocess
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent

# numbers of Section 9.5: n -> (bases, orbits, largest optimum, {optimum - bound: (orbits, bases)})
PAPER = {
    2: (3, 2, 1, {0: (2, 3)}),
    3: (28, 7, 3, {0: (7, 28)}),
    4: (840, 51, 6, {0: (50, 834), 1: (1, 6)}),
    5: (83328, 885, 8, {0: (852, 81008), 1: (33, 2320)}),
    6: (27998208, 44206, 12, {0: (41224, 26252917), 1: (2968, 1743110), 2: (14, 2181)}),
}
ORDERED_N4 = (20160, 1772)          # matrices of GL(4,2); those whose optimum equals the bound of their column set


def rank_of(vecs):
    piv = {}
    r = 0
    for v in vecs:
        while v:
            h = v.bit_length() - 1
            if h in piv:
                v ^= piv[h]
            else:
                piv[h] = v
                r += 1
                break
    return r


def deficiency(points, r):
    """|V| - r - rank of the lines {x, y, x + y} of V, for a spanning set V of nonzero vectors of F_2^r."""
    pts = sorted(points)
    idx = {p: i for i, p in enumerate(pts)}
    lines = []
    for i, x in enumerate(pts):
        for j in range(i):
            k = idx.get(x ^ pts[j])
            if k is not None and k < j:
                lines.append((1 << i) | (1 << j) | (1 << k))
    return len(pts) - r - rank_of(lines)


def read(n):
    rows = []
    for ln in open(HERE / f"linear_n{n}.txt", encoding="ascii"):
        v = list(map(int, ln.split()))
        if v:
            rows.append((tuple(v[:n]), v[n], v[n + 1], v[n + 2], tuple(v[n + 3:])))
    return rows


def gl_order(n):
    return math.prod((1 << n) - (1 << i) for i in range(n))


def least_helpers(args):
    """Least size of a helper set of D by complete enumeration of the sets of points outside D."""
    D, r, upto = args
    if deficiency(D, r) == 0:
        return 0
    rest = [v for v in range(1, 1 << r) if v not in D]
    for s in range(1, upto + 1):
        for W in itertools.combinations(rest, s):
            if deficiency(set(D) | set(W), r) == 0:
                return s
    return upto + 1


def check_files():
    ok = True
    table = {}
    for n in range(2, 7):
        rows = read(n)
        E = {1 << i for i in range(n)}
        gaps, gapw = Counter(), Counter()
        for X, opt, size, t, W in rows:
            D = E | set(X)
            good = (len(set(X)) == n and rank_of(X) == n and list(X) == sorted(X) and math.factorial(n) % size == 0
                    and len(W) == t and len(set(W)) == t and not (set(W) & D) and all(0 < w < (1 << n) for w in W)
                    and deficiency(D | set(W), n) == 0)
            bound = len(set(X) - E) + t
            if not good or bound > opt:
                print(f"n = {n}: line of {X} fails")
                ok = False
            gaps[opt - bound] += 1
            gapw[opt - bound] += size
        bases = sum(r[2] for r in rows)
        got = (bases, len(rows), max(r[1] for r in rows), {g: (gaps[g], gapw[g]) for g in sorted(gaps)})
        table[n] = got
        if bases * math.factorial(n) != gl_order(n) or got != PAPER[n]:
            print(f"n = {n}: numbers differ from the paper: {got}")
            ok = False
    print("n   bases      orbits  largest  bound attained: orbits, bases, share      optimum - bound = 1      = 2")
    for n, (bases, orbits, mx, g) in table.items():
        a = g.get(0, (0, 0))
        b = g.get(1, (0, 0))
        c = g.get(2, (0, 0))
        print(f"{n}  {bases:9d}  {orbits:6d}  {mx:7d}  {a[0]:6d}  {a[1]:9d}  {100 * a[1] / bases:7.2f} %"
              f"   {b[0]:6d}  {b[1]:8d}   {c[0]:4d}  {c[1]:5d}")
    # the two examples of the text
    r4 = [r for r in read(4) if r[1] - (len(set(r[0]) - {1, 2, 4, 8}) + r[3]) == 1]
    D4 = {1, 2, 4, 8, 7, 11}
    single = [w for w in range(1, 16) if w not in D4 and deficiency(D4 | {w}, 4) == 0]
    ex4 = len(r4) == 1 and r4[0][0] == (1, 2, 7, 11) and r4[0][1] == 4 and r4[0][3] == 1 and single == [3]
    r6 = [r for r in read(6) if r[1] == 12]
    ex6 = len(r6) == 1 and r6[0][0] == (31, 47, 55, 59, 61, 62) and r6[0][2] == 1 and r6[0][3] == 4
    print("example n = 4 ({e1, e2, e1+e2+e3, e1+e2+e4}: bound 3, optimum 4, only single helper e1+e2):", ex4)
    print("example n = 6 (the six vectors of weight five: bound 10, optimum 12, the only basis with optimum 12):", ex6)
    return ok and ex4 and ex6


def check_bfs():
    """Breadth-first search over the bases of F_2^n as sets, n <= 5, from the unit vectors; one move = one CNOT."""
    ok = True
    for n in range(2, 6):
        E = tuple(1 << i for i in range(n))
        dist = {E: 0}
        frontier = [E]
        while frontier:
            nxt = []
            for s in frontier:
                d = dist[s] + 1
                for i in range(n):
                    for j in range(n):
                        if i != j:
                            t = list(s)
                            t[i] ^= s[j]
                            k = tuple(sorted(t))
                            if k not in dist:
                                dist[k] = d
                                nxt.append(k)
            frontier = nxt
        perms = [[sum(((v >> i) & 1) << p[i] for i in range(n)) for v in range(1 << n)]
                 for p in itertools.permutations(range(n))]
        seen = set()
        good = True
        for X, opt, size, _, _ in read(n):
            orbit = {tuple(sorted(pm[v] for v in X)) for pm in perms}
            good &= (len(orbit) == size and min(orbit) == X and not (orbit & seen)
                     and all(dist.get(b) == opt for b in orbit))
            seen |= orbit
        good &= len(seen) == len(dist)
        print(f"search in Python, n = {n}: {len(dist)} bases, optima and orbits as in the file: {good}")
        ok &= good
    return ok


def check_bfs_file(path):
    mine = sorted(r[0] + (r[1], r[2]) for r in read(6))
    other = sorted(tuple(map(int, ln.split())) for ln in open(path) if ln.strip())
    good = mine == other
    print(f"linear_n6.txt against {path}: {len(other)} lines, identical: {good}")
    return good


def check_tmin(jobs):
    exe = HERE.parent / "helper_search" / "brute_force.exe"
    if not exe.exists():
        exe = HERE.parent / "helper_search" / "brute_force"
    ok = True
    for n in range(2, 7):
        rows = read(n)
        E = {1 << i for i in range(n)}
        sets = [sorted(E | set(r[0])) for r in rows]
        if exe.exists():
            inp = "".join(f"{n} {len(D)} {' '.join(map(str, D))} 8\n" for D in sets)
            out = subprocess.run([str(exe)], input=inp, stdout=subprocess.PIPE, text=True, check=True).stdout
            got = [int(ln.split()[0]) for ln in out.splitlines() if ln.strip()]
            how = "brute_force"
        else:
            tasks = [(D, n, r[3]) for D, r in zip(sets, rows)]
            if jobs > 1:
                from multiprocessing import Pool
                with Pool(jobs) as pool:
                    got = pool.map(least_helpers, tasks, chunksize=64)
            else:
                got = [least_helpers(t) for t in tasks]
            how = "enumeration in Python"
        good = got == [r[3] for r in rows]
        print(f"t_min recomputed ({how}), n = {n}: {len(rows)} orbits, as in the file: {good}")
        ok &= good
    return ok


def check_ordered():
    n = 4
    E = tuple(1 << i for i in range(n))
    dist = {E: 0}
    frontier = [E]
    while frontier:
        nxt = []
        for s in frontier:
            d = dist[s] + 1
            for i in range(n):
                for j in range(n):
                    if i != j:
                        t = list(s)
                        t[i] ^= s[j]
                        t = tuple(t)
                        if t not in dist:
                            dist[t] = d
                            nxt.append(t)
        frontier = nxt
    perms = [[sum(((v >> i) & 1) << p[i] for i in range(n)) for v in range(1 << n)]
             for p in itertools.permutations(range(n))]
    bound = {r[0]: len(set(r[0]) - set(E)) + r[3] for r in read(n)}
    tight = 0
    for M, d in dist.items():
        b = bound[min(tuple(sorted(pm[v] for v in M)) for pm in perms)]
        if b > d:
            print("bound above the optimum for", M)
            return False
        tight += b == d
    good = (len(dist), tight) == ORDERED_N4
    print(f"prescribed order, n = 4: {len(dist)} matrices, optimum equal to the bound of the column set for {tight}:"
          f" {good}")
    return good


def main():
    a = sys.argv[1:]
    ok = check_files()
    if "--bfs" in a:
        ok &= check_bfs()
    if "--bfs-file" in a:
        ok &= check_bfs_file(a[a.index("--bfs-file") + 1])
    if "--tmin" in a:
        ok &= check_tmin(int(a[a.index("--jobs") + 1]) if "--jobs" in a else 1)
    if "--ordered" in a:
        ok &= check_ordered()
    print("all checks passed" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
