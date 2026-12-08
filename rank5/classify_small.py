"""Classes of spanning sets of points of F_2^r under GL(r, 2) for r <= 4 (Section 6.1 of the paper, Table 1).

A point is a nonzero vector of F_2^r, written as an integer 1 .. 2^r - 1. A set of points is a bit mask: bit v - 1 is
set when the point v belongs to the set. Every invertible matrix is applied to every set (for r = 4 there are 20160
matrices and 32767 nonempty sets), so the classes are found without any invariant. For every class of spanning sets
the smallest mask of its orbit and the size of the orbit are computed, and the result is compared with the list
classes_r<R>.jsonl in this folder (fields "mask" and "orbit").

The functions gl_perms, rank and orbit_reps are the ones that produced the classes of rank at most four in these
lists. For rank five the classes come from orbits5.cpp (canonical augmentation, file orbits5_classes.txt).
Usage: classify_small.py R [R ...]        (R <= 4; R = 4 takes a few seconds)
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def gl_perms(r):
    """all invertible r x r matrices over F_2, as permutations of the nonzero vectors 1..2^r-1 (index v-1)"""
    N = (1 << r) - 1
    perms = []
    for cols in itertools.permutations(range(1, N + 1), r):
        if rank(cols) < r:
            continue
        img = []
        for x in range(1, N + 1):
            y = 0
            for i in range(r):
                if (x >> i) & 1:
                    y ^= cols[i]
            img.append(y - 1)
        perms.append(img)
    return np.array(perms, dtype=np.int64)


def rank(vs):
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


def orbit_reps(r):
    N = (1 << r) - 1
    perms = gl_perms(r)
    seen = np.zeros(1 << N, dtype=bool)
    reps = []
    pw = (np.int64(1) << np.arange(N, dtype=np.int64))
    for mask in range(1, 1 << N):
        if seen[mask]:
            continue
        pts = [i for i in range(N) if (mask >> i) & 1]
        imgs = np.bitwise_or.reduce(pw[perms[:, pts]], axis=1)
        seen[imgs] = True
        if rank([p + 1 for p in pts]) < r:
            continue
        reps.append((int(imgs.min()), len(np.unique(imgs))))
    return sorted(reps, key=lambda x: (bin(x[0]).count("1"), x[0])), len(perms)


def main():
    for r in map(int, sys.argv[1:]):
        if r > 4:
            raise SystemExit("classify_small.py handles R <= 4; for R = 5 see orbits5.cpp")
        reps, order = orbit_reps(r)
        line = f"r={r}: |GL(r,2)| = {order}, classes {len(reps)}, spanning sets {sum(size for _, size in reps)}"
        path = HERE / f"classes_r{r}.jsonl"
        if path.exists():
            recs = [json.loads(x) for x in path.read_text(encoding="utf8").splitlines() if x.strip()]
            same = sorted((x["mask"], x["orbit"]) for x in recs) == sorted(reps)
            line += f"; {path.name}: {len(recs)} classes, {'identical' if same else 'DIFFERENT'}"
        print(line, flush=True)


if __name__ == "__main__":
    main()
