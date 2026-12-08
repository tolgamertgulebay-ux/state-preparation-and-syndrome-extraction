"""Generator of the benchmark of random codes of Section 9.4 of the paper.

Code number idx (idx = 0, 1, 2, ...) belongs to the family FAMILIES[idx % 5] and is drawn with a random number
generator that is seeded with the string "20261204:idx:attempt". A code is a list [idx, family, k, m, rows]: it has
n = k + m qubits, and the subspace S of GF(2)^n has the generator matrix [I_k | A], where row i of the k x m matrix A
is the integer rows[i] (bit j is the entry in column k + j). The state is the uniform superposition of the elements
of S; its X-type stabilizers are the elements of S and its Z-type stabilizers the elements of S-perp.
Families: dense (entries 1 with probability 1/2), sparse (probability between 0.08 and 0.3), row_weight (fixed row
weight), col_weight (fixed column weight), circulant (blocks that are circulant matrices). 8 <= n <= 64, k <= 48,
m <= 48.
A draw with A = 0 or equal to an earlier code is replaced by the next attempt. Code idx therefore depends on the codes
before it, and the list has to be generated from idx = 0.

Usage: generate.py COUNT [OUTPUT.jsonl.gz]
COUNT = 1000000 gives the benchmark of the paper (the output file has about 61 MB). Without OUTPUT only the number of
codes with min(k, m) <= 6 among the first COUNT codes is printed.
"""
import gzip
import hashlib
import json
import random
import sys

MASTER = 20261204
FAMILIES = ("dense", "sparse", "row_weight", "col_weight", "circulant")


def make(idx, attempt=0):
    rng = random.Random(f"{MASTER}:{idx}:{attempt}")
    fam = FAMILIES[idx % len(FAMILIES)]
    if fam == "circulant":
        while True:
            b = rng.randint(3, 10)
            r = rng.randint(1, 48 // b)
            c = rng.randint(1, 48 // b)
            if 8 <= b * (r + c) <= 64:
                break
        k, m = b * r, b * c
        rows = [0] * k
        for bi in range(r):
            for bj in range(c):
                if rng.random() < 0.35:
                    continue
                first = rng.sample(range(b), rng.randint(1, min(3, b)))
                for s in range(b):          # row s of a circulant block: shift of the first row
                    for f in first:
                        rows[bi * b + s] |= 1 << (bj * b + (f + s) % b)
    else:
        n = rng.randint(8, 64)
        k = rng.randint(max(1, n - 48), min(48, n - 1))
        m = n - k
        if fam == "dense":
            rows = [sum(1 << j for j in range(m) if rng.random() < 0.5) for _ in range(k)]
        elif fam == "sparse":
            p = rng.uniform(0.08, 0.3)
            rows = [sum(1 << j for j in range(m) if rng.random() < p) for _ in range(k)]
        elif fam == "row_weight":
            w = rng.randint(2, max(2, min(8, m)))
            rows = [sum(1 << j for j in rng.sample(range(m), min(w, m))) for _ in range(k)]
        else:
            w = rng.randint(2, max(2, min(6, k)))
            rows = [0] * k
            for j in range(m):
                for i in rng.sample(range(k), min(w, k)):
                    rows[i] |= 1 << j
    return fam, k, m, rows


def codes(count):
    """yields the first `count` codes [idx, family, k, m, rows] of the benchmark"""
    seen = set()
    for idx in range(count):
        attempt = 0
        while True:
            fam, k, m, rows = make(idx, attempt)
            key = hashlib.sha1(f"{k},{m},{rows}".encode()).digest()
            if any(rows) and key not in seen:
                break
            attempt += 1
        seen.add(key)
        yield [idx, fam, k, m, rows]


def main():
    count = int(sys.argv[1])
    small = 0
    if len(sys.argv) > 2:
        with gzip.open(sys.argv[2], "wt", encoding="utf8") as f:
            for code in codes(count):
                small += min(code[2], code[3]) <= 6
                f.write(json.dumps(code) + "\n")
    else:
        for code in codes(count):
            small += min(code[2], code[3]) <= 6
    print(f"{count} codes, {small} with min(k, m) <= 6", flush=True)


if __name__ == "__main__":
    main()
