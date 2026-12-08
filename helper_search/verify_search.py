"""Cross-check of helper_bound.RelSearch (recursive search, Section 9.2 of the paper) against the enumeration of all
helper sets.

Random spanning point sets D in GF(2)^r, r = 3..6. For each of them the least number of helpers found by the search
(at most 3) must equal the minimum over every subset of GF(2)^r \\ D of size <= 3 (size <= 2 for r = 6).
Usage: verify_search.py TRIALS SEED
"""
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import helper_bound as ys  # noqa: E402


def spans(D, r):
    piv = {}
    for v in D:
        ys._ins(piv, v)
    return len(piv) == r


def main():
    trials, seed = int(sys.argv[1]), int(sys.argv[2])
    rng = random.Random(seed)
    hist = {}
    bad = 0
    for i in range(trials):
        r = rng.choice([3, 4, 4, 5, 5, 5, 6])
        size = rng.randint(r, min((1 << r) - 1, r + 9))
        D = rng.sample(range(1, 1 << r), size)
        if not spans(D, r):
            continue
        t_s, W = ys.RelSearch(sorted(D), r).run(3)
        t_b = ys.brute_t_rel(sorted(D), r, 3 if r <= 5 else 2)
        if r == 6 and t_b == 3:          # brute force stopped at 2 for r = 6: only "> 2" is known
            ok = t_s >= 3
        else:
            ok = t_s == t_b
        if W is not None:
            ok &= ys.deficiency(sorted(D) + W, r) == 0 and len(W) == t_s
        hist[(r, t_b)] = hist.get((r, t_b), 0) + 1
        if not ok:
            bad += 1
            print("MISMATCH", r, sorted(D), t_s, t_b, W, flush=True)
    print("checked", sum(hist.values()), "mismatches", bad)
    print({f"r={r},t={t}": c for (r, t), c in sorted(hist.items())})


if __name__ == "__main__":
    main()
