"""The good move of every class, re-checked with the second implementation (Section 6.4 of the paper, Table 4).

classes6.py moves R T TMIN writes one good move per class to family_r<R>_T<T>_moves.jsonl:
    T x u h : x is replaced by h = x + u (u in D, h not in D); good when t_min(D - x + h) = t_min(D) - 1
    A x     : x lies on a line of D and is deleted;             good when t_min(D - x)     = t_min(D)
This script checks every recorded move without classify6.exe:
  1. the move is legal (membership and the line condition, in Python);
  2. independent6.exe (separately written: line table, dense elimination, plain enumeration of all helper sets)
     computes rank and exact t_min of the resulting set; it must be R and the value a good move requires.
The t_min of the class itself is the value of the list, which independent6.py compare compares for every class.
Usage: moves_independent6.py R T [W=4]
Output: family_r<R>_T<T>_moves_independent.json; any difference is printed as MISMATCH.
"""
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(HERE / "independent6.exe")


def _block(a):
    R, recs = a
    st = Counter()
    bad = []
    masks, want = [], []
    for mask, t, kind, args in recs:
        if kind == "T" and len(args) == 3:
            x, u, h = args
            ok = x != u and (mask >> x) & 1 and (mask >> u) & 1 and not (mask >> h) & 1 and h == x ^ u and h > 0
            new, t1 = (mask & ~(1 << x)) | (1 << h), t - 1
        elif kind == "A" and len(args) == 1:
            x = args[0]
            ok = (mask >> x) & 1 and any((mask >> y) & 1 and y != x and (mask >> (x ^ y)) & 1
                                         for y in range(1, 1 << R))
            new, t1 = mask & ~(1 << x), t
        else:
            ok, new, t1 = False, 0, 0
        if not ok:
            bad.append([mask, f"illegal move {kind} {args}"])
            continue
        masks.append(new)
        want.append((mask, t, kind, t1))
    out = subprocess.run([EXE, str(R), "6"], input="\n".join(map(str, masks)) + "\n", stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True)
    lines = out.stdout.splitlines()
    if out.returncode != 0 or len(lines) != len(masks):
        return {"error": f"exit code {out.returncode}, {len(lines)} answers for {len(masks)} sets"}
    for line, (mask, t, kind, t1) in zip(lines, want):
        p = line.split()
        rk, t2 = int(p[1]), int(p[3])
        if rk != R or t2 != t1:
            bad.append([mask, f"{kind}: rank {rk}, t_min of the result {t2}, a good move needs {t1}"])
        else:
            st[f"t{t}_{kind}"] += 1
            st["ok"] += 1
    return {"st": dict(st), "bad": bad}


def main():
    R, T = int(sys.argv[1]), int(sys.argv[2])
    W = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    stem = f"family_r{R}_T{T}"
    t0 = time.time()
    recs = []
    for line in open(HERE / f"{stem}_moves.jsonl", encoding="utf8"):
        if line.strip():
            x = json.loads(line)
            recs.append((x["mask"], x["t"], x["move"], x["args"]))
    classes = sum(1 for line in open(HERE / f"{stem}.jsonl", encoding="utf8") if line.strip())
    bl = [recs[i:i + 2000] for i in range(0, len(recs), 2000)]
    tot = Counter()
    bad = []
    failed = 0
    from multiprocessing import Pool
    with Pool(W) as pool:
        for i, res in enumerate(pool.imap_unordered(_block, [(R, b) for b in bl]), 1):
            if "error" in res:
                failed += 1
                print(f"  ERROR: {res['error']}", flush=True)
                continue
            tot.update(res["st"])
            for m, why in res["bad"]:
                bad.append([m, why])
                print(f"  MISMATCH: mask {m}: {why}", flush=True)
            if i % 100 == 0:
                print(f"  Status [{time.time() - t0:6.0f}s] moves independent r={R} T={T}: block {i}/{len(bl)}, verified "
                      f"{tot['ok']}, different {len(bad)}", flush=True)
    rec = {"r": R, "T": T, "classes_in_list": classes, "moves": len(recs), "verified": tot["ok"], "different": len(bad),
           "different_examples": bad[:50], "failed_blocks": failed,
           "by_kind": {k: v for k, v in sorted(tot.items()) if k != "ok"}, "seconds": round(time.time() - t0, 1)}
    (HERE / f"{stem}_moves_independent.json").write_text(json.dumps(rec, indent=1), encoding="utf8")
    word = "identical" if not bad and not failed and tot["ok"] == len(recs) else "MISMATCH"
    print(f"done moves independent ({word}) " + json.dumps({k: v for k, v in rec.items() if k != "different_examples"}),
          flush=True)


if __name__ == "__main__":
    main()
