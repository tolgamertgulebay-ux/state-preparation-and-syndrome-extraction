"""Second implementation over EVERY class of a classes6.py classification (Section 6.4 of the paper, Table 4).

independent6.exe (separately written: line table, dense Gaussian elimination, plain enumeration of all helper sets)
recomputes for every class of the list: rank, def, exact t_min, the number of one-point helpers and the stuck test.
  run    R T [W]   run it over all level files -> family_r<R>_T<T>_independent.txt.gz ("mask def t helpers stuck" per
                   class) and totals in family_r<R>_T<T>_independent.json
  compare  R T       compare with family_r<R>_T<T>.jsonl (def, t of classify6.exe) and with family_r<R>_T<T>_stuck.json
Any difference is printed as MISMATCH.
"""
import gzip
import json
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXE = str(HERE / "independent6.exe")


def _block(a):
    R, masks = a
    out = subprocess.run([EXE, str(R), "6"], input="\n".join(map(str, masks)) + "\n", stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True)
    if out.returncode != 0:
        return None
    rows = []
    for line in out.stdout.splitlines():
        m, rk, df, t, wit, hits = line.split()
        rows.append((int(m), int(rk), int(df), int(t), int(wit), int(hits)))
    return rows


def blocks(seq, size):
    return [seq[i:i + size] for i in range(0, len(seq), size)]


def main():
    mode, R, T = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    stem = f"family_r{R}_T{T}"
    t0 = time.time()
    if mode == "run":
        W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
        masks = []
        for d in range(R + 1, 1 << R):
            f = HERE / f"{stem}_d{d}.txt"
            if not f.exists():
                break
            masks += [int(x) for x in f.read_text(encoding="utf8").split()]
        tot = Counter()
        by_t = Counter()
        failed = 0
        bl = blocks(masks, 1000)
        from multiprocessing import Pool
        tmp = HERE / f"{stem}_independent.txt.gz.tmp"
        with gzip.open(tmp, "wt", encoding="utf8") as g, Pool(W) as pool:
            for i, rows in enumerate(pool.imap(_block, [(R, b) for b in bl]), 1):
                if rows is None or len(rows) != len(bl[i - 1]):
                    failed += 1
                    print(f"  ERROR: block {i} returned no result", flush=True)
                    continue
                for m, rk, df, t, wit, hits in rows:
                    g.write(f"{m} {df} {t} {wit} {hits}\n")
                    tot["sets"] += 1
                    tot["rank_errors"] += rk != R
                    tot["with_one_point_witness"] += wit > 0
                    tot["witness_points"] += wit
                    tot["stuck"] += hits
                    by_t[t] += 1
                    if hits:
                        print(f"  STUCK (independent): mask {m}, {hits} sets", flush=True)
                if i % 100 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] independent r={R} T={T}: block {i}/{len(bl)}, {dict(tot)}", flush=True)
        if not failed:
            tmp.replace(HERE / f"{stem}_independent.txt.gz")
        rec = {"r": R, "T": T, "classes": len(masks), "totals": dict(tot), "by_t": {str(k): v for k, v in sorted(by_t.items())},
               "failed_blocks": failed, "seconds": round(time.time() - t0, 1)}
        (HERE / f"{stem}_independent.json").write_text(json.dumps(rec, indent=1), encoding="utf8")
        print("done independent " + json.dumps(rec), flush=True)
    elif mode == "compare":
        mine = {}
        with gzip.open(HERE / f"{stem}_independent.txt.gz", "rt", encoding="utf8") as g:
            for line in g:
                m, df, t, wit, hits = line.split()
                mine[int(m)] = (int(df), int(t))
        diff = same = missing = 0
        for line in open(HERE / f"{stem}.jsonl", encoding="utf8"):
            if not line.strip():
                continue
            x = json.loads(line)
            if x["mask"] not in mine:
                missing += 1
            elif mine[x["mask"]] != (x["def"], x["t"]):
                diff += 1
                if diff <= 20:
                    print(f"  MISMATCH: mask {x['mask']}: classify6 (def, t) = ({x['def']}, {x['t']}), independent {mine[x['mask']]}", flush=True)
            else:
                same += 1
        rec = json.loads((HERE / f"{stem}_independent.json").read_text(encoding="utf8"))
        res = {"classes_compared": same + diff, "same_def_and_t": same, "different": diff, "missing": missing}
        tk = HERE / f"{stem}_stuck.json"
        if tk.exists():
            a = json.loads(tk.read_text(encoding="utf8"))["totals"]
            b = {k: rec["totals"].get(k) for k in ("sets", "with_one_point_witness", "witness_points", "stuck")}
            res["stuck_totals_classify6"] = a
            res["stuck_totals_independent"] = b
            res["stuck_totals_same"] = a == b
        rec["comparison"] = res
        (HERE / f"{stem}_independent.json").write_text(json.dumps(rec, indent=1), encoding="utf8")
        word = "identical" if diff == 0 and missing == 0 and res.get("stuck_totals_same", True) else "MISMATCH"
        print(f"done independent compare ({word}) " + json.dumps(res), flush=True)
    else:
        raise SystemExit("mode?")


if __name__ == "__main__":
    main()
