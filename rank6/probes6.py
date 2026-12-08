"""Completeness probes for a classes6.py classification (Section 6.4 of the paper, Table 4).

The list family_r<R>_T<T>_d<d>.txt claims to hold EVERY class of spanning sets with t_min >= T. Comparing subset totals
with random sampling would only show errors of about one percent. These probes test membership directly:
  cert     canonical certificates of every class of the list -> family_r<R>_T<T><SUFFIX>_cert.bin (16 bytes each, sorted)
  uniform  uniform random d-subsets; each one that spans and has t_min >= T must have its certificate in the list.
           A list that misses a fraction e of the subsets of some size is caught by every probe with probability e.
  neighbours    for random classes D of every level: EVERY set D + x with x on a line of D + x and t_min >= T (no least-key
           rule), and every D - x with x on a line of D, must be in the list. The generation rule of classify6.exe keeps
           one parent per class; this probe checks the result without that rule.
  equal     the certificate files of two runs (suffixes SUFFIX1, SUFFIX2) hold the same classes
  sublist the classes of the T list whose exact t_min is >= T2 (family_r<R>_T<T>.jsonl) against the separate T2 list
           (its cert file): the two must hold the same classes
Usage: probes6.py cert R T [W] | uniform R T DMIN DMAX COUNT SEED [W] | neighbours R T PER_LEVEL SEED [W]
       probes6.py equal R T SUFFIX1 SUFFIX2          (suffix "-" = none; CLASSIFY6_SUFFIX selects the list for the other modes)
       probes6.py sublist R T T2 [W]
Output: one "done" line and family_r<R>_T<T><SUFFIX>_probe.json (appended list of runs).
"""
import json
import os
import random
import sys
import time
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import classes6 as S  # noqa: E402


def cert_file(R, T, suffix):
    return HERE / f"family_r{R}_T{T}{suffix}_cert.bin"


def load_certs(R, T, suffix):
    raw = cert_file(R, T, suffix).read_bytes()
    return set(raw[i:i + 16] for i in range(0, len(raw), 16))


def _cert_block(masks):
    return [S.cert(m) for m in masks]


def _uniform_block(a):
    R, T, d, count, seed = a
    rng = random.Random(seed)
    N = (1 << R) - 1
    masks = []
    for _ in range(count):
        m = 0
        for p in rng.sample(range(1, N + 1), d):
            m |= 1 << p
        masks.append(m)
    keep = []
    for line in S.run_exe(["filter", R, T], masks).splitlines():
        m, rk, df, t = line.split()
        if int(rk) == R and int(t) >= T:
            keep.append(int(m))
    return d, count, [(m, S.cert(m)) for m in keep]


def _neighbour_block(a):
    R, T, masks = a
    N = (1 << R) - 1
    out = []
    for D in masks:
        pts = [p for p in range(1, N + 1) if (D >> p) & 1]
        sums = set(x ^ y for i, x in enumerate(pts) for y in pts[i + 1:])
        up = [D | (1 << x) for x in sorted(sums) if not (D >> x) & 1]
        down = [D & ~(1 << x) for x in pts if any(((x ^ y) != 0 and (D >> (x ^ y)) & 1) for y in pts if y != x)]
        kids = []
        for line in S.run_exe(["filter", R, T], up).splitlines() if up else []:
            m, rk, df, t = line.split()
            if int(t) >= T:
                kids.append(int(m))
        bad_down = 0
        for line in S.run_exe(["filter", R, T], down).splitlines() if down else []:
            m, rk, df, t = line.split()
            if int(rk) != R or int(t) < T:
                bad_down += 1  # would contradict the monotonicity lemma
        out.append((D, [(m, S.cert(m)) for m in kids], [(m, S.cert(m)) for m in down], bad_down))
    return out


def append_json(path, rec):
    old = json.loads(path.read_text(encoding="utf8")) if path.exists() else []
    old.append(rec)
    path.write_text(json.dumps(old, indent=1), encoding="utf8")


def main():
    mode, R, T = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    suffix = S.SUFFIX
    t0 = time.time()
    from multiprocessing import Pool
    stem = f"family_r{R}_T{T}{suffix}"
    if mode == "equal":
        e1, e2 = ("" if x == "-" else x for x in sys.argv[4:6])
        c1, c2 = load_certs(R, T, e1), load_certs(R, T, e2)
        print(f"done equal r={R} T={T}: '{e1}' {len(c1)} classes, '{e2}' {len(c2)} classes, common {len(c1 & c2)}, "
              f"in one list only {len(c1 ^ c2)}", flush=True)
        append_json(HERE / f"family_r{R}_T{T}{e1}_probe.json",
                    {"mode": "equal", "r": R, "T": T, "suffix1": e1, "suffix2": e2, "classes1": len(c1),
                     "classes2": len(c2), "common": len(c1 & c2), "only_one": len(c1 ^ c2),
                     "seconds": round(time.time() - t0, 1)})
        return
    if mode == "sublist":
        T2 = int(sys.argv[4])
        W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
        rows = [json.loads(x) for x in open(HERE / f"{stem}.jsonl", encoding="utf8") if x.strip()]
        sub = [x["mask"] for x in rows if x["t"] >= T2]
        with Pool(W, initializer=S.setup, initargs=(R,)) as pool:
            mine = set(c for res in pool.imap(_cert_block, S.blocks(sub, 200)) for c in res)
        theirs = load_certs(R, T2, suffix)
        rec = {"mode": mode, "r": R, "T": T, "T2": T2, "classes_with_t_ge_T2": len(sub), "distinct": len(mine),
               "T2_list": len(theirs), "common": len(mine & theirs), "only_in_one": len(mine ^ theirs),
               "seconds": round(time.time() - t0, 1)}
        append_json(HERE / f"{stem}_probe.json", rec)
        print("done probe " + json.dumps(rec), flush=True)
        return
    levels = S.read_levels(R, T)
    if mode == "cert":
        W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
        allm = [m for d in sorted(levels) for m in levels[d]]
        certs = []
        bl = S.blocks(allm, 500)
        with Pool(W, initializer=S.setup, initargs=(R,)) as pool:
            for i, res in enumerate(pool.imap(_cert_block, bl), 1):
                certs += res
                if i % 400 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] cert r={R} T={T}{suffix}: block {i}/{len(bl)}", flush=True)
        distinct = sorted(set(certs))
        tmp = Path(str(cert_file(R, T, suffix)) + ".tmp")
        tmp.write_bytes(b"".join(distinct))
        os.replace(tmp, cert_file(R, T, suffix))
        print(f"done cert r={R} T={T}{suffix}: {len(allm)} classes, {len(distinct)} distinct certificates "
              f"({'all classes distinct' if len(distinct) == len(allm) else 'ERROR: TWO CLASSES WITH THE SAME CERTIFICATE'}), {time.time() - t0:.0f} s",
              flush=True)
        return
    known = load_certs(R, T, suffix)
    if mode == "uniform":
        dmin, dmax, count, seed = (int(x) for x in sys.argv[4:8])
        W = int(sys.argv[8]) if len(sys.argv) > 8 else 4
        per = 500
        jobs = [(R, T, d, min(per, count - i), seed * 1000003 + d * 7919 + i) for d in range(dmin, dmax + 1)
                for i in range(0, count, per)]
        by_d = {}
        missing = []
        with Pool(W, initializer=S.setup, initargs=(R,)) as pool:
            for i, (d, n, res) in enumerate(pool.imap_unordered(_uniform_block, jobs), 1):
                e = by_d.setdefault(d, [0, 0, 0])
                e[0] += n
                e[1] += len(res)
                for m, c in res:
                    if c not in known:
                        e[2] += 1
                        missing.append(m)
                        print(f"  ERROR not in the list: d={d} mask {m}", flush=True)
                if i % 200 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] probe uniform r={R} T={T}: job {i}/{len(jobs)}, probes in the family "
                          f"{sum(v[1] for v in by_d.values())}, not in the list {len(missing)}", flush=True)
        rec = {"mode": mode, "r": R, "T": T, "dmin": dmin, "dmax": dmax, "count_per_size": count, "seed": seed,
               "probes_in_family": sum(v[1] for v in by_d.values()), "missing": len(missing), "missing_masks": missing[:50],
               "by_d": {str(d): v for d, v in sorted(by_d.items())}, "seconds": round(time.time() - t0, 1)}
    elif mode == "neighbours":
        per_level, seed = int(sys.argv[4]), int(sys.argv[5])
        W = int(sys.argv[6]) if len(sys.argv) > 6 else 4
        rng = random.Random(seed)
        sample = []
        for d in sorted(levels):
            v = levels[d]
            sample += v if len(v) <= per_level else rng.sample(v, per_level)
        rng.shuffle(sample)
        st = Counter()
        missing = []
        bl = S.blocks(sample, 10)
        with Pool(W, initializer=S.setup, initargs=(R,)) as pool:
            for i, res in enumerate(pool.imap_unordered(_neighbour_block, [(R, T, b) for b in bl]), 1):
                for D, kids, down, bad_down in res:
                    st["classes"] += 1
                    st["children"] += len(kids)
                    st["deletions"] += len(down)
                    st["deletions_outside_family"] += bad_down
                    for m, c in kids + down:
                        if c not in known:
                            st["missing"] += 1
                            missing.append(m)
                            print(f"  ERROR not in the list: mask {m} (neighbour of {D})", flush=True)
                if i % 100 == 0:
                    print(f"  Status [{time.time() - t0:6.0f}s] probe neighbours r={R} T={T}: block {i}/{len(bl)}, {dict(st)}", flush=True)
        st.setdefault("missing", 0)
        rec = {"mode": mode, "r": R, "T": T, "per_level": per_level, "seed": seed, "status": dict(st),
               "missing_masks": missing[:50], "seconds": round(time.time() - t0, 1)}
    else:
        raise SystemExit("mode?")
    append_json(HERE / f"{stem}_probe.json", rec)
    print("done probe " + json.dumps({k: v for k, v in rec.items() if k not in ("by_d", "missing_masks")}), flush=True)


if __name__ == "__main__":
    main()
