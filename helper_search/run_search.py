"""Runs the search for the least number of helpers on one side of a code of Table 5 (Section 9.2 of the paper).

The point sets are read from table5_sides.json. For every code it holds the generator matrices (rows as integers,
bit q = qubit q) and the four sides
    Hx       the code S of the logical zero state            Hz+Lz    its dual code
    Hx+Lx    the code S of the logical plus state            Hz       its dual code
each with r = rank, a = number of nonzero columns, d = number of distinct nonzero columns, base = a + d - 2r and the
set D of the distinct nonzero columns of a generator matrix (points of F_2^r as integers).

Usage: run_search.py list
       run_search.py CODE SIDE TMAX [--gain] [--python] [--brute] [--cap=NODES]
  default   complete_search.exe, candidates in the order of the Python implementation (same number of nodes)
  --gain    complete_search.exe with the candidates ordered by their gain (other node counts, often faster)
  --python  helper_bound.CompleteSearch
  --brute   brute_force.exe: every set of at most TMAX points outside D (needs d + TMAX <= 64 and r <= 20)
Build:  g++ -O3 -std=c++17 -march=native -o complete_search.exe complete_search.cpp
        g++ -O3 -std=c++17 -march=native -o brute_force.exe brute_force.cpp
Output: one JSON line: the least size t <= TMAX of a witness (null if there is none), the witness, the number of
nodes (or of sets examined) and whether the answer is certified (case (B) excluded at every node). When it is
certified, t_min = t if a witness was found and t_min > TMAX otherwise, and "cnot_bound" is the resulting value of
(or lower bound for) a + d - 2r + t_min. A witness that is found is checked again: deficiency(D u W) = 0.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import helper_bound as hb  # noqa: E402

DATA = json.loads((HERE / "table5_sides.json").read_text(encoding="utf8"))["codes"]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = [a for a in sys.argv[1:] if a.startswith("--")]
    if not args or args[0] == "list":
        for key, c in DATA.items():
            print(f"{key:12s} {c['label']:28s} n={c['n']:3d}  "
                  + "  ".join(f"{s}: r={v['r']} a={v['a']} d={v['d']}" for s, v in c["sides"].items()))
        return
    key, side, tmax = args[0], args[1], int(args[2])
    cap = next((int(o.split("=")[1]) for o in opts if o.startswith("--cap=")), 10 ** 12)
    s = DATA[key]["sides"][side]
    D, r = s["D"], s["r"]
    t0 = time.time()
    if "--brute" in opts:
        inp = f"{r} {len(D)} {' '.join(map(str, D))} {tmax}\n"
        out = subprocess.run([str(HERE / "brute_force.exe")], input=inp, stdout=subprocess.PIPE, text=True).stdout.split()
        if len(out) != 2:
            raise SystemExit("brute_force.exe failed")
        res = {"engine": "brute force", "t": int(out[0]) if int(out[0]) <= tmax else None, "witness": None,
               "sets_examined": int(out[1]), "certified": True}
    elif "--python" in opts:
        cs = hb.CompleteSearch(D, r, node_cap=cap)
        t, W, cert = cs.run_complete(tmax)
        res = {"engine": "python", "t": t if t <= tmax else None, "witness": W, "nodes": cs.nodes, "certified": cert,
               "uncertified_nodes": cs.uncertified}
    else:
        mode = 1 if "--gain" in opts else 0
        inp = f"{r} {len(D)} {' '.join(map(str, D))} {tmax} {cap} {mode}\n"
        out = subprocess.run([str(HERE / "complete_search.exe")], input=inp, stdout=subprocess.PIPE, text=True).stdout.split()
        if "witness" not in out:
            raise SystemExit("complete_search.exe failed: " + " ".join(out))
        v = {out[i]: int(out[i + 1]) for i in range(0, out.index("witness"), 2)}
        W = list(map(int, out[out.index("witness") + 1:]))
        res = {"engine": "c++ (gain order)" if mode else "c++", "t": v["t"] if 0 <= v["t"] <= tmax else None,
               "witness": W or None, "nodes": v["nodes"], "certified": bool(v["certified"]) and not v["timeout"],
               "uncertified_nodes": v["uncertified"], "node_cap_reached": bool(v["timeout"])}
    if res["witness"]:
        res["witness_checked"] = hb.deficiency(sorted(D) + list(res["witness"]), r) == 0 and not set(res["witness"]) & set(D)
    res.update({"code": key, "side": side, "r": r, "a": s["a"], "d": s["d"], "base": s["base"], "tmax": tmax,
                "seconds": round(time.time() - t0, 1)})
    if res["certified"] and not res.get("node_cap_reached"):
        # certified: t_min = t when a witness was found, t_min > TMAX otherwise
        res["cnot_bound"] = s["base"] + (res["t"] if res["t"] is not None else tmax + 1)
        res["cnot_bound_is"] = "a + d - 2r + t_min" if res["t"] is not None else "a lower bound for a + d - 2r + t_min"
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
