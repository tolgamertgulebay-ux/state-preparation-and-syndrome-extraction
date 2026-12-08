"""Cross-check of stuck_sat.py with a second, independently implemented SAT solver (default Glucose 4).

The static CNF of stuck_sat.build (criterion configurations at rank r with |D| = d) is solved again; for r = 6 every
d in 22..40 was UNSAT with CaDiCaL already in the first round, so no lazy cuts are involved and the CNF alone decides.
Optionally writes the CNF in DIMACS form (for an external proof-producing solver and DRAT checker).
Usage: stuck_sat_cross.py solver r d1 [d2 ...] [--dimacs]
Output: stuck_sat_cross.jsonl, stuck_search_log.txt.
"""
import json
import sys
import time
from pathlib import Path

from pysat.formula import CNF
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stuck_search as ea  # noqa: E402
from stuck_sat import build  # noqa: E402


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    dimacs = "--dimacs" in sys.argv
    name, r, ds = args[0], int(args[1]), [int(x) for x in args[2:]]
    for d in ds:
        t0 = time.time()
        cls, pts, L, dmin, dmax, npasch = build(r, d)
        if dimacs:
            CNF(from_clauses=cls).to_file(str(HERE / f"stuck_sat_r{r}_d{d}.cnf"))
        with Solver(name=name, bootstrap_with=cls) as s:
            ok = s.solve()
        st = "sat" if ok else "unsat"
        rec = {"solver": name, "r": r, "d": d, "status": st, "clauses": len(cls), "seconds": round(time.time() - t0)}
        with open(HERE / "stuck_sat_cross.jsonl", "a", encoding="utf8") as f:
            f.write(json.dumps(rec) + "\n")
        ea.log(f"stuck_sat cross-check ({name}) r={r} d={d}: {st.upper()} ({rec['seconds']} s)")


if __name__ == "__main__":
    main()
