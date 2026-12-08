"""stuck_sat (criterion type, rank r) with redundant degree constraints that follow from counting.

Sum over D of (deg - 2) = 3(d - r) - 2d = d - 3r. At least 4 points have odd degree (see stuck_sat.py) and their number
has the parity of 3(d - r). So for d - 3r = 4 (d = 22 at r = 6): exactly 4 points of degree 3, all others degree 2;
for d - 3r = 5 (d = 23): exactly 5 points of degree 3, the rest 2. Added: deg(p) <= 3 for every p and the exact number
of odd-degree points. The static CNF is solved; a model (if any) is checked for line dependencies and reported.
Usage: stuck_sat_extra.py r d
Output: stuck_sat_extra_r<r>_d<d>.jsonl, stuck_search_log.txt.
"""
import json
import sys
import time
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.solvers import Solver

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import stuck_search as ea  # noqa: E402
from stuck_sat import build, dependencies  # noqa: E402


def main():
    r, d = int(sys.argv[1]), int(sys.argv[2])
    excess = d - 3 * r
    assert excess in (4, 5), "only the two tight cases are implemented"
    n_odd = excess
    N = 1 << r
    L, through = ea.all_lines(r)
    t0 = time.time()
    cls, pts, _, _, _, _ = build(r, d)
    top = max(abs(v) for c in cls for v in c)
    Y = lambda i: N + i  # noqa: E731
    for p in pts:
        e = CardEnc.atmost(lits=[Y(i) for i in through[p]], bound=3, top_id=top, encoding=EncType.seqcounter)
        cls += e.clauses
        top = max(top, e.nv)
    # degree 3 <=> odd here (degrees are 0, 2 or 3); count points with degree >= 3 exactly
    deg3 = []
    for p in pts:
        th = through[p]
        top += 1
        z = top
        # z <-> at least 3 lines through p: z -> (atleast 3) and (atleast 3) -> z via the odd parity variable is not
        # available here, so use the cardinality encoding on the lines through p with an output literal
        e = CardEnc.atleast(lits=[Y(i) for i in th], bound=3, top_id=top, encoding=EncType.seqcounter)
        # reify: the clauses of e are relaxed by -z (z true forces >= 3)
        cls += [c + [-z] for c in e.clauses]
        top = max(top, e.nv)
        # (>= 3 lines) -> z: for every 3-subset this would be large; instead: deg <= 2 unless z, i.e. atmost 2 relaxed by z
        e2 = CardEnc.atmost(lits=[Y(i) for i in th], bound=2, top_id=top, encoding=EncType.seqcounter)
        cls += [c + [z] for c in e2.clauses]
        top = max(top, e2.nv)
        deg3.append(z)
    e = CardEnc.equals(lits=deg3, bound=n_odd, top_id=top, encoding=EncType.totalizer)
    cls += e.clauses
    top = max(top, e.nv)
    ea.log(f"stuck_sat_extra r={r} d={d}: extra constraints (degree <= 3, exactly {n_odd} points of degree 3), {len(cls)} clauses")
    with Solver(name="cadical195", bootstrap_with=cls) as s:
        ok = s.solve()
        rec = {"r": r, "d": d, "status": "sat" if ok else "unsat", "seconds": round(time.time() - t0),
               "extra": f"deg<=3, exactly {n_odd} of degree 3"}
        if ok:
            m = s.get_model()
            D = sorted(p for p in pts if m[p - 1] > 0)
            T, deps = dependencies(D)
            rec.update({"D": D, "lines": len(T), "dependencies": len(deps)})
    with open(HERE / f"stuck_sat_extra_r{r}_d{d}.jsonl", "a", encoding="utf8") as f:
        f.write(json.dumps(rec) + "\n")
    ea.log(f"stuck_sat_extra r={r} d={d}: {rec['status'].upper()} ({rec['seconds']} s)")


if __name__ == "__main__":
    main()
