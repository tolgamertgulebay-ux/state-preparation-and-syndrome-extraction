"""SAT search for the one structure that a stuck set with d = 3r + 3 points would need (Section 8 of the paper).

STATUS: this structure is IMPOSSIBLE at every rank, by a parity argument on paper (Theorem 5 of the paper): every
stuck set of rank r has d >= 3r + 4, and d >= 3r + 5 when its lines are dependent. The script stays as a consistency
check of that proof: it must answer UNSAT (r = 5: under a second; r = 6: about 10 s; r = 7 did not finish in 25 minutes and is not
needed - CDCL solvers are weak on parity arguments).

The structure. Let D be a stuck set of rank r (def(D) = 0 and def(D - x) >= 1 for every x), L its lines and K the space
of dependencies among the lines (dim K = E). Counting (Lemmas 23 and 24) gives d >= 3r + 3 when E >= 1, and d = 3r + 3
would hold exactly when
  (i)   E = 1 and the dependency is a Pasch configuration: a plane with exactly 6 of its 7 points in D (4 lines);
  (ii)  each of the 6 Pasch points lies on exactly 3 lines of D, every other point of D on exactly 2;
  (iii) D spans F_2^r.
A set with (i)-(iii) would be stuck: |L| = 2r + 4, rank(L) = 2r + 3 = d - r, and deleting any x lowers the rank of the
lines by 2. Why it cannot exist (Lemma 25): the points on an odd number of lines sum to zero, because every line sums
to zero; here the odd points are the 6 Pasch points, whose sum is the seventh point of their plane, not zero.

SAT encoding (points p = 1 .. 2^r - 1 as bitmasks, e_i = 1 << (i - 1)); CaDiCaL via python-sat:
  x_p: p in D;  y_l <-> all three points of line l in D.
  normal form (GL(r,2); valid for every solution): the Pasch plane is <e1, e2, e3> with e1+e2+e3 outside D; the third
      line through e1 is {e1, e4, e1+e4}; the third line through e2 is {e2, e5, e2+e5} or lies inside <e1, .., e4>.
  degrees: every Pasch point is on exactly one line that leaves the plane; every other point: x_p -> exactly 2 lines.
  size: exactly 3r - 3 points outside the plane.  spanning: no hyperplane through the plane contains D.
  planes: every other plane has at most 5 points in D (6 or 7 points would give a second dependency).
Lazy part: a model with E >= 2 gets, for a further dependency Z, the clause "not all points of Z in D" (valid: those
points force Z). A model with E = 1 is a stuck set; it is re-checked without the solver (def(D) = 0, def(D - x) >= 1
for every x) and then by wide_search.verify_wide (not constructible, S-perp witness, circuit with one extra CNOT).
Stronger normal form (--strong; valid for every solution): besides the above, e5, e6, e7 (.., e_r) are in D. Proof: D
spans, so the images of its points outside the plane span the quotient F_2^r / plane; a basis of the quotient can be
chosen among them containing the image of e4 (and of the second point b of the line through e2 when b is not in
<e1, .., e4>), and a linear map fixing the plane pointwise sends these points to e4, e5, .., e_r.
Implied constraints (--coset; valid): a coset of the plane holds at most 4 points of D (two points of a coset differ by
a point of the plane; a difference that is a Pasch point is a line through it, and every Pasch point has exactly one
such line; 5 points give 10 differences, at most 6 + 2 of them allowed).
Usage: smallest_stuck_sat.py r [max_hits=3] [--nosym] [--noplane] [--strong] [--coset] [--tag=T]
       (the switches give independent runs for cross-checks)
Output: smallest_stuck_sat_r<r><T>.jsonl (hits), smallest_stuck_sat_r<r><T>.json (summary), stuck_search_log.txt.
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
import wide_search as eg  # noqa: E402
from stuck_sat import dependencies  # noqa: E402


def all_planes(r):
    """every plane (7 points) of PG(r-1, 2) as a sorted tuple"""
    N = 1 << r
    seen = set()
    for a in range(1, N):
        for b in range(a + 1, N):
            ab = a ^ b
            if ab < b:
                continue                      # (a, b, ab) with a < b < ab: each line once
            for c in range(b + 1, N):
                if c == ab:
                    continue
                P = (a, b, ab, c, a ^ c, b ^ c, ab ^ c)
                if min(P[3:]) < b:            # keep the plane only from its smallest line and smallest further point
                    continue
                seen.add(tuple(sorted(P)))
    return sorted(seen)


def stuck_check(D, r):
    """independent of the solver: spanning, def(D) = 0 and def(D - x) >= 1 for every x"""
    D = sorted(D)
    if ea.rank(D) != r or ea.deficiency(D, r) != 0:
        return False
    for x in D:
        rest = [p for p in D if p != x]
        if ea.rank(rest) == r and ea.deficiency(rest, r) < 1:
            return False
        if ea.rank(rest) != r:
            return False                      # a point on no line: D - x has deficiency 0 in its own span
    return True


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = [a for a in sys.argv[1:] if a.startswith("--")]
    r = int(args[0])
    max_hits = int(args[1]) if len(args) > 1 else 3
    sym = "--nosym" not in opts
    plane_cut = "--noplane" not in opts
    strong = "--strong" in opts
    coset = "--coset" in opts
    tag = ""
    for o in opts:
        if o.startswith("--tag="):
            tag = o[6:]
    assert r >= 5, "the normal form uses e1 .. e5"
    N = 1 << r
    d = 3 * r + 3
    t0 = time.time()
    L, through = ea.all_lines(r)
    line_id = {frozenset(t): i for i, t in enumerate(L)}
    top = N - 1 + len(L)                      # x_p = p (1 .. N-1), y_l = N + l

    def Y(l):
        return N + l

    cls = []
    for p in range(1, 7):
        cls.append([p])                       # the six Pasch points e1, e2, e1+e2, e3, e1+e3, e2+e3
    cls.append([-7])                          # e1+e2+e3 is outside D
    for l, (a, b, c) in enumerate(L):
        cls += [[-Y(l), a], [-Y(l), b], [-Y(l), c], [-a, -b, -c, Y(l)]]
    # degrees
    for p in range(1, 7):
        lits = [Y(l) for l in through[p] if max(L[l]) >= 8]
        enc = CardEnc.equals(lits=lits, bound=1, top_id=top, encoding=EncType.seqcounter)
        top = max(top, enc.nv)
        cls.extend(enc.clauses)
    for p in range(8, N):
        lits = [Y(l) for l in through[p]]
        enc = CardEnc.atmost(lits=lits, bound=2, top_id=top, encoding=EncType.seqcounter)
        top = max(top, enc.nv)
        cls.extend(enc.clauses)
        for i in range(len(lits)):            # x_p -> at least two lines: for every line another one is present
            cls.append([-p] + lits[:i] + lits[i + 1:])
    # size
    enc = CardEnc.equals(lits=list(range(8, N)), bound=d - 6, top_id=top, encoding=EncType.seqcounter)
    top = max(top, enc.nv)
    cls.extend(enc.clauses)
    # spanning: every non-zero functional that vanishes on the plane is 1 on some point of D
    for m in range(8, N, 8):
        cls.append([p for p in range(8, N) if bin(m & p).count("1") & 1])
    # other planes: at most 5 points
    n_planes = 0
    if plane_cut:
        for P in all_planes(r):
            if P == (1, 2, 3, 4, 5, 6, 7):
                continue
            n_planes += 1
            for skip in range(7):
                cls.append([-q for j, q in enumerate(P) if j != skip])
    # normal form
    if sym:
        cls.append([Y(line_id[frozenset((1, 8, 9))])])
        alts = [frozenset((2, 16, 18))] + [frozenset((2, a, a ^ 2)) for a in (8, 9, 12, 13)]
        cls.append([Y(line_id[t]) for t in alts])
    if strong:
        assert sym, "--strong extends the normal form"
        for i in range(4, r):
            cls.append([1 << i])              # e5 .. e_r
    if coset:
        for c in range(8, N, 8):
            enc = CardEnc.atmost(lits=list(range(c, c + 8)), bound=4, top_id=top, encoding=EncType.seqcounter)
            top = max(top, enc.nv)
            cls.extend(enc.clauses)
    name = f"smallest_stuck_sat r={r} d={d}{tag}"
    ea.log(f"{name}: {len(cls)} clauses, {top} variables, {n_planes} plane constraints, symmetry breaking {'on' if sym else 'off'}"
           f" [{time.time() - t0:.0f}s]")
    s = Solver(name="cadical195", bootstrap_with=cls)
    outp = HERE / f"smallest_stuck_sat_r{r}{tag}.jsonl"
    it = hits = cuts = bad = 0
    last = time.time()
    result = None
    while True:
        ok = s.solve()
        it += 1
        if not ok:
            result = "UNSAT"
            break
        model = s.get_model()
        D = [p for p in range(1, N) if model[p - 1] > 0]
        T, rk, deg = eg.lines_info(tuple(D))
        E = len(T) - rk
        shape_ok = (len(D) == d and ea.rank(D) == r and len(T) == 2 * r + 4
                    and all(deg[p] == (3 if p < 7 else 2) for p in D))
        if not shape_ok:
            bad += 1
            ea.log(f"{name}: ERROR model not of the expected form: d={len(D)}, rank={ea.rank(D)}, lines={len(T)}")
            s.add_clause([-p for p in D if p >= 8])
            continue
        if E == 1:
            hits += 1
            stuck = stuck_check(D, r)
            rec = {"r": r, "d": d, "D": D, "lines": len(T), "E": E, "stuck": stuck}
            try:
                v = eg.verify_wide(D, r)
                rec["verify"] = {k: v.get(k) for k in ("def_S", "constructible", "B_S", "formula_max", "opt_exact",
                                                       "counterexample", "degree_hist")}
                if isinstance(v.get("circuit"), dict):
                    rec["verify"]["circuit_cnots"] = v["circuit"].get("cnots")
                    rec["verify"]["stim_ok"] = v["circuit"].get("stim_ok")
            except Exception as e:  # the hit itself stands on stuck_check
                rec["verify_error"] = repr(e)
            with open(outp, "a", encoding="utf8") as f:
                f.write(json.dumps(rec) + "\n")
            ea.log(f"{name}: HIT {hits}: stuck set, stuck test {stuck}, D = {D}")
            if hits >= max_hits:
                result = "hits"
                break
            s.add_clause([-p for p in D if p >= 8])
            continue
        _, deps = dependencies(D)
        added = 0
        for sup in deps:
            if set(sup) <= {1, 2, 3, 4, 5, 6}:
                continue                      # the Pasch dependency itself
            s.add_clause([-p for p in sup if p >= 7])
            added += 1
        cuts += added
        if not added:
            bad += 1
            ea.log(f"{name}: ERROR E={E} but no further dependency was found")
            s.add_clause([-p for p in D if p >= 8])
        if time.time() - last > 120:
            last = time.time()
            ea.log(f"{name}: Status [{time.time() - t0:.0f}s] model {it}, dependency cuts {cuts}, hits {hits}")
    rec = {"r": r, "d": d, "result": result, "hits": hits, "models": it, "dependency_cuts": cuts, "bad_models": bad,
           "clauses": len(cls), "variables": top, "plane_constraints": n_planes, "symmetry": sym, "strong": strong,
           "coset": coset,
           "seconds": round(time.time() - t0, 1)}
    (HERE / f"smallest_stuck_sat_r{r}{tag}.json").write_text(json.dumps(rec, indent=1), encoding="utf8")
    ea.log(f"done {name}: " + json.dumps(rec))


if __name__ == "__main__":
    main()
