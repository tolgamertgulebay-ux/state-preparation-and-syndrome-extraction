"""Tables 19 and 20, the windows of Section 16.3 and the round durations of Section 16.1 from the data files of this
folder (Python standard library only).

  results.json    memory experiments: failures in the X and Z basis and the total number of shots per schedule
  extra.json      transversal CNOT, platform models, leakage
  distances.json  exact circuit distances
  codes.json      the codes;  schedules.jsonl  the schedules

Usage:  python schedule_tables.py        (prints the derived tables)
"""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = json.loads((HERE / "results.json").read_text(encoding="utf8"))
EXTRA = json.loads((HERE / "extra.json").read_text(encoding="utf8"))
DIST = json.loads((HERE / "distances.json").read_text(encoding="utf8"))
CODES = json.loads((HERE / "codes.json").read_text(encoding="utf8"))
SCH = {r["name"]: r for r in (json.loads(x) for x in (HERE / "schedules.jsonl").read_text(encoding="utf8").splitlines()
                              if x.strip())}
GROSS = "[[144,12,12]]"
LADDER = ["[[72,12,6]]", "[[90,8,10]]", "[[108,8,10]]", "[[144,12,12]]", "[[288,12,18]]"]
ROUNDS = 6


def cell(code, noise, p, name, rounds=6, decoder="BP-OSD", run=1):
    """[failures in the X basis, failures in the Z basis, shots] or None."""
    for r in RES:
        if (r["code"], r["noise"], r["p"], r["rounds"], r["decoder"], r["run"]) == (code, noise, p, rounds, decoder, run):
            return r["counts"].get(name)
    return None


def tot(c):
    return c[0] + c[1]


def rate_ratio(ref, c):
    """Failure rate of ref divided by that of c with a 95 % interval (independent Poisson counts), or None."""
    if ref is None or c is None or tot(ref) == 0 or tot(c) == 0:
        return None
    r = (tot(ref) / ref[2]) / (tot(c) / c[2])
    w = 1.96 * math.sqrt(1 / tot(ref) + 1 / tot(c))
    return r, r * math.exp(-w), r * math.exp(w)


def nk(code):
    n, k, _ = code.strip("[]").split(",")
    return int(n), int(k)


def per_round(c):
    """Failure probability per round. The failure probability of an experiment is taken as the sum of the failure
    rates of the two bases (half of the shots are in each basis)."""
    return 1 - (1 - min(0.999999, 2 * tot(c) / c[2])) ** (1 / ROUNDS)


def saturated(c, limit=0.5):
    return 2 * tot(c) / c[2] > limit


def round_ratio(ours, other):
    """Per-round failure rate of `other` divided by that of `ours`, with a 95 % interval."""
    r = per_round(other) / per_round(ours)
    w = 1.96 * math.sqrt(1 / tot(ours) + 1 / tot(other))
    return r, r * math.exp(-w), r * math.exp(w)


def rounds_table(ours="G8", refs=("Bravyi-I", "Bravyi-III", "Proxima-8")):
    """Unsaturated SI1000 points of the ladder codes: how many times more rounds fit a fixed failure budget."""
    rows = []
    for code in LADDER:
        for p in (0.002, 0.003, 0.004, 0.005):
            c = cell(code, "SI1000", p, ours)
            if c is None or saturated(c):
                continue
            row = {"code": code, "p": p, "ours": c}
            for ref in refs:
                o = cell(code, "SI1000", p, ref)
                row[ref] = None if o is None or saturated(o) else (o,) + round_ratio(c, o)
            rows.append(row)
    return rows


def ladder(p, rival, ours="G8"):
    """(code, physical qubits per logical qubit, error per logical qubit and round: ours, rival) for the codes
    measured below saturation with both schedules."""
    out = []
    for code in LADDER:
        a, b = cell(code, "SI1000", p, ours), cell(code, "SI1000", p, rival)
        if a is None or b is None or saturated(a) or saturated(b):
            continue
        n, k = nk(code)
        out.append((code, 2 * n / k, per_round(a) / k, per_round(b) / k))
    return out


def windows(p, rival, ours="G8"):
    """Windows of the target error per logical qubit and round in which `ours` reaches the target with a cheaper
    code of the ladder than `rival`; the share of the logarithmic target range they cover; the mean saving for a
    log-uniform target."""
    pts = ladder(p, rival, ours)

    def choice(side, tau):
        ok = [(cost, code) for code, cost, eo, er in pts if (eo if side == 0 else er) <= tau]
        return min(ok) if ok else None

    cuts = sorted({e for _, _, eo, er in pts for e in (eo, er)})
    lo = max(min(eo for _, _, eo, _ in pts), min(er for _, _, _, er in pts))
    hi = max(cuts)
    cuts = [c for c in cuts if lo <= c <= hi]
    total, covered, mean, wins = math.log(hi / lo), 0.0, 0.0, []
    for a, b in zip(cuts, cuts[1:]):
        mid = math.sqrt(a * b)
        co, cr = choice(0, mid), choice(1, mid)
        if co and cr and co[0] < cr[0]:
            w = math.log(b / a)
            covered += w
            mean += w * (1 - co[0] / cr[0])
            if wins and wins[-1]["to"] == a and (wins[-1]["ours"], wins[-1]["rival"]) == (co[1], cr[1]):
                wins[-1]["to"] = b
            else:
                wins.append({"from": a, "to": b, "ours": co[1], "rival": cr[1], "saving": 1 - co[0] / cr[0]})
    return {"range": (lo, hi), "windows": wins, "share": covered / total, "mean_saving": mean / total,
            "codes": [c for c, _, _, _ in pts]}


def example(p, names=("G8", "Proxima-8", "Bravyi-III", "Bravyi-I"), budget=0.1, logical=12,
            rounds_list=(5, 10, 14, 20, 50, 100)):
    """Fewest physical qubits (data and check qubits) that keep `logical` logical qubits for R rounds with total
    failure probability at most `budget`, among blocks of the ladder codes. None: no measured code suffices."""
    table = {}
    for code in LADDER:
        n, k = nk(code)
        blocks = -(-logical // k)
        for nm in names:
            c = cell(code, "SI1000", p, nm)
            if c is not None and not saturated(c):
                table.setdefault(nm, []).append((2 * n * blocks, code, 1 - (1 - per_round(c)) ** blocks))
    rows = []
    for R in rounds_list:
        beta = 1 - (1 - budget) ** (1 / R)
        row = {"rounds": R}
        for nm in names:
            ok = sorted(o for o in table.get(nm, []) if o[2] <= beta)
            row[nm] = (ok[0][0], ok[0][1]) if ok else None
        rows.append(row)
    return rows, {nm: [o[1] for o in table.get(nm, [])] for nm in names}


def fmt(c):
    return "-" if c is None else f"{tot(c)}/{c[2]}"


def main():
    print("Section 16.1. Duration of a round of the gross code in the platform models (microseconds; number of "
          "Hadamard gates per round in parentheses)")
    for plat in ("superconducting, durations", "neutral atoms", "trapped ions"):
        prof = next(r["profile"] for r in EXTRA["platforms"] if r["code"] == GROSS and r["platform"] == plat)
        print(f"  {plat:28s} " + ", ".join(f"{k} {v['cycle_time']:.2f} ({v['h_gates']})" for k, v in prof.items()))
    print()
    print("Table 19. Ratio of the failure probabilities per round (SI1000, 6 rounds, BP-OSD): other schedules "
          "against G8")
    for r in rounds_table():
        s = f"  {r['code']:14s} p={r['p']:<6} G8 {fmt(r['ours']):>12s}"
        for ref in ("Bravyi-I", "Bravyi-III", "Proxima-8"):
            v = r[ref]
            s += f" | {ref} " + ("-" if v is None else f"{fmt(v[0])} x{v[1]:.2f} ({v[2]:.2f}-{v[3]:.2f})")
        print(s)
    for p in (0.003, 0.004):
        for rival in ("Bravyi-III", "Proxima-8", "Bravyi-I"):
            w = windows(p, rival)
            print(f"\nSection 16.3. Qubits per logical qubit at equal target error, p={p}, against {rival}: codes "
                  f"{w['codes']}")
            for c, cost, eo, er in ladder(p, rival):
                print(f"  {c:14s} {cost:5.1f} qubits per logical qubit; error per logical qubit and round "
                      f"{eo:.2e} (G8) {er:.2e} ({rival})")
            for x in w["windows"]:
                print(f"  window {x['to']:.1e} .. {x['from']:.1e}: G8 {x['ours']}, {rival} {x['rival']}, "
                      f"saving {100 * x['saving']:.0f} %")
            print(f"  share of the target range with a saving {100 * w['share']:.0f} %, mean saving "
                  f"{100 * w['mean_saving']:.1f} %")
        rows, meas = example(p)
        print(f"\nTable 20. 12 logical qubits, total failure at most 10 %, p={p}: fewest physical qubits")
        for r in rows:
            print("  rounds", r["rounds"], {k: v for k, v in r.items() if k != "rounds"})


if __name__ == "__main__":
    main()
