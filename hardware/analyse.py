"""Analysis of the hardware measurements (Section 12): from the raw counts to the tables of the paper.

Needs only the Python standard library. Usage:  python analyse.py            (prints all tables)

Files: codes.json (check matrices and logical Z operators of the seven codes, as lists of qubit indices) and
job<k>_<device>_<hhmm>.json (one file per job: the compiled circuits and the counts of every circuit).
In a count key the outcome of data qubit q is the q-th character from the right.

Quantities for a circuit measured in the Z basis:
  accepted         shots in which every Z check is satisfied;
  failures         shots in which, after a minimum-weight X correction for the measured Z syndrome, at least one
                   logical Z operator has odd parity ("decoded logical error");
  accepted_wrong   accepted shots in which a logical Z operator has odd parity.
The correction for a syndrome is the first error of least weight in the order of itertools.combinations.
For the job measured in the X basis (a Hadamard gate on every data qubit before the measurement) the quantity is
the number of shots in which every X check is satisfied.
"""
import json
import math
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
CODES = ["Carbon", "Tetrahedral", "SqOctColor_d5", "HexColor_d5", "Steane", "Golay", "RotSurface_d5"]


def masks(rows):
    return [sum(1 << q for q in r) for r in rows]


def parity(x):
    return bin(x).count("1") & 1


def load():
    codes = json.loads((HERE / "codes.json").read_text(encoding="utf8"))
    jobs = [json.loads(f.read_text(encoding="utf8")) for f in sorted(HERE.glob("job*.json"))]
    return codes, sorted(jobs, key=lambda j: j["job"])


def decoder(n, hz):
    """Syndrome -> first error of least weight (as a bit mask). Complete: stops when a weight adds no syndrome."""
    table = {}
    for w in range(n + 1):
        new = 0
        for sup in combinations(range(n), w):
            e = sum(1 << q for q in sup)
            s = tuple(parity(e & h) for h in hz)
            if s not in table:
                table[s] = e
                new += 1
        if not new:
            break
    return table


def wilson(k, n, z=1.96):
    ph = k / n
    den = 1 + z * z / n
    mid = (ph + z * z / (2 * n)) / den
    half = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return max(0.0, mid - half), min(1.0, mid + half)


def ratio(a, na, b, nb, z=1.96):
    """(a / na) / (b / nb) with a 95 % interval (normal approximation for the logarithm)."""
    r = (a / na) / (b / nb)
    se = math.sqrt(max(0.0, 1 / a - 1 / na + 1 / b - 1 / nb))
    return r, r * math.exp(-z * se), r * math.exp(z * se)


def pooled(pairs):
    """Inverse-variance weighted geometric mean of ratios; pairs = [(a, na, b, nb), ...]."""
    num = den = 0.0
    for a, na, b, nb in pairs:
        var = 1 / a - 1 / na + 1 / b - 1 / nb
        num += math.log((a / na) / (b / nb)) / var
        den += 1 / var
    m, se = num / den, math.sqrt(1 / den)
    return math.exp(m), math.exp(m - 1.96 * se), math.exp(m + 1.96 * se)


_DEC = {}


def analyse_z(run, code):
    hz, lz = masks(code["hz"]), masks(code["lz"])
    key = run["code"]
    if key not in _DEC:
        _DEC[key] = decoder(code["n"], hz)
    table = _DEC[key]
    shots = acc = fail = acc_wrong = 0
    for bits, cnt in run["counts"].items():
        m = int(bits.replace(" ", ""), 2)
        s = tuple(parity(m & h) for h in hz)
        shots += cnt
        if not any(s):
            acc += cnt
            if any(parity(m & l) for l in lz):
                acc_wrong += cnt
        if any(parity((m ^ table[s]) & l) for l in lz):
            fail += cnt
    return {"shots": shots, "accepted": acc, "failures": fail, "accepted_wrong": acc_wrong}


def analyse_x(run, code):
    hx = masks(code["hx"])
    shots = acc = 0
    for bits, cnt in run["counts"].items():
        m = int(bits.replace(" ", ""), 2)
        shots += cnt
        acc += cnt if not any(parity(m & h) for h in hx) else 0
    return {"shots": shots, "accepted": acc}


def summary():
    """{job number: {"job": header, "rows": {(code, arm): result}}} for all jobs."""
    codes, jobs = load()
    out = {}
    for j in jobs:
        rows = {}
        for r in j["runs"]:
            res = analyse_x(r, codes[r["code"]]) if j["basis"] == "x" else analyse_z(r, codes[r["code"]])
            res.update(two_qubit_gates=r["two_qubit_gates"], depth=r["depth"], predicted=r.get("predicted_error"))
            rows[(r["code"], r["arm"])] = res
        out[j["job"]] = {"job": {k: v for k, v in j.items() if k != "runs"}, "rows": rows}
    return out


def main():
    codes, _ = load()
    for k, d in summary().items():
        j = d["job"]
        print(f"\njob {k}: {j['device']}, submitted {j['submitted']}, {j['purpose']}, basis {j['basis']}, "
              f"{j['shots_per_circuit']} shots per circuit, {j['qpu_seconds']} s of processor time")
        arms = []
        for (_, a) in d["rows"]:
            if a not in arms:
                arms.append(a)
        for c in CODES:
            for a in arms:
                r = d["rows"].get((c, a))
                if r is None:
                    continue
                n = r["shots"]
                if j["basis"] == "x":
                    lo, hi = wilson(r["accepted"], n)
                    print(f"  {c:14s} {a:16s} {r['two_qubit_gates']:4d} 2q  X checks satisfied {r['accepted'] / n:.4f} "
                          f"[{lo:.4f}, {hi:.4f}]")
                else:
                    lo, hi = wilson(r["failures"], n)
                    print(f"  {c:14s} {a:16s} {r['two_qubit_gates']:4d} 2q  accepted {r['accepted'] / n:.4f}  decoded "
                          f"error {r['failures']:5d}/{n} = {r['failures'] / n:.4f} [{lo:.4f}, {hi:.4f}]  accepted and "
                          f"wrong {r['accepted_wrong']}/{r['accepted']}")
        if j["basis"] == "x":
            continue
        ours = [a for a in arms if a.startswith("ours_final")]
        for ref in [a for a in arms if not a.startswith("ours")] + ours[1:]:
            for o in ours[:1]:
                pairs = []
                for c in CODES:
                    x, y = d["rows"].get((c, ref)), d["rows"].get((c, o))
                    if x and y:
                        pairs.append((x["failures"], x["shots"], y["failures"], y["shots"]))
                        r, lo, hi = ratio(*pairs[-1])
                        print(f"  ratio {ref} / {o}  {c:14s} {r:5.2f} [{lo:.2f}, {hi:.2f}]")
                if len(pairs) > 1:
                    r, lo, hi = pooled(pairs)
                    print(f"  ratio {ref} / {o}  pooled         {r:5.2f} [{lo:.2f}, {hi:.2f}]")


if __name__ == "__main__":
    main()
