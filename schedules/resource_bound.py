"""How much can better state-preparation circuits change two published estimates of the cost of breaking RSA-2048
and 256-bit elliptic-curve cryptography?

The bound is of Amdahl type. Let V be the spacetime volume (physical qubits x error-correction rounds) of an
estimate, and V_A the part of it spent in the physical-level circuits on which an improvement acts. Removing a
fraction s of V_A lowers V by s * V_A / V. The share V_A / V therefore caps the effect of any improvement of that
part, however large.

In the two estimates below, which use surface codes, the only physical-level state-preparation circuits are those
of magic-state cultivation (Gidney, Shutty and Jones, arXiv:2409.17595): a T state is injected into a small colour
code, checked, grown and moved into a surface code. Storage, routing and the 8T-to-CCZ distillation are
surface-code memory and lattice surgery, in which no encoding circuit of the kind studied in the paper appears.

Every input is a number printed in the cited paper ("stated", with the place) or arithmetic on such numbers
("derived"). Standard library only.

    python resource_bound.py
"""

ROUND_S = 1e-6  # surface-code cycle of one microsecond, the assumption of both papers

# C. Gidney, "How to factor 2048 bit RSA integers with less than a million noisy qubits", arXiv:2505.15917 (2025).
G25 = {
    "qubits": 897_864,                    # stated, Section 3.2: total number of physical qubits
    "cold": 1280 * 430,                   # stated, Section 3.2: cold storage in yoked surface codes
    "hot": 131 * 1352,                    # stated, Section 3.2: hot storage
    "compute": 170_352,                   # stated, Section 3.2: compute region, factories included
    "factories": 6,                       # stated, Section 3.2
    "factory_qubits": 3 * 4 * 26**2 * 2,  # stated as a formula, Section 3.2
    "toffolis": 6.5e9,                    # stated, Table 5 (n = 2048; expected over all shots)
    "shots": 9.2,                         # stated, Table 5: expected number of shots
    "hours_per_shot": 12.0,               # stated, Section 3.2: roughly 12 hours
    "t_per_ccz": 8,                       # stated: 8T-to-CCZ factories
    "cult_volume_per_t": 30_000,          # stated, Section 3.2: qubit-rounds per cultivated T state
    "cult_rounds": 14.7,                  # stated, Section 3.2: average duration of a cultivation (rounds)
    "ccz_period_rounds": 150,             # stated, Section 3.2
}

# R. Babbush et al., "Securing Elliptic Curve Cryptocurrencies against Quantum Vulnerabilities: Resource Estimates
# and Mitigations", arXiv:2603.28846 (2026).
B26 = {
    "total_qubits_below": 500_000,  # stated, abstract: fewer than half a million physical qubits
    "magic_qubits": 25_000,         # stated, Section II.2: physical qubits allocated to magic-state production
}


def rsa():
    g = G25
    assert g["cold"] + g["hot"] + g["compute"] == g["qubits"], "the regions of Section 3.2 do not add up"
    hours = g["hours_per_shot"] * g["shots"]
    rounds = hours * 3600 / ROUND_S
    volume = g["qubits"] * rounds
    cultivation = g["toffolis"] * g["t_per_ccz"] * g["cult_volume_per_t"]
    factory_share = g["factories"] * g["factory_qubits"] / g["qubits"]
    return {"hours": hours, "volume": volume, "cultivation_volume": cultivation, "share": cultivation / volume,
            "factory_share": factory_share,
            "share_generous": factory_share * g["cult_rounds"] / g["ccz_period_rounds"]}


def ecc():
    return {"share": B26["magic_qubits"] / B26["total_qubits_below"]}


def pct(x):
    return f"{100 * x:.2f} %"


def main():
    g, r = G25, rsa()
    print("RSA-2048, Gidney 2025 (arXiv:2505.15917)")
    print(f"  physical qubits                  {g['qubits']:,} (stated; cold {g['cold']:,} + hot {g['hot']:,} + "
          f"compute {g['compute']:,})")
    print(f"  expected run time                {g['hours_per_shot']:.0f} h x {g['shots']} shots = {r['hours']:.1f} h "
          f"(derived)")
    print(f"  spacetime volume V               {r['volume']:.3e} qubit-rounds (derived)")
    print(f"  cultivation of the consumed T    {g['toffolis']:.1e} x {g['t_per_ccz']} x {g['cult_volume_per_t']:,} = "
          f"{r['cultivation_volume']:.3e} qubit-rounds (derived)")
    print(f"  A. share of cultivation in V     {pct(r['share'])}   <- the bound quoted in the paper")
    print(f"  B. generous reading              factories {pct(r['factory_share'])} of the qubits x "
          f"{g['cult_rounds']}/{g['ccz_period_rounds']} of the time = {pct(r['share_generous'])}")
    print(f"  C. all magic-state factories     {pct(r['factory_share'])} of the qubits (cultivation and distillation"
          f" together; a loose cap)")
    print()
    print("ECC-256, Babbush et al. 2026 (arXiv:2603.28846)")
    print(f"  magic-state production           {B26['magic_qubits']:,} of fewer than {B26['total_qubits_below']:,} "
          f"physical qubits: a share of {pct(ecc()['share'])} or somewhat more (derived)")
    print()
    print("Effect of removing a fraction s of the cultivation cost")
    print("  s       RSA-2048 volume (A)   (B)       ECC-256 qubits")
    for s in (0.10, 0.25, 0.50, 0.90, 1.00):
        print(f"  {s:4.0%}    {pct(s * r['share']):>8s}             {pct(s * r['share_generous']):>7s}   "
              f"{pct(s * ecc()['share']):>7s}")


if __name__ == "__main__":
    main()
