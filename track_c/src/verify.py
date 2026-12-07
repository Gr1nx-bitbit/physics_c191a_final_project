"""Check that the built circuits really implement -R_z(theta).

For each (theta, m, variant) we simulate inputs |0>,|1> on the system qubit,
compute the exact operator-norm error against -V0 R_z(theta) (leakage
included) and compare it with
  * the closed-form error sqrt(2 - 2 alpha cos(phi - t))  (paper eq. 72)
  * the paper's guarantee 5*delta (Lemma 5)
Also checks the Clifford+T Toffoli expansion on all 8 basis states.
"""
import math, cmath, random, sys
import numpy as np
from synth import (build_rz, simulate, amplified_error, to_clifford_t,
                   dyadic_weights)


def circuit_error(gates, s, theta):
    t = theta / 2
    ideal = {0: -cmath.exp(-1j * t), 1: -cmath.exp(1j * t)}
    diffs = []
    for b in (0, 1):
        out = simulate(gates, b << s)
        d = dict(out)
        key = b << s
        d[key] = d.get(key, 0) - ideal[b]
        diffs.append(d)
    G = np.zeros((2, 2), complex)
    for i in range(2):
        for j in range(2):
            G[i, j] = sum(np.conj(diffs[i].get(k, 0)) * v for k, v in diffs[j].items())
    return math.sqrt(max(np.linalg.eigvalsh(G).max(), 0))


def check_ccx():
    from synth import ccz_clifford_t
    g = [("H", [2])] + ccz_clifford_t(0, 1, 2) + [("H", [2])]
    for k in range(8):
        out = simulate(g, k)
        want = k ^ 4 if (k & 1 and k & 2) else k
        assert len(out) == 1 and abs(out.get(want, 0) - 1) < 1e-9, (k, out)
    print("Clifford+T Toffoli (T-depth 3): correct on all 8 inputs")


def main():
    check_ccx()
    random.seed(1)
    worst_gap = 0
    rows = 0
    for m in range(2, 8):
        for theta in [math.pi / 3, 1.0, 2.5, 4.0, 5.9] + [random.uniform(0, 4 * math.pi) for _ in range(3)]:
            for variant in ("paper", "parallel", "lazy"):
                gates, nq, addr, s, ns = build_rz(theta, m, variant)
                err = circuit_error(gates, s, theta)
                z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
                pred = amplified_error(z, theta / 2)
                delta = abs(z - 0.5 * cmath.exp(1j * theta / 2))
                assert abs(err - pred) < 1e-9, (m, theta, variant, err, pred)
                if delta <= 1 / 8:
                    assert err <= 5 * delta + 1e-12
                worst_gap = max(worst_gap, abs(err - pred))
                rows += 1
            # Clifford+T expansion gives the same operator
            if m <= 4:
                gates, nq, addr, s, ns = build_rz(theta, m, "lazy")
                e2 = circuit_error(to_clifford_t(gates), s, theta)
                assert abs(e2 - err) < 1e-9
    print(f"{rows} circuits simulated (m=2..7, 3 variants): all match the "
          f"closed-form error (max gap {worst_gap:.1e}) and the 5*delta bound")

    # the hand-worked example: m=3, theta=pi/3
    g, nq, addr, s, ns = build_rz(math.pi / 3, 3, "paper")
    print(f"hand example m=3, theta=pi/3: n={ns}, simulated error="
          f"{circuit_error(g, s, math.pi/3):.4f}")
    # optimized rounding also simulates correctly
    for m in (3, 4, 5):
        for theta in (math.pi / 3, 2.5):
            g, nq, addr, s, ns = build_rz(theta, m, "lazy", optimize=True)
            e_opt = circuit_error(g, s, theta)
            z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
            assert abs(e_opt - amplified_error(z, theta / 2)) < 1e-9
    print("optimized rounding: simulated circuits match too")


if __name__ == "__main__":
    main()
