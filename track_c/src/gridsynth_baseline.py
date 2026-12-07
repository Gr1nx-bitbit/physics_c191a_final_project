"""Measured gridsynth baseline (Ross-Selinger, via pygridsynth), replacing
the 3 log2(1/eps) formula used earlier.

For each eps: 12 random angles. Records T-count, word length, depth with
each maximal run of Clifford letters merged into one layer (any single-qubit
Clifford is one gate), and the achieved operator-norm error up to global
phase (computed in mpmath). A single-qubit word has T-depth = T-count.
Writes results_gridsynth.json with linear fits in log2(1/eps)."""
import json
import mpmath
import numpy as np
from pygridsynth.gridsynth import gridsynth_gates

mpmath.mp.dps = 130
KS = (2, 3, 4, 6, 8, 10, 12, 15, 20, 30, 40, 60)
N = 12

w = mpmath.exp(1j * mpmath.pi / 4)
GATE = {"H": mpmath.matrix([[1, 1], [1, -1]]) / mpmath.sqrt(2),
        "S": mpmath.matrix([[1, 0], [0, 1j]]),
        "T": mpmath.matrix([[1, 0], [0, w]]),
        "X": mpmath.matrix([[0, 1], [1, 0]]),
        "W": mpmath.matrix([[w, 0], [0, w]])}


def achieved_error(word, theta):
    U = mpmath.eye(2)
    for ch in word:                  # first letter acts last (operator order)
        U = U * GATE[ch]
    t = theta / 2
    V = mpmath.matrix([[mpmath.exp(-1j * t), 0], [0, mpmath.exp(1j * t)]])
    # min over global phase of ||U - e^{i phi} V||: U V^dag = diag-ish unitary
    A = U * V.H
    tr = A[0, 0] + A[1, 1]
    ph = tr / abs(tr) if abs(tr) > 0 else 1
    D = U - ph * V
    return float(mpmath.sqrt(max(mpmath.eig(D.H * D)[0], key=lambda x: abs(x)).real))


def merged_depth(word):
    d, run = 0, False
    for ch in word:
        if ch == "T":
            d, run = d + 1, False
        elif ch != "W":              # global phase, no gate
            if not run:
                d, run = d + 1, True
    return d


def main():
    rng = np.random.default_rng(1)
    out = {}
    for k in KS:
        eps = mpmath.mpf(10) ** -k
        T, L, D, R = [], [], [], []
        for _ in range(N):
            th = mpmath.mpf(float(rng.uniform(0, 2 * np.pi)))
            word = gridsynth_gates(theta=th, epsilon=eps)
            T.append(word.count("T"))
            L.append(len(word.replace("W", "")))
            D.append(merged_depth(word))
            R.append(achieved_error(word, th) / float(eps))
        out[k] = {"t_mean": float(np.mean(T)), "t_max": int(max(T)),
                  "len_mean": float(np.mean(L)), "depth_merged_mean": float(np.mean(D)),
                  "err_ratio_max": float(max(R))}
        print(f"1e-{k:<3d} T mean {np.mean(T):6.1f} max {max(T):4d} | length "
              f"{np.mean(L):6.1f} | merged depth {np.mean(D):6.1f} | "
              f"achieved/requested eps <= {max(R):.2f}", flush=True)
    x = np.log2(10.0) * np.array(KS)
    fit = {}
    for key in ("t_mean", "len_mean", "depth_merged_mean"):
        a, b = np.polyfit(x, [out[k][key] for k in KS], 1)
        fit[key] = [float(a), float(b)]
        print(f"fit {key}: {a:.3f} log2(1/eps) + {b:.2f}")
    json.dump({"N": N, "by_k": out, "fit": fit},
              open("results_gridsynth.json", "w"), indent=1)
    print("wrote results_gridsynth.json")


def t_count(eps):
    """Measured-fit gridsynth T-count (= T-depth) at precision eps."""
    a, b = json.load(open("results_gridsynth.json"))["fit"]["t_mean"]
    return a * np.log2(1 / eps) + b


if __name__ == "__main__":
    main()
