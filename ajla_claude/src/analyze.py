"""Count exact depths, fit the constants, and compare with the lower bound
and with gridsynth. Writes results.json; the chart comes from plot.py."""
import math, json, random
import numpy as np
from synth import build_rz, metrics

VARIANTS = ("paper", "parallel", "lazy")
KEYS = ("depth_cliff_toffoli", "toffoli_depth", "depth_clifford_t", "t_depth")


# ------------------------------------------------------------ 1. depth vs m
def depth_table(ms, thetas):
    rows = []
    for m in ms:
        for v in VARIANTS:
            best = None
            for th in thetas:
                g, nq, *_ = build_rz(th, m, v)
                mt = metrics(g, nq)
                # worst case over angles (degenerate thresholds can be cheaper)
                if best is None or mt["depth_cliff_toffoli"] > best["depth_cliff_toffoli"]:
                    best = mt
            best.update(m=m, ell=math.ceil(math.log2(m)), variant=v)
            rows.append(best)
    return rows


def fit_linear(rows, variant, key):
    pts = sorted({(r["ell"], r[key]) for r in rows if r["variant"] == variant})
    by_ell = {}
    for ell, d in pts:
        by_ell[ell] = max(by_ell.get(ell, 0), d)
    ells = sorted(by_ell)
    x, y = np.array(ells, float), np.array([by_ell[e] for e in ells], float)
    a, b = np.polyfit(x, y, 1)
    resid = float(np.abs(a * x + b - y).max())
    return round(a, 3), round(b, 3), resid, by_ell


# ------------------------------------------- 2. how many address qubits m
def worst_error(m, optimize, N=200_001):
    """Max over a grid of angles of the exact operator-norm error,
    using the cancellation-free form of paper eq. (73)."""
    Q = 2**m
    t = np.linspace(0, 2 * np.pi, N, endpoint=False)
    target = 0.5 * np.exp(1j * t)
    if not optimize:
        p = np.stack([(1 + np.cos(t)) / 4, (1 - np.cos(t)) / 4,
                      (1 + np.sin(t)) / 4, (1 - np.sin(t)) / 4], 1)
        a = np.floor(Q * p)
        r = (Q - a.sum(1)).astype(int)
        order = np.argsort(-(Q * p - a), 1)
        for k in range(4):
            sel = k < r
            a[np.arange(N)[sel], order[sel, k]] += 1
        z = ((a[:, 0] - a[:, 1]) + 1j * (a[:, 2] - a[:, 3])) / Q
        return float(err73(z, target).max())
    A0, B0 = np.floor(Q / 2 * np.cos(t)), np.floor(Q / 2 * np.sin(t))
    best = np.full(N, np.inf)
    for dA in range(-3, 5):
        for dB in range(-3, 5):
            A, B = A0 + dA, B0 + dB
            ok = ((A + B) % 2 == 0) & (np.abs(A) + np.abs(B) <= Q)
            e = err73((A + 1j * B) / Q, target)
            best = np.where(ok, np.minimum(best, e), best)
    return float(best.max())


def err73(z, target):
    r = np.abs(z)
    e2 = np.abs(z - target) ** 2
    D = r - 0.5
    return np.sqrt((6 - 8 * r**2) * e2 + 8 * (r + 0.5) ** 2 * D**2)


def m_needed_paper(eps):
    delta = min(eps / 5, 1 / 8)
    return math.ceil(math.log2(2 * math.sqrt(2) / delta))


# ------------------------------------------------------- 3. lower bound
def lower_bound_depth(eps, g=8, r=3):
    """Smallest d allowed by the counting argument in Theorem 9's proof
    (light cone has <= (r^d-1)/(r-1) gates, each specified in <= d*g*r^(dr+1)
    ways, times r^d+1 choices of the input wire)."""
    need = math.log2(math.floor(1 / (4 * eps)))
    d = 0
    while True:
        d += 1
        G = (r**d - 1) / (r - 1)
        log_count = math.log2(r**d + 1) + G * math.log2(d * g * r ** (d * r + 1))
        if log_count >= need:
            return d


def main():
    random.seed(0)
    thetas = [1.0, 2.5, 4.0, 5.5]
    # depth depends only on ell = ceil(log2 m); sample both ends of each ell
    ms = sorted({m for ell in range(1, 10)
                 for m in (2**(ell - 1) + 1, 2**ell) if m >= 2})
    rows = depth_table(ms, thetas)

    fits = {v: {k: fit_linear(rows, v, k) for k in KEYS} for v in VARIANTS}
    print("=== depth = a * ceil(log2 m) + b   (worst case over angles) ===")
    for v in VARIANTS:
        for k in KEYS:
            a, b, res, _ = fits[v][k]
            print(f"{v:9s} {k:20s} a={a:7.3f}  b={b:8.3f}  max residual={res:.2f}")

    # error constant: worst error ~ C * 2^-m
    C = {}
    for opt in (False, True):
        cs = [worst_error(m, opt) * 2**m for m in range(12, 33)]
        C[opt] = (max(cs[-10:]), cs)
    print(f"\nworst-case error * 2^m  (paper rounding)    -> C = {C[False][0]:.3f}")
    print(f"worst-case error * 2^m  (optimized rounding) -> C = {C[True][0]:.3f}")
    print(f"paper's guarantee: C <= 5 * 2*sqrt(2) = {10*math.sqrt(2):.3f}")

    def m_emp(eps, opt):
        return math.ceil(math.log2(C[opt][0] / eps))

    eps_list = [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-50, 1e-100]
    table = []
    for eps in eps_list:
        row = {"eps": eps}
        for label, m in (("paper", m_needed_paper(eps)),
                         ("emp", m_emp(eps, False)),
                         ("opt", m_emp(eps, True))):
            ell = math.ceil(math.log2(m))
            row[f"m_{label}"] = m
            row[f"ell_{label}"] = ell
        for v in VARIANTS:
            for k in KEYS:
                a, b, _, by = fits[v][k]
                ell = row["ell_paper"]
                row[f"{v}_{k}"] = by.get(ell, round(a * ell + b))
            a, b, _, by = fits[v]["t_depth"]
            row[f"{v}_t_depth_opt"] = by.get(row["ell_opt"], round(a * row["ell_opt"] + b))
            a, b, _, by = fits[v]["depth_cliff_toffoli"]
            row[f"{v}_depth_opt"] = by.get(row["ell_opt"], round(a * row["ell_opt"] + b))
        row["lower_bound"] = lower_bound_depth(eps)
        row["gridsynth_t"] = round(3 * math.log2(1 / eps))
        table.append(row)

    print("\n=== by precision (best variant = lazy) ===")
    hdr = ("eps", "m", "ell", "C+Toff depth", "Clifford+T depth", "T-depth",
           "T-depth(opt m)", "LB", "gridsynth T~3log2")
    print(" | ".join(hdr))
    for r in table:
        print(f"{r['eps']:.0e} | {r['m_paper']} | {r['ell_paper']} | "
              f"{r['paper_depth_cliff_toffoli']}/{r['lazy_depth_cliff_toffoli']} | "
              f"{r['paper_depth_clifford_t']}/{r['lazy_depth_clifford_t']} | "
              f"{r['paper_t_depth']}/{r['lazy_t_depth']} | {r['lazy_t_depth_opt']} | "
              f"{r['lower_bound']} | {r['gridsynth_t']}")

    # crossover: smallest eps where lazy T-depth (opt m) < 3 log2(1/eps)
    cross = {}
    for v in VARIANTS:
        for opt in (False, True):
            k = 1
            while True:
                eps = 10.0 ** -k
                m = m_emp(eps, True) if opt else m_needed_paper(eps)
                ell = math.ceil(math.log2(m))
                a, b, _, by = fits[v]["t_depth"]
                td = by.get(ell, a * ell + b)
                if td < 3 * math.log2(1 / eps):
                    cross[f"{v}_{'opt' if opt else 'paper'}"] = k
                    break
                k += 1
    print("\nT-depth crossover vs gridsynth (eps = 10^-k):", cross)

    with open("results.json", "w") as f:
        json.dump({"fits": {v: {k: fits[v][k][:3] for k in KEYS} for v in VARIANTS},
                   "by_ell": {v: {k: fits[v][k][3] for k in KEYS} for v in VARIANTS},
                   "error_constant": {"paper": C[False][0], "optimized": C[True][0]},
                   "table": table, "crossover_k": cross,
                   "rows": rows}, f, indent=1, default=float)
    print("wrote results.json")


if __name__ == "__main__":
    main()
