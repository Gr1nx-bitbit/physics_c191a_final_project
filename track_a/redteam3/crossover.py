"""Total depth (feed-forward enforced) and T-depth of the explicit four-type circuit vs the single comparator vs gridsynth, over eps."""
import math, sys
from resources import build, compile_circ, tcount, total_depth, t_depth, Builder
sys.path.insert(0, "../redteam")
cache = {}
def metrics(m, kinds, fanfrac=1.0):
    key = (m, kinds, fanfrac)
    if key not in cache:
        fan = max(1, int(round(m * fanfrac)))
        B = build(m, kinds, fan, pool=False, seed=1, mode="worst")
        comp = compile_circ(B.g, "gidney")
        cache[key] = (tcount(comp), t_depth(comp), total_depth(comp), B.peak)
    return cache[key]
def m_needed(eps, C, kinds):
    # error ~ C/Q^2 (4-type) or C/Q (2-type): Q = 2^m
    return math.ceil(math.log2(C / eps) / 2) if kinds == 4 else math.ceil(math.log2(C / eps))
def gs(eps):
    L = math.log2(1 / eps)
    return 3.024 * L + 2.74, 7.54 * L + 14.7, 2.0 * (3.024 * L + 2.74)    # T, depth(letters), depth(merged)
print("eps    | 4-type m (C=9.0/20)  T  Tdepth depth(FF) qubits | single m  T Tdepth depth qubits | gridsynth T, depth letters, merged")
for k in (3, 6, 10, 15, 20, 25, 30, 40):
    eps = 10.0 ** -k
    r = {}
    for C in (9.0, 20.0):
        m = m_needed(eps, C, 4); r[C] = (m, metrics(m, 4))
    ms = m_needed(eps, 2.0, 2); s = metrics(ms, 2)
    g = gs(eps)
    print(f"1e-{k:<3d} | m={r[9.0][0]:3d}/{r[20.0][0]:3d}  T={r[9.0][1][0]:5d} Td={r[9.0][1][1]:3d} D={r[9.0][1][2]:4d} q={r[9.0][1][3]:4d} (C=20: D={r[20.0][1][2]}) | m={ms:3d} T={s[0]:5d} Td={s[1]:3d} D={s[2]:4d} q={s[3]:4d} | gs T={g[0]:.0f} D={g[1]:.0f}/{g[2]:.0f}", flush=True)
