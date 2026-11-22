"""Best worst-case Choi trace-norm error min_E sup_theta ||rho_E - rho_Rz(theta)||_1 over the (valid-layer) channel sets.
d<=2: exhaustive channel sets; d=3,4: sampled sets (so the numbers are UPPER bounds on the true optimum at that depth,
d<=2 numbers are exact).  Re-checks E010 with valid layers."""
import sys, math, random, itertools
import numpy as np
import chan

def collect_exhaustive(d, name):
    g1, g2 = chan.SETS[name]; n = 2**d
    cfgs = chan.layer_configs(n, g1, g2)
    per = [[c for c in cfgs if all(max(g[2:]) < 2**(l+1) for g in c)] for l in range(d)]
    res = {}
    for combo in itertools.product(*[range(len(p)) for p in per]):
        layers = [per[l][combo[l]] for l in range(d)][::-1]
        for k in range(n):
            r = chan.run(layers, n, k); res.setdefault(chan.key(r), r)
    return list(res.values())

def collect_sampled(d, name, N, seed=5):
    import importlib
    g1, g2 = chan.SETS[name]; random.seed(seed); res = {}
    for _ in range(N):
        cone = [0]; nxt = 1; rev = []
        for l in range(d):
            layer = []; used = set()
            for w in list(cone):
                if w in used: continue
                c = random.randrange(len(g1) + 2)
                if c == 0: continue
                if c <= len(g1): layer.append(("g", g1[c-1], w)); used.add(w); continue
                cands = [x for x in cone if x != w and x not in used]
                if cands and random.random() < 0.5: p = random.choice(cands)
                else: p = nxt; nxt += 1
                kind = random.choice(g2)
                a, b = ((w, p) if random.random() < .5 else (p, w)) if kind == "CX" else (w, p)
                layer.append(("2", kind, a, b)); used |= {w, p}
            for g in layer:
                for x in g[2:]:
                    if x not in cone: cone.append(x)
            rev.append(layer)
        layers = rev[::-1]; nn = nxt + 1; k = random.randrange(nxt + 1)
        r = chan.run(layers, nn, k); res.setdefault(chan.key(r), r)
    return list(res.values())

def floor(chs, ntheta=720):
    # rho layout from chan.run: index (out, ref); target Choi = |phi><phi|, phi = sum_r |Rz r> (x) |r> / sqrt2
    worst = 0; arg = None
    E = np.array(chs)
    for th in np.linspace(0, 2*np.pi, ntheta, endpoint=False):
        Rz = np.diag([np.exp(-1j*th/2), np.exp(1j*th/2)])
        phi = np.zeros(4, complex)
        for r in (0, 1):
            for o in (0, 1): phi[2*o + r] = Rz[o, r] / math.sqrt(2)
        P = np.outer(phi, phi.conj())
        e = min(np.abs(np.linalg.eigvalsh(c - P)).sum() for c in E)
        if e > worst: worst, arg = e, th
    return worst, arg

if __name__ == "__main__":
    for name in ("HT", "full"):
        for d in (1, 2):
            ch = collect_exhaustive(d, name)
            print(f"{name} d={d}: {len(ch)} channels (exhaustive)  worst-case Choi trace error = {floor(ch)[0]:.4f}")
        for d, N in ((3, 300000), (4, 100000)):
            ch = collect_sampled(d, name, N)
            print(f"{name} d={d}: {len(ch)} channels (sampled; floor is an UPPER bound on the optimum)  Choi trace err <= {floor(ch)[0]:.4f}")
