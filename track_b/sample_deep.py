"""E605: sampled LOWER estimate of the number of distinct HT channels at depth d=5,6 (exhaustive impossible: R1 count 1.7e12).
Random R1-style circuits with cone width capped at WCAP (dense simulation): layers 0..d-2 random gates, the earliest layer is H/idle only
(R1) plus an optional CX whose control is the data wire. Distinct channel keys + Chao1 / Good-Turing coverage.
usage: sample_deep.py SET DEPTH WCAP NSAMPLES SEED"""
import sys, math, random, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, "../track_a/redteam/lb")
import chan

def one(name, d, wcap, rng):
    g1, g2 = chan.SETS[name]
    cone = [0]; nxt = 1; rev = []
    pgate = rng.choice([0.4, 0.6, 0.8])
    for l in range(d - 1):
        layer = []; used = set()
        for w in list(cone):
            if w in used: continue
            r = rng.random()
            if r > pgate: continue
            if rng.random() < 0.5:
                layer.append(("g", rng.choice(g1), w)); used.add(w); continue
            cands = [x for x in cone if x != w and x not in used]
            if cands and rng.random() < 0.4:
                p = rng.choice(cands)
            else:
                if nxt >= wcap: continue
                p = nxt; nxt += 1
            kind = rng.choice(g2)
            a, b = ((w, p) if rng.random() < .5 else (p, w)) if kind == "CX" else (w, p)
            layer.append(("2", kind, a, b)); used |= {w, p}
        for g in layer:
            for x in g[2:]:
                if x not in cone: cone.append(x)
        rev.append(layer)
    # earliest layer (R1): H on each wire w.p. 0.5 (non-diagonal gates only), optionally one CX with data control
    last = []; used = set()
    nondiag = [g for g in g1 if g in ("H", "X", "Y")]
    for w in cone:
        if rng.random() < 0.5:
            last.append(("g", rng.choice(nondiag), w)); used.add(w)
    k = rng.randrange(len(cone) + 1)
    if k < len(cone) and rng.random() < 0.3 and k not in used:
        cands = [x for x in cone if x != k and x not in used]
        if cands and rng.random() < 0.7:
            p = rng.choice(cands)
        elif nxt < wcap:
            p = nxt; nxt += 1; cone.append(p)
        else:
            p = None
        if p is not None:
            last.append(("2", "CX", k, p)); used |= {k, p}
    layers = [last] + rev[::-1]
    nw = max(nxt, len(cone))
    return chan.key(chan.run(layers, nw + 1, k if k < len(cone) else nw)), None

def work(args):
    name, d, wcap, n, seed = args
    rng = random.Random(seed)
    cnt = {}
    for _ in range(n):
        key, _ = one(name, d, wcap, rng)
        cnt[key] = cnt.get(key, 0) + 1
    return cnt

if __name__ == "__main__":
    name, d, wcap, N, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    P = 14
    t0 = time.time()
    with Pool(P) as pool:
        parts = pool.map(work, [(name, d, wcap, N // P, seed * 1000 + i) for i in range(P)])
    cnt = {}
    for c in parts:
        for k, v in c.items(): cnt[k] = cnt.get(k, 0) + v
    D = len(cnt); f1 = sum(1 for v in cnt.values() if v == 1); f2 = sum(1 for v in cnt.values() if v == 2)
    chao = D + (f1 * f1 / (2 * f2) if f2 else f1 * (f1 - 1) / 2)
    print(f"{name} d={d} wcap={wcap} samples={N}: distinct {D}  singletons {f1} doubletons {f2}  Chao1 lower estimate {chao:.0f} (log2 distinct {math.log2(D):.2f}, Chao1 {math.log2(chao):.2f})  coverage(Good-Turing)={1-f1/N:.4f}  {time.time()-t0:.0f}s")
