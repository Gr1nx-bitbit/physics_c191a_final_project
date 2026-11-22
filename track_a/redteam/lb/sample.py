"""Random cone-circuit sampling for depth d (lower estimate of #distinct channels) with Chao1 estimate.
usage: sample.py depth set nsamples"""
import sys, math, random
import numpy as np
import chan
from collections import Counter

d = int(sys.argv[1]); name = sys.argv[2]; N = int(sys.argv[3])
g1, g2 = chan.SETS[name]
random.seed(5)
n = 2 ** d
cnt = Counter()
for _ in range(N):
    cone = [0]; nxt = 1
    layers_rev = []
    for l in range(d):                      # l = distance from the end
        layer = []; used = set()
        for w in list(cone):
            if w in used: continue
            r = random.random()
            opts = 1 + len(g1) + 1
            c = random.randrange(opts)
            if c == 0: continue
            if c <= len(g1):
                layer.append(("g", g1[c - 1], w)); used.add(w); continue
            # 2-qubit gate: partner = another cone wire (unused) or fresh
            cands = [x for x in cone if x != w and x not in used]
            if cands and random.random() < 0.5:
                p = random.choice(cands)
            else:
                p = nxt; nxt += 1
            kind = random.choice(g2)
            if kind == "CX":
                a, b = (w, p) if random.random() < 0.5 else (p, w)
            else:
                a, b = w, p
            layer.append(("2", kind, a, b)); used |= {w, p}
        for g in layer:
            for x in (g[2:] if g[0] == "2" else g[2:]):
                if x not in cone: cone.append(x)
        layers_rev.append(layer)
    layers = layers_rev[::-1]
    nw = max(nxt, 1)
    k = random.randrange(nw + 1)            # k == nw -> data wire not in cone (a dummy extra wire)
    nn = nw + 1
    cnt[chan.key(chan.run(layers, nn, k if k < nw else nw))] += 1
D = len(cnt); f1 = sum(1 for v in cnt.values() if v == 1); f2 = sum(1 for v in cnt.values() if v == 2)
chao = D + (f1 * f1 / (2 * f2) if f2 else f1 * (f1 - 1) / 2)
print(f"depth={d} set={name} samples={N} distinct={D} singletons={f1} doubletons={f2} chao1~{chao:.0f} (log2 {math.log2(max(D,1)):.2f} / {math.log2(max(chao,1)):.2f})")
