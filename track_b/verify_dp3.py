"""E609: explicit counts of canonical circuits under reduction rule sets (R1, HH, Hx, CXCX, ASAP) and a check that no channel is lost.
ASAP (R3): every gate at time layer t>=2 has at least one of its wires acted on in layer t-1 (else shift it one layer earlier: same unitary,
smaller sum of layer indices).  All rules strictly decrease (#gates, sum of layer indices) lexicographically, so a minimal circuit of any channel obeys all of them.
usage: verify_dp3.py HT D [channels]"""
import sys, math, itertools
sys.path.insert(0, "../track_a/redteam/lb")
import chan
import verify_r1_lib as lib
from verify_dp2 import classify

def asap_ok(layers):
    prev = set()
    for t, L in enumerate(layers):
        cur = set()
        for g in L:
            ws = (g[2],) if g[0] == "g" else (g[2], g[3])
            cur |= set(ws)
            if t >= 1 and not (set(ws) & prev):
                return False
        prev = cur
    return True

def kept(layers_rev, rules):
    layers = layers_rev[::-1]
    if "ASAP" in rules and not asap_ok(layers):
        return None
    dead, bad = classify(layers, rules)
    if bad: return None
    return dead

if __name__ == "__main__":
    name = sys.argv[1]; d = int(sys.argv[2]); chk = len(sys.argv) > 3
    g1, g2 = chan.SETS[name]
    rulesets = [("R1",), ("R1", "HH"), ("R1", "HH", "Hx", "CXCX"), ("R1", "ASAP"), ("R1", "HH", "ASAP"), ("R1", "HH", "Hx", "CXCX", "ASAP")]
    res = {r: 0 for r in rulesets}
    chans = {r: set() for r in rulesets}
    allch = {}
    for layers_rev, W in lib.circuits(d, g1, g2):
        layers = layers_rev[::-1]
        for r in rulesets:
            dead = kept(layers_rev, r)
            if dead is None: continue
            if len(dead) == 0: ks = list(range(W + 1))
            elif len(dead) == 1: ks = [next(iter(dead))]
            else: continue
            res[r] += len(ks)
            if chk:
                for k in ks:
                    rho = chan.run(layers, W + 1, k)
                    chans[r].add(chan.key(rho))
    for r in rulesets:
        print(name, d, r, res[r], (len(chans[r]) if chk else ""), flush=True)
