"""verify count_dp2 (R1+HH) and the extended rule set against explicit enumeration; also check no channel is lost (d<=3, d=4 optional)"""
import sys, math
sys.path.insert(0, "../track_a/redteam/lb")
import chan
import verify_r1_lib as lib
DIAG = {"T", "Tdg", "S", "Sdg", "Z"}

def wire_seqs(layers):
    """layers in time order -> dict wire -> list of gates ('H'|'T'|('cx_c',partner,..)...) """
    seq = {}
    for L in layers:
        for g in L:
            if g[0] == "g":
                seq.setdefault(g[2], []).append((g[1],))
            else:
                _, kind, a, b = g
                seq.setdefault(a, []).append((kind + "c", a, b))
                seq.setdefault(b, []).append((kind + "t", a, b))
    return seq

def classify(layers, rules):
    """return (dead_wires_set, bad) ; bad=True if a rule-violation that is always fatal (HH, CXCX) occurs"""
    seq = wire_seqs(layers)
    dead = set()
    bad = False
    for w, s in seq.items():
        first = s[0]
        if first[0] in DIAG or first[0] == "CXc" or first[0] == "CZc" or first[0] == "CZt":
            dead.add(w)
        if "Hx" in rules and len(s) >= 2 and s[0][0] == "H" and s[1][0] == "CXt":
            dead.add(w)
        if "HH" in rules:
            for x, y in zip(s, s[1:]):
                if x[0] == "H" and y[0] == "H":
                    bad = True
        if "CXCX" in rules:
            for x, y in zip(s, s[1:]):
                if x[0] in ("CXc", "CXt") and x == y:
                    bad = True
    return dead, bad

def counts(name, d, rules):
    g1, g2 = chan.SETS[name]
    n = 0
    for layers_rev, W in lib.circuits(d, g1, g2):
        layers = layers_rev[::-1]
        dead, bad = classify(layers, rules)
        if bad: continue
        if len(dead) == 0:
            n += W + 1
        elif len(dead) == 1:
            n += 1
    return n

if __name__ == "__main__":
    name = sys.argv[1]; dmax = int(sys.argv[2])
    for rules in (("R1",), ("R1", "HH"), ("R1", "HH", "Hx"), ("R1", "HH", "CXCX"), ("R1", "HH", "CXCX", "Hx")):
        print(rules, [counts(name, d, rules) for d in range(1, dmax + 1)], flush=True)
