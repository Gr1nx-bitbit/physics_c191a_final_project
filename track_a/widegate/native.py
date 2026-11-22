"""Depth of the Corollary 1 circuit when the hardware natively supports multi-controlled gates with <= a controls
(neutral-atom style C^{a}Z / C^{a}X) and Fan-Out / parity gates with <= f targets.  Every gate = one layer (Clifford
single-qubit gates too).  Wide gates larger than the native arity are lowered by arity-ary AND trees (unitary, trees kept
alive between a compute/uncompute pair, E201-style pairing) and Fan-Out by (f+1)-ary copy trees (f=None: CNOT-only).
For every (m, a, f) we minimise over hierarchies (paper's b_i for k = 1..5, uniform b = ceil(m^(1/k)) for k = 1..8)
and the two L-merges.   Usage: python native.py m [variant]"""
import sys, math, json
from wg import *
from compile_wg import compile_wide

def candidates(m):
    for k in range(1, 6):
        yield f"paper-b k={k}", branching(m, k)
    for k in range(1, 9):
        b = max(2, math.ceil(m ** (1 / k) - 1e-9))
        bs = [b] * k
        if math.prod(bs) >= m:
            yield f"uniform k={k}", bs

def depth_native(circ, n0, a, f):
    flat, n = compile_wide(circ, n0, arity=a, fan_arity=f)
    return sched(flat, lambda g: 1), n

if __name__ == "__main__":
    m = int(sys.argv[1])
    variants = [sys.argv[2]] if len(sys.argv) > 2 else ["one", "paper"]
    A = [2, 3, 4, 5, 6, 8, 12, 16, 24, 32, 64, 128, 512]
    A = [a for a in A if a <= 2 * m]
    Q = 1 << m
    res = []
    for variant in variants:
        built = {}
        for name, bs in candidates(m):
            for merge in ("neg", "xor"):
                if variant == "paper":
                    circ, al, _ = build_amp_paper(m, (Q - 1,) * 3, len(bs), True, merge=merge, bs=bs)
                else:
                    circ, al, _ = build_amp_one(m, Q - 1, 0, len(bs), merge=merge, bs=bs)
                built[(name, merge)] = (circ, al, bs)
        for a in A:
            for f in (None, a):
                if f is not None and f < 2 and False:
                    continue
                best = None
                for (name, merge), (circ, al, bs) in built.items():
                    d, n = depth_native(circ, al.n, a, f)
                    if best is None or d < best[0]:
                        best = (d, name, merge, bs, n)
                rec = dict(variant=variant, m=m, a=a, f=f, depth=best[0], hierarchy=best[1], merge=best[2], bs=best[3])
                res.append(rec)
                print(f"{variant:5s} m={m} a={a:4d} f={str(f):4s} depth={best[0]:4d}  best: {best[1]} {best[2]} bs={best[3]}", flush=True)
    json.dump(res, open(f"native_{m}_{'_'.join(variants)}.json", "w"))
