"""Unit tests of the gadgets on superpositions: ccx, and, andu, andm (both measurement outcomes), plus a
qubit index above 62 to exercise the two-word keys of sim.py."""
import numpy as np
from gates import expand
from sim import Sparse


def final(circ, force=None, seed=0, unc="meas"):
    s = Sparse([], rng=np.random.default_rng(seed), force=force)
    s.run(expand(circ, unc))
    return s.items()


def same(d1, d2):
    ks = set(d1) | set(d2)
    return max(abs(d1.get(k, 0) - d2.get(k, 0)) for k in ks)


for off in (0, 70):            # offset 70: all wires live in the high word
    c0, c1, t, sp = off, off + 1, off + 2, off + 3
    pre = [("h", c0), ("h", c1), ("h", sp), ("cx", sp, off + 4), ("t", c0), ("s", c1)]
    base = final(pre)
    # reference: ccx target = c0*c1 applied classically (compare with an explicit permutation of the base state)
    ref = {}
    for (kl, kh), a in base.items():
        def bit(q): return ((kl >> q) & 1) if q < 62 else ((kh >> (q - 62)) & 1)
        flip = bit(c0) & bit(c1)
        if t < 62: kl2, kh2 = kl ^ (flip << t), kh
        else: kl2, kh2 = kl, kh ^ (flip << (t - 62))
        ref[(kl2, kh2)] = a
    print(f"offset {off}:")
    print("  ccx   :", same(final(pre + [("ccx", c0, c1, t)]), ref))
    print("  and   :", same(final(pre + [("and", c0, c1, t)]), ref))
    for f in (0, 1):
        r = final(pre + [("and", c0, c1, t), ("andm", c0, c1, t)], force=f)
        print(f"  and+andm force={f}:", same(r, base))
    print("  and+andu:", same(final(pre + [("and", c0, c1, t), ("andu", c0, c1, t)]), base))
