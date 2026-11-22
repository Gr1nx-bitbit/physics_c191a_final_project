"""E609: exact count of canonical cone circuits after R1 (|0>-input) AND the HH reduction (two consecutive H on the same wire,
idles skipped, cancel) -- HT/HSTdg-type sets with one non-diagonal 1q gate (H) and CX only.
State (W, b, h): W cone wires, b dead-if-final wires (R1), h wires whose earliest-so-far gate is H (live; may not take H).
Superset-safe: CX CX cancellation and 'H then CX-target' are NOT used here.
usage: count_dp2.py [gd=1]      (gd = number of diagonal 1q gates: 1 for HT, 4 for HSTdg)"""
import sys, math
from math import comb


def dfact(n):
    r = 1
    for i in range(1, n, 2):
        r *= i
    return r


def transition(W, b, h, gd, last=False, n2=2, gn=1):
    nL = W - b - h
    out = {}
    for jD in range(b + 1):
        for jH in range(h + 1):
            for jL in range(nL + 1):
                idle = jD + jH + jL
                A = W - idle
                ways0 = comb(b, jD) * comb(h, jH) * comb(nL, jL)
                aH = h - jH
                aN = A - aH
                for sH in range(aH + 1):
                    for sn in range(aN + 1):
                        R = A - sH - sn
                        for f in range(R + 1):
                            if (R - f) % 2:
                                continue
                            k = (R - f) // 2
                            base = ways0 * comb(aH, sH) * comb(aN, sn) * comb(R, f) * dfact(2 * k) * n2 ** k * n2 ** f
                            for u in range(sn + 1):
                                dead = jD + k + f + sH + (sn - u)
                                if last and dead > 1:
                                    continue
                                c = base * comb(sn, u) * gn ** u * gd ** (sn - u) * gd ** sH
                                key = (W + f, dead, jH + u)
                                out[key] = out.get(key, 0) + c
    return out


def count(d, gd, detail=False):
    st = {(1, 0, 0): 1}
    for l in range(d):
        last = (l == d - 1)
        new = {}
        for (W, b, h), c in st.items():
            for key, v in transition(W, b, h, gd, last).items():
                new[key] = new.get(key, 0) + c * v
        st = new
    tot = 0
    for (W, b, h), c in st.items():
        if b == 0:
            tot += c * (W + 1)
        elif b == 1:
            tot += c
    return tot


if __name__ == "__main__":
    gd = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    dmax = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    import time
    for d in range(1, dmax + 1):
        t = time.time()
        n = count(d, gd)
        print(f"gd={gd} d={d}: R1+HH count {n} (2^{math.log2(n):.3f})  [{time.time()-t:.1f}s]", flush=True)
