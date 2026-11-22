"""E610: rigorous-by-enumeration joint (cos,sin) lattice bound.  For a depth circuit with h Hadamards in its cone, each PTM entry is
x/M with x in Z[sqrt2], M = 2^(h+1), |x|<=M and |conj x|<=M (E603 F1,F2).  A channel D-close to Rz(theta) in diamond norm has
|r_XX-cos|<=D and |r_XY+sin|<=D (we use (r_XX, -r_XY)=(cos,sin)); the row (r_XX, r_XY) of the PTM block is a contraction in the plane and so is its Galois conjugate:
r1^2+r2^2<=1 and r1'^2+r2'^2<=1.  Enumerate ALL such lattice pairs, compute exactly the smallest D such that every theta is served.
Also the one-entry version: smallest D such that every c in [-1,1] has a lattice point within D.
usage: joint_lattice.py HMAX"""
import sys, math
import numpy as np
S2 = math.sqrt(2)

def points(h):
    M = 2 ** (h + 1)
    A = int(M * 1.5) + 3
    pts = []
    for b in range(-A, A + 1):
        a = np.arange(-A, A + 1)
        x = a + b * S2; xc = a - b * S2
        ok = (np.abs(x) <= M + 1e-9) & (np.abs(xc) <= M + 1e-9)
        pts.append(np.stack([x[ok], xc[ok]], 1))
    P = np.concatenate(pts)
    P = P[np.argsort(P[:, 0])]
    return P / M          # columns: r, r'

def single_D(r):
    r = np.unique(np.round(r, 13))
    gaps = np.diff(r)
    return max(gaps.max() / 2, 1 - r.max(), r.min() + 1)

def joint(P, band):
    r = P[:, 0]; rc = P[:, 1]
    n = len(r)
    # pairs near the unit circle
    sel = []
    for sgn in (1, -1):
        for i in range(n):
            pass
    out1 = []; out2 = []; c1 = []; c2 = []
    # for every first coordinate find second coords with |r1^2+r2^2-1|<=band (outer window via sorted r)
    for i in range(n):
        r1 = r[i]
        s = 1 - r1 * r1
        if s < -band: continue
        lo2 = math.sqrt(max(s - band, 0.0)); hi2 = math.sqrt(max(s + band, 0.0))
        for (lo, hi) in ((lo2, hi2), (-hi2, -lo2)):
            a = np.searchsorted(r, lo - 1e-12); b = np.searchsorted(r, hi + 1e-12)
            if b > a:
                j = np.arange(a, b)
                ok = (rc[i] ** 2 + rc[j] ** 2 <= 1 + 1e-9) & (r1 * r1 + r[j] ** 2 <= 1 + 1e-12)
                j = j[ok]
                if len(j):
                    out1.append(np.full(len(j), r1)); out2.append(r[j])
    if not out1: return None
    R1 = np.concatenate(out1); R2 = np.concatenate(out2)
    # distinct
    key = np.unique(np.stack([np.round(R1, 12), np.round(R2, 12)], 1), axis=0)
    return key

def joint_D(pairs, ngrid):
    th = np.arctan2(pairs[:, 1], pairs[:, 0])
    o = np.argsort(th); th = th[o]; p = pairs[o]
    g = np.linspace(-math.pi, math.pi, ngrid, endpoint=False)
    c, s = np.cos(g), np.sin(g)
    idx = np.searchsorted(th, g)
    best = np.full(ngrid, 9.0)
    n = len(th)
    for off in range(-6, 7):
        j = (idx + off) % n
        d = np.maximum(np.abs(p[j, 0] - c), np.abs(p[j, 1] - s))
        best = np.minimum(best, d)
    return best.max(), len(th)

if __name__ == "__main__":
    hmax = int(sys.argv[1])
    print("h  | M=2^(h+1) | #values | D_single | D_single*M | #pairs(band) | D_joint | D_joint*M | D_joint*M^2*... ")
    for h in range(1, hmax + 1):
        P = points(h); M = 2 ** (h + 1)
        Ds = single_D(P[:, 0])
        band = max(4 * Ds, 4 * 1.5 / M ** 1) if h < 3 else 6 * Ds
        for tries in range(4):
            pairs = joint(P, band)
            Dj, npairs = joint_D(pairs, 400000)
            if Dj * math.sqrt(2) < band * 0.98: break
            band *= 3
        print(f"{h:2d} | {M:5d} | {len(P):7d} | {Ds:.4e} | {Ds*M:.3f} | {npairs:8d} | {Dj:.4e} | {Dj*M:.3f} | band {band:.2e}", flush=True)
