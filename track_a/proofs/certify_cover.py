"""Rigorous (ball-arithmetic) certification of sup_theta E*2^m <= c for fixed m, both lattices.

Setting (all in z-coordinates, z = (a + i b)/Q, Q = 2^m):
  single comparator : (a, b) in Z^2, |a|, |b| <= Q/2          (a = Q/2 - A, b = Q/2 - B, A,B in [0,Q])
  paper even-sum    : (a, b) in Z^2, a = b mod 2, |a|+|b| <= Q
Exact error of one OAA step (paper eq. 72):  E(p,t)^2 = 2 - 2 alpha(r) cos(arg p - t),  r = |p|/Q,
alpha(r) = 3r - 4r^3.  E(p,t) <= c/Q  <=>  cos(arg p - t) >= (1 - c^2/(2 Q^2))/alpha(r) =: kappa_p
<=> |arg p - t| <= acos(kappa_p).  The lattice+box is invariant under the dihedral group D4 and
E(g p, g t) = E(p, t), so t in [0, pi/4] suffices (this also covers theta = 2t over a full period,
since Rz(theta + 2 pi) = -Rz(theta) and -p is a lattice point).
We build, with python-flint arb balls (prec 120), INNER intervals (lower end rounded up, upper end
rounded down) of such t for each candidate p, and check that their union contains [0, pi/4]
(with the pi/4 end taken as an arb upper bound of pi/4).  If it does, then for EVERY t in
[0, pi/4] some admissible lattice point has E <= c/Q: a rigorous proof of sup_theta E 2^m <= c.
Candidate p are those with | |p| - Q/2 | <= rad (outside, E^2 Q^2 >= 12 y^2 exceeds c^2; see
`rad` below and the entry text for the justification, checked in exact integer arithmetic).

Usage: python certify_cover.py single 3 18 [c]      (lattice, m_lo, m_hi, c)
       python certify_cover.py bisect single 3 18     (smallest certified c per m, 5 digits)
"""
import sys
import numpy as np
from flint import arb, ctx

ctx.prec = 120


def candidates(m, lat, rad):
    Q = 2 ** m
    h = Q // 2
    # annulus | |p| - Q/2 | <= rad, argument in [-0.05, pi/4 + 0.05]
    pts = []
    a = np.arange(-2, h + 1 + int(rad) + 3, dtype=np.int64)
    for aa in a:
        # b range so that annulus
        rmin, rmax = max(Q / 2 - rad, 0), Q / 2 + rad
        # b^2 in [rmin^2 - aa^2, rmax^2 - aa^2]
        lo2, hi2 = rmin ** 2 - aa ** 2, rmax ** 2 - aa ** 2
        if hi2 < 0:
            continue
        blo = 0 if lo2 <= 0 else int(np.floor(np.sqrt(lo2))) - 1
        bhi = int(np.ceil(np.sqrt(hi2))) + 1
        for bb in range(max(blo, -2), bhi + 1):
            if lat == 'single':
                if abs(aa) > h or abs(bb) > h:
                    continue
            else:
                if (aa - bb) % 2 or abs(aa) + abs(bb) > Q:
                    continue
            ang = np.arctan2(bb, aa)
            if -0.05 <= ang <= np.pi / 4 + 0.05:
                pts.append((int(aa), int(bb)))
    return pts


def inner_intervals(pts, m, c):
    Q = arb(2) ** m
    c2 = arb(c) ** 2
    out = []
    for (a, b) in pts:
        r = arb(a * a + b * b).sqrt() / Q
        al = 3 * r - 4 * r ** 3
        if not (al > 0):
            continue
        kap = (1 - c2 / (2 * Q * Q)) / al
        if not (kap < 1):
            continue
        if not (kap > -1):
            continue
        w = kap.acos()
        ph = arb.atan2(arb(b), arb(a))
        lo = ph - w
        hi = ph + w
        out.append((float(lo.upper()), float(hi.lower()), lo.upper(), hi.lower()))
    return out


def covered(ints, tmax):
    ints = [(x[2], x[3]) for x in ints]
    ints.sort(key=lambda s: float(s[0].mid()))
    cur = arb(0)
    # need first interval start <= 0 (arb comparisons are rigorous: use .upper())
    cur_f = 0.0
    gaps = []
    reach = None
    for lo, hi in ints:
        if reach is None:
            if lo <= 0:
                reach = hi
            continue
        if lo <= reach:
            if hi > reach:
                reach = hi
        else:
            # lo > reach: gap, but only a gap if reach < tmax... record
            if reach < tmax:
                gaps.append((float(reach.mid()), float(lo.mid())))
                reach = hi if hi > reach else reach
    ok = reach is not None and reach >= tmax and not gaps
    return ok, gaps, reach


def run(lat, m, c):
    Q = 2 ** m
    rad = 0.62 * c / 2 * (1.0 if lat == 'single' else 1.0)
    # |y| <= c/(2 sqrt3) (lattice units) since E^2 Q^2 >= 12 y^2 up to O(1/Q); pad.
    rad = c / (2 * np.sqrt(3)) * 1.02 + 4.0 / Q
    pts = candidates(m, lat, rad)
    ints = inner_intervals(pts, m, c)
    tmax = (arb.pi() / 4).upper()
    ok, gaps, reach = covered(ints, tmax)
    return ok, len(pts), gaps


if __name__ == '__main__':
    args = sys.argv[1:]
    if args[0] == 'bisect':
        lat, mlo, mhi = args[1], int(args[2]), int(args[3])
        cdef = 2.0 if lat == 'single' else 2 * np.sqrt(2)
        for m in range(mlo, mhi + 1):
            lo, hi = 0.5, cdef + 0.2
            if not run(lat, m, hi)[0]:
                print(m, 'NOT covered even at', hi, flush=True)
                continue
            while hi - lo > 1e-5:
                mid = (lo + hi) / 2
                if run(lat, m, mid)[0]:
                    hi = mid
                else:
                    lo = mid
            print(f"{lat} m={m:2d} certified sup E*2^m <= {hi:.5f}", flush=True)
    else:
        lat, mlo, mhi = args[0], int(args[1]), int(args[2])
        c = float(args[3]) if len(args) > 3 else (2.0 if lat == 'single' else 2 * np.sqrt(2))
        for m in range(mlo, mhi + 1):
            ok, n, gaps = run(lat, m, c)
            print(f"{lat} m={m} c={c:.6f} candidates={n} covered={ok} gaps={gaps[:3]}", flush=True)
