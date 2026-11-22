"""Independent exhaustive search for the optimal four-type weights n_j (E502).

Block z = sigma/(2Q), sigma = sum_j n_j w^j (w = e^{i pi/4}), integers |n_j| <= Q/2 (thresholds M_j = Q/2 - n_j in [0,Q]).
True error of the OAA-amplified block:   E(z, t)^2 = 2 - 2 alpha(r) cos(arg z - t),  alpha(r) = 3r - 4r^3,  t = theta/2
(gatesim.py verifies this against the dense circuit).   Exact rewriting used here (no cancellation):
   E^2 = (2r-1)^2 (2r+2) + 4 alpha(r) sin^2((arg z - t)/2).

 brute_best(t, m)    : all (Q+1)^4 vectors (m <= 6), returns min E and the vector.
 points(m, ...)      : ALL vectors whose z lies in the annulus E_radial <= E_hi (rigorous: E >= sqrt((2r-1)^2(2r+2))).
 sup_cover(...)      : exact sup_t min_k E_k(t) from the interval-cover characterisation.
"""
import math
import numpy as np

S2 = math.sqrt(2.0)


def alpha(r):
    return 3 * r - 4 * r ** 3


def E_of(sig_re, sig_im, Q, t):
    """E for sigma (float arrays) and target angle t."""
    s2 = sig_re ** 2 + sig_im ** 2
    amod = np.sqrt(s2)
    r = amod / (2 * Q)
    two_r_m1 = (s2 - Q ** 2) / (amod + Q) / Q            # 2r-1
    rho = two_r_m1 ** 2 * (2 * r + 2)
    phi = np.arctan2(sig_im, sig_re)
    d = phi - t
    return np.sqrt(rho + 4 * alpha(r) * np.sin(d / 2) ** 2)


def vec_sigma(n):
    n0, n1, n2, n3 = n
    return n0 + (n1 - n3) / S2, n2 + (n1 + n3) / S2


def brute_best(t, m, chunk=1):
    """exhaustive over all (Q+1)^4 integer vectors in [-Q/2, Q/2]^4 (vectorised over n0, n2 and n1)."""
    Q = 2 ** m
    h = Q // 2
    rng = np.arange(-h, h + 1)
    best = (9.0, None)
    N0, N2 = np.meshgrid(rng, rng, indexing="ij")
    for n1 in rng:
        for n3 in rng:
            re = N0 + (n1 - n3) / S2
            im = N2 + (n1 + n3) / S2
            e = E_of(re, im, Q, t)
            k = np.unravel_index(np.argmin(e), e.shape)
            if e[k] < best[0]:
                best = (float(e[k]), (int(rng[k[0]]), int(n1), int(rng[k[1]]), int(n3)))
    return best


def points(m, tlo, thi, c_hi, margin=None, K=2):
    """All vectors with radial deficit E_rad <= c_hi/Q^2 and arg in [tlo - margin, thi + margin] (first quadrant search:
    uses Im sigma >= 0 branch, so need 0 < tlo, thi < pi/2 - small).  Returns phi, rho, alpha, n (int32, 4 x N)."""
    Q = 2 ** m
    h = Q // 2
    E_hi = c_hi / Q ** 2
    if margin is None:
        margin = 3 * E_hi + 0.01
    lo, hi = tlo - margin, thi + margin
    band = E_hi / math.sqrt(3) * 1.001 * Q            # | |sigma| - Q | <= band   (|2r-1| <= E_hi/sqrt(3))
    rng = np.arange(-h, h + 1)
    out_phi, out_rho, out_al, out_n = [], [], [], []
    n0 = rng[None, :]
    n3 = rng[:, None]
    for n1 in rng:
        p = (n1 - n3) / S2                # (Q+1, 1)
        q = (n1 + n3) / S2
        re = n0 + p                        # (Q+1 , Q+1)
        # only Re sigma between Q cos(hi) and Q cos(lo) (+band) can reach the wedge
        mask = (re >= Q * math.cos(hi) - band - 1) & (re <= Q * math.cos(lo) + band + 1)
        if not mask.any():
            continue
        i3, i0 = np.nonzero(mask)
        re_v = re[i3, i0]
        q_v = np.broadcast_to(q, re.shape)[i3, i0]
        n3_v = rng[i3]
        n0_v = rng[i0]
        im_t = np.sqrt(np.maximum(Q ** 2 - re_v ** 2, 0))
        base = np.rint(im_t - q_v).astype(np.int64)
        for k in range(-K, K + 1):
            n2_v = base + k
            im = n2_v + q_v
            amod = np.hypot(re_v, im)
            ok = (np.abs(n2_v) <= h) & (np.abs(amod - Q) <= band)
            if not ok.any():
                continue
            phi = np.arctan2(im[ok], re_v[ok])
            ok2 = (phi >= lo) & (phi <= hi)
            if not ok2.any():
                continue
            sel = np.nonzero(ok)[0][ok2]
            re_s, im_s = re_v[sel], im[sel]
            s2 = re_s ** 2 + im_s ** 2
            am = np.sqrt(s2)
            r = am / (2 * Q)
            t1 = (s2 - Q ** 2) / (am + Q) / Q
            rho = t1 ** 2 * (2 * r + 2)
            out_phi.append(np.arctan2(im_s, re_s))
            out_rho.append(rho)
            out_al.append(alpha(r))
            out_n.append(np.stack([n0_v[sel], np.full(len(sel), n1), n2_v[sel], n3_v[sel]]).astype(np.int32))
    phi = np.concatenate(out_phi)
    o = np.argsort(phi, kind="stable")
    return (phi[o], np.concatenate(out_rho)[o], np.concatenate(out_al)[o], np.concatenate(out_n, axis=1)[:, o])


def gaps(phi, rho, al, e, t0, t1):
    """Return list of uncovered t-intervals inside [t0,t1] when each point k covers {t: E_k(t) <= e}."""
    ok = e * e > rho
    arg = np.where(ok, (e * e - rho) / (4 * al), -1.0)
    d = np.where(ok, 2 * np.arcsin(np.sqrt(np.clip(arg, 0, 1))), -1.0)       # half width; <0 => empty interval
    right = np.where(ok, phi + d, -np.inf)
    left = np.where(ok, phi - d, np.inf)
    PR = np.maximum.accumulate(right)
    SL = np.minimum.accumulate(left[::-1])[::-1]
    N = len(phi)
    # gap between point k and k+1:  (max(PR_k, phi_k), min(SL_{k+1}, phi_{k+1}))
    gl = np.maximum(PR[:-1], phi[:-1])
    gr = np.minimum(SL[1:], phi[1:])
    sel = np.nonzero(gr > gl)[0]
    res = []
    for k in sel:
        a, b = max(gl[k], t0), min(gr[k], t1)
        if b > a:
            res.append((a, b))
    # ends
    a, b = t0, min(SL[0], phi[0], t1)
    if b > a:
        res.append((a, b))
    a, b = max(PR[-1], phi[-1], t0), t1
    if b > a:
        res.append((a, b))
    return res


def sup_cover(phi, rho, al, t0, t1, e_hi, iters=60):
    """exact sup_t min_k E_k(t) over [t0,t1] (bisection on the cover characterisation)."""
    if gaps(phi, rho, al, e_hi, t0, t1):
        return None, None
    lo, hi = 0.0, e_hi
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if gaps(phi, rho, al, mid, t0, t1):
            lo = mid
        else:
            hi = mid
    g = gaps(phi, rho, al, lo, t0, t1)
    return hi, g


def points_fast(m, tlo, thi, c_hi, margin=None, block=2_000_000):
    """Same point set as points(), by sorting: pairs (n0,p) give Re sigma, pairs (n2,q) give Im sigma (p = n1-n3, q = n1+n3,
    p = q mod 2, |p|+|q| <= Q).  For each Re the Im values in the radial band are found by searchsorted."""
    Q = 2 ** m
    h = Q // 2
    E_hi = c_hi / Q ** 2
    if margin is None:
        margin = 3 * E_hi + 0.01
    lo, hi = tlo - margin, thi + margin
    band = E_hi / math.sqrt(3) * 1.001 * Q
    re_lo, re_hi = Q * math.cos(hi) - band - 1e-9, Q * math.cos(lo) + band + 1e-9
    im_lo, im_hi = Q * math.sin(lo) - band - 1e-9, Q * math.sin(hi) + band + 1e-9
    # Re side
    R_val, R_n0, R_p = [], [], []
    I_val, I_n2, I_q = [], [], []
    ar = np.arange(-h, h + 1)
    for p in range(-Q, Q + 1):
        off = p / S2
        a = max(-h, math.ceil(re_lo - off)); b = min(h, math.floor(re_hi - off))
        if b >= a:
            n0 = np.arange(a, b + 1)
            R_val.append(n0 + off); R_n0.append(n0.astype(np.int32)); R_p.append(np.full(len(n0), p, np.int32))
        a = max(-h, math.ceil(im_lo - off)); b = min(h, math.floor(im_hi - off))
        if b >= a:
            n2 = np.arange(a, b + 1)
            I_val.append(n2 + off); I_n2.append(n2.astype(np.int32)); I_q.append(np.full(len(n2), p, np.int32))
    R_val = np.concatenate(R_val); R_n0 = np.concatenate(R_n0); R_p = np.concatenate(R_p)
    I_val = np.concatenate(I_val); I_n2 = np.concatenate(I_n2); I_q = np.concatenate(I_q)
    out = []
    for par in (0, 1):
        sm = (I_q & 1) == par
        iv, i2, iq = I_val[sm], I_n2[sm], I_q[sm]
        o = np.argsort(iv)
        iv, i2, iq = iv[o], i2[o], iq[o]
        rm = (R_p & 1) == par
        rv, r0, rp = R_val[rm], R_n0[rm], R_p[rm]
        lo_im2 = np.maximum((Q - band) ** 2 - rv ** 2, 0)
        hi_im2 = (Q + band) ** 2 - rv ** 2
        good = hi_im2 > 0
        rv, r0, rp, lo_im2, hi_im2 = rv[good], r0[good], rp[good], lo_im2[good], hi_im2[good]
        L = np.searchsorted(iv, np.sqrt(lo_im2), side="left")
        H = np.searchsorted(iv, np.sqrt(hi_im2), side="right")
        cnt = H - L
        for s in range(0, len(rv), block):
            c = cnt[s:s + block]
            tot = int(c.sum())
            if tot == 0:
                continue
            ridx = np.repeat(np.arange(s, s + len(c)), c)
            start = np.cumsum(c) - c
            iidx = np.repeat(L[s:s + block] - start, c) + np.arange(tot)
            p_, q_ = rp[ridx], iq[iidx]
            ok = (np.abs(p_) + np.abs(q_) <= Q)
            re_s, im_s = rv[ridx][ok], iv[iidx][ok]
            n0_, n2_, p_, q_ = r0[ridx][ok], i2[iidx][ok], p_[ok], q_[ok]
            s2 = re_s ** 2 + im_s ** 2
            am = np.sqrt(s2)
            ok = np.abs(am - Q) <= band
            re_s, im_s, am, s2 = re_s[ok], im_s[ok], am[ok], s2[ok]
            n0_, n2_, p_, q_ = n0_[ok], n2_[ok], p_[ok], q_[ok]
            phi = np.arctan2(im_s, re_s)
            ok = (phi >= lo) & (phi <= hi)
            re_s, im_s, am, s2, phi = re_s[ok], im_s[ok], am[ok], s2[ok], phi[ok]
            n0_, n2_, p_, q_ = n0_[ok], n2_[ok], p_[ok], q_[ok]
            r = am / (2 * Q)
            t1 = (s2 - Q ** 2) / (am + Q) / Q
            rho = t1 ** 2 * (2 * r + 2)
            n1 = (p_ + q_) // 2
            n3 = (q_ - p_) // 2
            out.append((phi, rho, alpha(r), np.stack([n0_, n1, n2_, n3]).astype(np.int32)))
    phi = np.concatenate([o[0] for o in out])
    od = np.argsort(phi, kind="stable")
    return (phi[od], np.concatenate([o[1] for o in out])[od], np.concatenate([o[2] for o in out])[od],
            np.concatenate([o[3] for o in out], axis=1)[:, od])


def points_narrow(m, tlo, thi, c_hi, margin=None):
    """Vectorised version of points_fast for NARROW wedges (cheap even at m = 19: O(Q) work, 2Q+1 values of p)."""
    Q = 2 ** m
    h = Q // 2
    E_hi = c_hi / Q ** 2
    if margin is None:
        margin = 3 * E_hi + 1e-12
    lo, hi = tlo - margin, thi + margin
    band = E_hi / math.sqrt(3) * 1.001 * Q
    re_lo, re_hi = Q * math.cos(hi) - band - 1e-9, Q * math.cos(lo) + band + 1e-9
    im_lo, im_hi = Q * math.sin(lo) - band - 1e-9, Q * math.sin(hi) + band + 1e-9
    P = np.arange(-Q, Q + 1)
    off = P / S2

    def side(vlo, vhi):
        a = np.maximum(-h, np.ceil(vlo - off)).astype(np.int64)
        b = np.minimum(h, np.floor(vhi - off)).astype(np.int64)
        cnt = np.maximum(b - a + 1, 0)
        tot = int(cnt.sum())
        idx = np.repeat(np.arange(len(P)), cnt)
        start = np.cumsum(cnt) - cnt
        nn = np.repeat(a - start, cnt) + np.arange(tot)
        return nn, P[idx], nn + off[idx]
    R_n0, R_p, R_val = side(re_lo, re_hi)
    I_n2, I_q, I_val = side(im_lo, im_hi)
    out = []
    for par in (0, 1):
        sm = (I_q & 1) == par
        iv, i2, iq = I_val[sm], I_n2[sm], I_q[sm]
        o = np.argsort(iv)
        iv, i2, iq = iv[o], i2[o], iq[o]
        rm = (R_p & 1) == par
        rv, r0, rp = R_val[rm], R_n0[rm], R_p[rm]
        lo2 = np.maximum((Q - band) ** 2 - rv ** 2, 0)
        hi2 = (Q + band) ** 2 - rv ** 2
        good = hi2 > 0
        rv, r0, rp, lo2, hi2 = rv[good], r0[good], rp[good], lo2[good], hi2[good]
        L = np.searchsorted(iv, np.sqrt(lo2), side="left")
        H = np.searchsorted(iv, np.sqrt(hi2), side="right")
        c = H - L
        tot = int(c.sum())
        if tot == 0:
            continue
        ridx = np.repeat(np.arange(len(rv)), c)
        start = np.cumsum(c) - c
        iidx = np.repeat(L - start, c) + np.arange(tot)
        p_, q_ = rp[ridx], iq[iidx]
        ok = (np.abs(p_) + np.abs(q_) <= Q)
        re_s, im_s = rv[ridx][ok], iv[iidx][ok]
        n0_, n2_, p_, q_ = r0[ridx][ok], i2[iidx][ok], p_[ok], q_[ok]
        s2 = re_s ** 2 + im_s ** 2
        am = np.sqrt(s2)
        ok = np.abs(am - Q) <= band
        re_s, im_s, am, s2 = re_s[ok], im_s[ok], am[ok], s2[ok]
        n0_, n2_, p_, q_ = n0_[ok], n2_[ok], p_[ok], q_[ok]
        phi = np.arctan2(im_s, re_s)
        ok = (phi >= lo) & (phi <= hi)
        re_s, im_s, am, s2, phi = re_s[ok], im_s[ok], am[ok], s2[ok], phi[ok]
        n0_, n2_, p_, q_ = n0_[ok], n2_[ok], p_[ok], q_[ok]
        r = am / (2 * Q)
        t1 = (s2 - Q ** 2) / (am + Q) / Q
        rho = t1 ** 2 * (2 * r + 2)
        out.append((phi, rho, alpha(r), np.stack([n0_, (p_ + q_) // 2, n2_, (q_ - p_) // 2]).astype(np.int64)))
    phi = np.concatenate([o[0] for o in out])
    od = np.argsort(phi, kind="stable")
    return (phi[od], np.concatenate([o[1] for o in out])[od], np.concatenate([o[2] for o in out])[od],
            np.concatenate([o[3] for o in out], axis=1)[:, od])
