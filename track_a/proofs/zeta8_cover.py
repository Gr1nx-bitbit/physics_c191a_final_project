"""Four-type single-comparator block encoding with Z[omega], omega = e^{i pi/4}  (Clifford+T-exact types).

Branch register beta in {0,1}^2 (4 values j), threshold M_j in [0,Q], sign c_j = 1 - 2 M_j/Q = 2 n_j/Q, n_j = Q/2 - M_j.
SELECT_j = Z_f * Rz(j pi/2) (controlled on beta=j), Rz(j pi/2) = diag(omega^-j, omega^j).
Block = (1/4) sum_j c_j diag(omega^-j, omega^j) = diag(conj z, z),  z = (1/(2Q)) sum_j n_j omega^j,   |n_j| <= Q/2.
Target z* = e^{it}/2.  With sigma = sum_j n_j omega^j:  Re sigma = n_0 + p/sqrt2, Im sigma = n_2 + q/sqrt2,
p = n_1 - n_3, q = n_1 + n_3 (so p = q mod 2, |p|+|q| <= Q).  Exact one-step error E^2 = 2 - 2 alpha(|z|) cos(arg z - t).
This script computes  C(m) = sup_t E * Q^2  (Q = 2^m) by brute force over t on a fine grid (+ local refinement).
Usage: python zeta8_cover.py m_lo m_hi [oversample]
"""
import sys
import numpy as np

S2 = np.sqrt(2.0)


def best_error(t, Q, W=None):
    """min over admissible (n_0..n_3) of exact E at target angle t; returns (E, n tuple)."""
    h = Q // 2
    Tr, Ti = Q * np.cos(t), Q * np.sin(t)
    p = np.arange(-Q, Q + 1)
    W = W or 10.0 / Q
    while True:
        # Re part
        x = Tr - p / S2
        n0 = np.clip(np.rint(x), -h, h)
        r1 = x - n0                       # = Tr - Re(sigma)
        y = Ti - p / S2
        n2 = np.clip(np.rint(y), -h, h)
        r2 = y - n2
        ip = np.nonzero(np.abs(r1) <= W)[0]
        iq = np.nonzero(np.abs(r2) <= W)[0]
        if len(ip) and len(iq):
            P = p[ip][:, None]
            Qv = p[iq][None, :]
            ok = ((P - Qv) % 2 == 0) & (np.abs(P) + np.abs(Qv) <= Q)
            if ok.any():
                dre = -(r1[ip][:, None]) * np.ones((1, len(iq)))
                dim = -(r2[iq][None, :]) * np.ones((len(ip), 1))
                u = (dre + 1j * dim) / 2 * np.exp(-1j * t)       # (radial + i tangential) displacement, units 1/Q in z
                rad, tan = u.real, u.imag
                G = 4 * tan ** 2 + 12 * rad ** 2 + 8 / Q * rad * (tan ** 2 + rad ** 2)
                G = np.where(ok, G, np.inf)
                k = np.unravel_index(np.argmin(G), G.shape)
                n0v, n2v = n0[ip][k[0]], n2[iq][k[1]]
                pv, qv = p[ip][k[0]], p[iq][k[1]]
                n1, n3 = (pv + qv) // 2, (qv - pv) // 2
                # E^2 = 4X^2 + 12Y^2 + 8Y(X^2+Y^2) is an exact polynomial identity (lemmas.py L1); stable for tiny E
                return np.sqrt(max(G[k], 0.0)) / Q, (int(n0v), int(n1), int(n2v), int(n3)), G[k]
        W *= 2


def sup_over_t(m, over=1.0, tmax=np.pi / 8):
    Q = 2 ** m
    N = int(over * Q * Q * tmax / 2.0) + 1
    ts = np.linspace(0, tmax, N)
    vals = np.empty(N)
    for i, t in enumerate(ts):
        vals[i] = best_error(t, Q)[0] * Q * Q
    i = int(vals.argmax())
    return vals[i], ts[i], vals.mean(), N


if __name__ == '__main__':
    mlo, mhi = int(sys.argv[1]), int(sys.argv[2])
    over = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    for m in range(mlo, mhi + 1):
        v, t, mean, N = sup_over_t(m, over)
        print(f"m={m:2d} Q={2**m:5d} grid={N:7d}  sup_t E*Q^2 >= {v:.4f} (at t={t:.6f})  mean {mean:.4f}   [compare single lattice E*Q <= 2]", flush=True)


def refine_sup(m, over=1.0, ntop=30, tmax=np.pi / 8):
    """grid + local refinement around the ntop largest grid values (still only a lower bound on the sup)."""
    Q = 2 ** m
    N = int(over * Q * Q * tmax / 2.0) + 1
    ts = np.linspace(0, tmax, N)
    vals = np.array([best_error(t, Q)[0] * Q * Q for t in ts])
    top = np.argsort(vals)[-ntop:]
    best = (vals.max(), ts[vals.argmax()])
    step = ts[1] - ts[0]
    for i in top:
        lo = ts[i]
        w = step
        for _ in range(6):
            tt = np.linspace(lo - w, lo + w, 41)
            vv = np.array([best_error(t, Q)[0] * Q * Q for t in tt])
            j = int(vv.argmax())
            lo = tt[j]
            w /= 8
            if vv[j] > best[0]:
                best = (vv[j], tt[j])
    return best, vals.mean(), np.percentile(vals, 99)
