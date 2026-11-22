"""Exact max gap of {k*sqrt2 mod 1 : k = 0..N-1} via the three-gap theorem (checked against brute force), extending
zeta8_upper_bound.py to all m.  sqrt2 mod 1 = [0; 2,2,2,...]: q_{-1}=0,q_0=1, q_{k+1} = 2 q_k + q_{k-1}; d_k = ||q_k sqrt2|| = (sqrt2-1)^k."""
import mpmath as mp
mp.mp.dps = 80
LAM = mp.sqrt(2) - 1          # d_{k} = LAM^(k+1)?  d_0 = ||sqrt2|| ... computed numerically below


def conv():
    q = [1, 2]            # denominators of convergents of alpha = sqrt2 - 1 = [0;2,2,2..]: q0=1, q1=2, q2=5,...
    while len(q) < 400:
        q.append(2 * q[-1] + q[-2])
    return q


Q_ = conv()
ALPHA = mp.sqrt(2) - 1


def dist(k):
    x = Q_[k] * ALPHA
    return abs(x - mp.nint(x))


def maxgap(N):
    """max gap of {k*alpha mod 1, k=0..N-1}, alpha = sqrt2 - 1 (same gap set as sqrt2 since shift by integer)."""
    if N <= 1:
        return mp.mpf(1)
    # find k with q_k <= N-1 < q_{k+1}?  use Slater: N = a q_k + q_{k-1} + r, 1<=a<=a_{k+1}=2, 0<=r<q_k
    k = 0
    while Q_[k + 1] + Q_[k] <= N:      # need N >= q_k + q_{k-1}
        k += 1
    qk, qkm = Q_[k], (Q_[k - 1] if k >= 1 else 0)
    # q_{-1} = 0 convention for k = 0
    a = (N - qkm) // qk
    r = N - a * qk - qkm
    dk = dist(k)
    dkm = mp.mpf(1) if k == 0 else dist(k - 1)
    # Slater/Sos three-gap: lengths d_k (N-q_k times), d_{k-1}-a d_k (r times), d_{k-1}-(a-1) d_k (q_k-r >= 1 times)
    return dkm - (a - 1) * dk


if __name__ == '__main__':
    import numpy as np
    S2 = np.sqrt(np.longdouble(2))
    bad = 0
    for N in list(range(3, 400)) + [1000, 4096, 10007, 99999, 250001]:
        v = np.sort((np.arange(N, dtype=np.longdouble) * S2) % 1)
        g = float(max(np.diff(v).max(), 1 - v[-1] + v[0]))
        t = float(maxgap(N))
        if abs(g - t) > 1e-12:
            bad += 1
            if bad < 8:
                print("mismatch N=", N, g, t)
    print("mismatches:", bad)
