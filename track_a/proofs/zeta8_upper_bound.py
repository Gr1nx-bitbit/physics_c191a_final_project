"""Explicit (decoupled, both-even) upper bound on sup_t E*Q^2 for the Z[omega] four-type scheme, for each m.

Restrict to p = 2a, q = 2b (so p = q mod 2 holds automatically), then
  Re sigma = n0 + a sqrt2,  Im sigma = n2 + b sqrt2,  n1 = a + b, n3 = b - a,
box |n_j| <= Q/2  <=  |a| + |b| <= Q/2 and |n0|,|n2| <= Q/2.
For t in [0, pi/8] (all other t by the symmetry t -> t + pi/4, t -> -t): a runs over N_a consecutive integers
a in [a0, a0+N_a) with a0 = ceil(Q/(2 sqrt2)) + 2 (so that |Tr - a sqrt2| <= Q/2 - 2), N_a = floor(Q/2 - a0 - |b|max...),
b over N_b consecutive integers symmetric about 0 with |b| <= Q/2 - (a0 + N_a).
For any real theta some a in a run of N consecutive integers has ||theta - a sqrt2|| <= r(N) = (max gap of {a sqrt2 mod 1: a<N})/2.
Then |dRe| <= r(N_a), |dIm| <= r(N_b), |u|^2 = (dRe^2 + dIm^2)/4 and E^2 Q^2 = 4x^2 + 12y^2 + (8/Q) y (x^2+y^2) <= 12|u|^2 (1 + 2|u|/(3Q)... bounded by 12|u|^2 + 8|u|^3/Q).
Reports B(m) = Q * sqrt(...), a rigorous (up to float64 gap computation) upper bound on sup_t E Q^2 over all t.
Usage: python zeta8_upper_bound.py
"""
import numpy as np

S2 = np.sqrt(np.longdouble(2))


from threegap import maxgap as _mg      # exact three-gap formula (validated against brute force in threegap.py)


def maxgap(N):
    return float(_mg(int(N)))


def bound(m):
    Q = 2 ** m
    a0 = int(np.ceil(Q / (2 * np.sqrt(2)))) + 2
    # choose Na, Nb to minimise the bound subject to a0 + Na + Nb/2 <= Q/2
    best = None
    room = Q // 2 - a0
    for fa in np.linspace(0.3, 0.9, 61):
        Na = int(fa * room)
        bmax = min(room - Na, int((0.5 - np.sin(np.pi / 8)) * Q / np.sqrt(2)) - 2)   # |Ti - b sqrt2| <= Q/2 - 2 as well
        Nb = 2 * bmax + 1       # b in [-bmax, bmax]
        if Na < 3 or Nb < 3:
            continue
        wa, wb = maxgap(Na) / 2, maxgap(Nb) / 2
        u2 = (wa ** 2 + wb ** 2) / 4
        G = 12 * u2 + 8 * u2 ** 1.5 / Q
        val = Q * np.sqrt(G)
        if best is None or val < best[0]:
            best = (val, Na, Nb, wa * Q, wb * Q)
    return best


if __name__ == '__main__':
    vals = []
    for m in list(range(8, 41)) + [48, 64, 80, 100, 128]:
        v, Na, Nb, wa, wb = bound(m)
        vals.append(v)
        print(f"m={m:2d}  rigorous bound sup_t E*Q^2 <= {v:6.2f}   (Na={Na}, Nb={Nb}, Q*w_a={wa:.2f}, Q*w_b={wb:.2f})")
    print('max over listed m:', max(vals), ' min:', min(vals))
