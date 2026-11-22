"""E610: forced depth from the single-entry sde bound (E603) vs the joint (cos,sin) bound with the numerically fitted constant D*M^2 <= 2.6 (h=3..6, joint_lattice.py; extrapolated, NOT proved)."""
import math
from mpmath import mp, mpf
import sde_bound as S
mp.dps = 80
def hmin_single(eps):
    need = 1 / (2 * mpf(eps))
    h = 1
    while S.K_upper(h) < need: h += 1
    return h
def hmin_joint(eps, c=2.6):
    h = 1
    while mpf(c) / mpf(4) ** (h + 1) > 2 * mpf(eps): h += 1
    return h
def depth(h, r=2):
    d = 1
    while r ** (d - 1) < h: d += 1
    return d
print("eps | h_single d_single | h_joint d_joint | h_joint(c=1.0) d")
for e in ["1e-3", "1e-6", "1e-10", "1e-15", "1e-20", "1e-30", "1e-60", "1e-100", "1e-300"]:
    hs = hmin_single(e); hj = hmin_joint(e); h1 = hmin_joint(e, 1.0)
    print(e, "|", hs, depth(hs), "|", hj, depth(hj), "|", h1, depth(h1))
