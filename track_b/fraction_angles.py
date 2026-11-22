"""E605: the lower bound is not only a worst-angle statement.  A depth-d circuit family has at most C_d channels; each channel can be
within diamond D of Rz(theta) only for theta in an arc of length <= 2 arcsin(D); so the fraction of angles in [0,2pi) approximable
to D by depth-d circuits is <= C_d * 2 arcsin(D) / (2 pi) (any bound C_d on the number of channels).  Uses the R1 upper bound (HT)."""
import math
import count_dp as C
gd, gn, ncx, ncz = C.GATESETS["HT"]; g1 = gd + gn; n2 = 2
print("eps_op | d | log2 C_d (R1 upper / exact where known) | max fraction of angles approximable at depth d | => fraction needing depth >= d+1")
for eps in (1e-6, 1e-10, 1e-20):
    D = min(2 * eps, 1)
    for d in range(2, 9):
        c = C.r1_upper(d, gn, ncx, g1, n2, gd)
        frac = c * 2 * math.asin(D) / (2 * math.pi)
        if frac < 1:
            print(f"{eps:6.0e} | {d} | {math.log2(c):7.1f} | {frac:.3g} | {1-frac:.6f}")
