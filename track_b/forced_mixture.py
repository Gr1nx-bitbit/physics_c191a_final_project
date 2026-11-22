"""E603: forced depth when the compiler may mix circuits with classical randomness: packing N_mix >= pi / (2 arcsin sqrt(D/2)), D = 2 eps_op."""
import math
import count_dp as C
def bits_mix(eps):
    D = 2 * eps
    return math.log2(math.pi / (2 * math.asin(math.sqrt(D / 2))))
print("eps   | log2 N det | log2 N mix | forced depth det (R1 upper, HT) | forced depth with mixing (R1 upper, HT) | old formula det / mix | sde det")
import sde_bound as S
gd, gn, ncx, ncz = C.GATESETS["HT"]; g1 = gd + gn; n2 = 2
for eps in [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-100, 1e-300]:
    nd, nm = C.eps_bits(eps), bits_mix(eps)
    f = lambda nb: C.first_d(lambda dd: math.log2(C.r1_upper(dd, gn, ncx, g1, n2, gd)), nb, 20)
    fo = lambda nb: C.first_d(lambda dd: C.bits_old(dd, g1, n2), nb, 20)
    print(f"{eps:6.0e} | {nd:8.1f} | {nm:8.1f} | {f(nd)} | {f(nm)} | {fo(nd)} / {fo(nm)} | {S.forced_depth_sde(eps)}")
