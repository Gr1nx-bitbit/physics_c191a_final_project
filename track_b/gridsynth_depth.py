"""ancilla-free upper bound on depth: pygridsynth word length (gates H,S,T,X; W = global phase ignored), worst over random angles,
as a function of the operator-norm error eps (diamond error <= 2 eps).  Context for the exact floors (E601) and annealing (E604)."""
import math, random
import mpmath
from pygridsynth.gridsynth import gridsynth_gates
mpmath.mp.dps = 60
random.seed(1)
angles = [mpmath.mpf(random.uniform(0, 2 * math.pi)) for _ in range(40)] + [mpmath.pi * mpmath.mpf(5) / 8, mpmath.pi / 8]
print("eps_op | max word length (depth, ancilla-free) | max T count | diamond error <= 2 eps")
for eps in (0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 1e-3, 1e-4, 1e-6, 1e-10):
    L = []; T = []
    for th in angles:
        w = gridsynth_gates(theta=th, epsilon=mpmath.mpf(eps))
        w = str(w).replace("W", "")
        L.append(len(w)); T.append(w.count("T"))
    print(f"{eps:7.0e} | {max(L):4d} | {max(T):3d} | {2*eps:.3g}")
