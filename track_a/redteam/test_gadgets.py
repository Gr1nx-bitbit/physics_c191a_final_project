import itertools, random
import numpy as np
from circ import *

def unitary(circ, n):
    U = np.zeros((2**n, 2**n), complex)
    for x in range(2**n):
        st = simulate(circ, {x: 1.0}, check=False)
        for k, a in st.items(): U[k, x] = a
    return U

# Toffoli(a=0,b=1,t=2): bit q of key = qubit q
T = np.zeros((8, 8))
for x in range(8):
    a, b, t = x & 1, (x >> 1) & 1, (x >> 2) & 1
    T[x ^ (4 if a and b else 0), x] = 1
for name, f in [("nc", nc_toffoli), ("amm", amm_toffoli)]:
    c = f(0, 1, 2)
    U = unitary(c, 3)
    ph = U[np.nonzero(T)][0] if False else None
    # equal up to global phase
    idx = np.argmax(abs(T.flatten()))
    g = (U.flatten()[idx])
    print(name, "equals Toffoli up to phase:", np.allclose(U, g * T), "global phase", np.round(g, 4),
          "T-count", tcount(c), "T-depth", t_depth(c), "total depth", total_depth(c), "len", len(c))
# Gidney AND on fresh target: check output state and mu round trip (uncompute) over all inputs incl. superposition
c = gidney_and(0, 1, 2)
print("gidney_and T-count", tcount(c), "T-depth(isolated)", t_depth(c), "depth", total_depth(c))
for x in range(4):
    st = simulate(c, {x: 1.0}, check=False)
    (k, a), = st.items()
    print(" in", x, "-> key", k, "amp", np.round(a, 6))
# superposition test: state (|00>+|01>+|10>+|11>)/2 on controls with an extra reference qubit entangled
init = {}
for x in range(4):
    init[x | (x << 3)] = 0.5   # reference qubits 3,4 copy of controls
for seed in range(8):
    st = simulate(c + [("mu", 0, 1, 2)], init, rng=random.Random(seed))
    ok = all(abs(st.get(k, 0) - v) < 1e-9 for k, v in init.items()) and len(st) == 4
    print(" seed", seed, "AND then measurement-uncompute restores superposition:", ok)
