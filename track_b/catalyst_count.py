"""E605: probe of the 'clean |0> ancillas' assumption.  If a fixed, theta-independent catalyst that is a PRODUCT of b single-qubit
states (e.g. the Kim-Laakkonen phase-gradient state prod_k (|0> + e^{2 pi i 2^k/N}|1>)) is supplied, every cone input wire may be wired
to |0> or to any of the b catalyst qubits: counting bound multiplies by (b+1)^(#cone wires).  Plain canonical count (R1 invalid: inputs
are not |0>), HT gate set, then forced depth by packing."""
import math
import count_dp as C

def plain_catalyst(d, g1, n2, b):
    st = C.plain_states(d, g1, n2)
    return sum(c * (W + 1) * (b + 1) ** W for W, c in st.items())

print("forced min depth (eps_op, packing with diamond 2 eps): b=0 (clean, plain) / b=40 / b=108 / b=1000")
g1, n2 = 2, 2
for eps in (1e-3, 1e-6, 1e-10, 1e-20, 1e-100):
    nb = C.eps_bits(eps)
    row = []
    for b in (0, 40, 108, 1000):
        row.append(C.first_d(lambda dd: math.log2(plain_catalyst(dd, g1, n2, b)), nb, 20))
    print(f"  {eps:6.0e} (log2 N={nb:6.1f}) : " + " / ".join(map(str, row)))
