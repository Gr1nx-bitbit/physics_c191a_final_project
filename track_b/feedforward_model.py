"""E608: (1) forced depth in the bounded-fan-in dependency-DAG model (arity r) from the sde bound;
(2) explicit check that with UNBOUNDED fan-in free classical processing the light cone is unbounded at constant depth:
    teleportation chain of n hops, quantum depth 5 (H, CX | CX | H | measure) for every n, output = input after a Pauli correction that is
    a parity of 2n outcomes.  Simulated exactly for n=1..3 over all 4^n outcome strings, random input state."""
import numpy as np, itertools, sys
import sde_bound as S

def table():
    print("forced depth (sde, E603 F1-F4) in the dependency-DAG model, node fan-in <= r (quantum inputs + classical inputs), every node one layer:")
    print("eps     | r=2 | r=3 | r=4 | r=5 | r=8")
    for e in [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-100, 1e-300]:
        print(f"{e:7.0e} | " + " | ".join(f"{S.forced_depth_sde(e, r):3d}" for r in (2, 3, 4, 5, 8)))

H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
def apply1(psi, U, q, n):
    psi = np.moveaxis(psi, q, 0); psi = np.tensordot(U, psi, axes=(1, 0)); return np.moveaxis(psi, 0, q)
def applycx(psi, c, t):
    psi = psi.copy(); idx = [slice(None)] * psi.ndim; idx[c] = 1
    sub = psi[tuple(idx)]                        # axes of psi without c
    tt = t if t < c else t - 1
    psi[tuple(idx)] = np.flip(sub, axis=tt)
    return psi
def chain(nhops, rng):
    n = 1 + 2 * nhops                            # qubit 0 = data; (a_i, b_i) = (2i-1, 2i)
    psi = np.zeros((2,) * n, complex); psi[(0,) * n] = 1
    v = rng.normal(size=2) + 1j * rng.normal(size=2); v /= np.linalg.norm(v)
    psi = np.tensordot(np.array([[v[0], 0], [v[1], 0]]), psi, axes=(1, 0))      # data qubit := v (on axis 0)
    ref = v
    for i in range(1, nhops + 1):                # layer 1-2: Bell pairs, all in parallel
        psi = apply1(psi, H, 2 * i - 1, n)
    for i in range(1, nhops + 1):
        psi = applycx(psi, 2 * i - 1, 2 * i)
    for i in range(1, nhops + 1):                # layer 3: Bell-measurement CX: x_{i-1} -> a_i, x_0 = data, x_j = b_j
        src = 0 if i == 1 else 2 * (i - 1)
        psi = applycx(psi, src, 2 * i - 1)
    for i in range(1, nhops + 1):                # layer 4: H on x_{i-1}
        src = 0 if i == 1 else 2 * (i - 1)
        psi = apply1(psi, H, src, n)
    worst = 0
    X = np.array([[0, 1], [1, 0]]); Z = np.diag([1, -1])
    for outs in itertools.product((0, 1), repeat=2 * nhops):   # outcomes (m_{x_{i-1}}, m_{a_i}) per hop
        p = psi
        for q, m in zip([0 if i == 1 else 2 * (i - 1) for i in range(1, nhops + 1)] , outs[0::2]):
            pass
        sl = [slice(None)] * n
        for i in range(1, nhops + 1):
            src = 0 if i == 1 else 2 * (i - 1)
            sl[src] = outs[2 * (i - 1)]; sl[2 * i - 1] = outs[2 * (i - 1) + 1]
        sl[2 * nhops] = slice(None)
        out = psi[tuple(sl)]
        # free classical function: parity of ALL a-outcomes -> X, parity of ALL x-outcomes -> Z
        xpar = sum(outs[1::2]) % 2; zpar = sum(outs[0::2]) % 2
        out = np.linalg.matrix_power(X, xpar) @ out if xpar else out
        out = np.linalg.matrix_power(Z, zpar) @ out if zpar else out
        nr = np.linalg.norm(out)
        if nr < 1e-12: continue
        fid = abs(np.vdot(ref, out / nr)) ** 2
        worst = max(worst, 1 - fid)
        assert abs(nr ** 2 - 4.0 ** (-nhops)) < 1e-12        # all branches equiprobable
    return worst

if __name__ == "__main__":
    table()
    rng = np.random.default_rng(1)
    for nh in (1, 2, 3, 4):
        print(f"teleportation chain, {nh} hops ({1+2*nh} qubits), quantum depth 5, output wire depends on {2*nh} outcomes: max infidelity over all branches = {chain(nh, rng):.2e}")
