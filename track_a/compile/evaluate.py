"""End-to-end evaluation of a compiled Amp(W) circuit: simulate on |0..0>|psi>, psi in {0,1}, workspace included.
Returns ||Amp V0 + V0 Rz(theta)||_op (all qubits), workspace leakage and peak sparse support.
"""
import numpy as np
from gates import expand
from sim import Sparse


def evaluate(b, theta, uncompute="unitary", force=None, seed=0, expanded=None):
    ex = expanded if expanded is not None else expand(b["circ"], uncompute)
    assert b["nq"] <= 124, f"circuit has {b['nq']} qubits; simulator limit is 124"
    cols, leak, supp = [], 0.0, 0
    for psi in (0, 1):
        s = Sparse([b["sys"]] if psi else [], rng=np.random.default_rng(seed), force=force)
        s.run(ex)
        supp = max(supp, s.maxsupport)
        leak = max(leak, s.outside(b["data"]))
        # subtract the ideal  -V0 Rz|psi>:  Amp V0 |psi> + V0 Rz |psi>
        ph = np.exp(-1j * theta / 2) if psi == 0 else np.exp(1j * theta / 2)
        d = s.items()
        key = Sparse([b["sys"]] if psi else []).items().popitem()[0]
        d[key] = d.get(key, 0) + ph
        cols.append(d)
    keys = sorted(set(cols[0]) | set(cols[1]))
    M = np.array([[c.get(k, 0) for c in cols] for k in keys])
    return float(np.linalg.svd(M, compute_uv=False)[0]), leak, supp
