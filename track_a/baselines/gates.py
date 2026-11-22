"""Gate-list tools shared by the baseline builders.

A circuit is a list of tuples over qubit indices:
  ("X",q) ("CX",c,t) ("CCX",c1,c2,t)         reversible gates (CCX = ordinary Toffoli)
  ("AND",c1,c2,t)   Gidney temporary logical AND: target known |0>, 4 T gates
  ("ANDd",c1,c2,t)  its measurement-based uncompute: target holds c1&c2, 0 T gates, needs a
                    classically controlled CZ(c1,c2) on the measurement outcome.
classical_sim() runs a circuit on ALL basis inputs at once (every gate above acts on basis states as
target ^= c1&c2), and classify() rewrites CCX gates into AND / ANDd whenever the exhaustive run shows the
rewrite is legal (target is identically 0 before the gate -> AND; target identically equals c1&c2 before
the gate -> ANDd).  Those two conditions hold on every basis input, hence on every superposition.

cost() gives T-count and scheduled (ASAP) depth / T-depth with the gate costs of resource_model.py:
  CCX   : 7 T, depth 11, T-depth 3 (std7)  [Nielsen-Chuang circuit, toffoli_depth.py]
  AND   : 4 T, depth 11, T-depth 2         [Gidney AND gadget, toffoli_depth.py; the 2 counts the
                                            data-independent T|+> preparation as a layer, as the model does]
  ANDd  : 0 T, depth 3,  T-depth 0         [H, X-measure, classically controlled CZ; feed-forward latency ignored]
  X, CX, CZ, H, S : depth 1, no T
"""
import numpy as np

COST = {  # name: (T, depth, tdepth)
    "X": (0, 1, 0), "CX": (0, 1, 0), "CZ": (0, 1, 0), "H": (0, 1, 0), "S": (0, 1, 0),
    "CCX": (7, 11, 3), "AND": (4, 11, 2), "ANDd": (0, 3, 0),
}
COST_T1 = dict(COST, CCX=(7, 11, 1), AND=(4, 11, 1))   # T-depth-1 variants (extra ancillas / hoisted T prep)


def all_inputs(nq, input_qubits):
    """Value array shape (nq, 2^k): basis inputs on input_qubits (all combos), other qubits 0."""
    k = len(input_qubits)
    if k > 18:   # too many for exhaustive: random sample (structured extremes included) -- evidence, not proof
        N = 1 << 16
        rng = np.random.default_rng(12345)
        v = np.zeros((nq, N), dtype=np.uint8)
        for q in input_qubits:
            v[q] = rng.integers(0, 2, N)
        for q in input_qubits:
            v[q][0] = 0; v[q][1] = 1
        return v
    N = 1 << k
    v = np.zeros((nq, N), dtype=np.uint8)
    idx = np.arange(N)
    for j, q in enumerate(input_qubits):
        v[q] = (idx >> j) & 1
    return v


def classical_sim(circ, v, record=None):
    """Apply circ to value array v (in place). If record is a list, append per-gate (before-target, c1&c2)."""
    for g in circ:
        k = g[0]
        if k == "X":
            v[g[1]] ^= 1
        elif k == "CX":
            v[g[2]] ^= v[g[1]]
        elif k in ("CCX", "AND", "ANDd"):
            c = v[g[1]] & v[g[2]]
            if record is not None:
                record.append((v[g[3]].copy(), c.copy()))
            v[g[3]] ^= c
        elif k in ("CZ", "H", "S"):
            raise ValueError("non-classical gate in classical_sim")
        else:
            raise ValueError(k)
    return v


def classify(circ, nq, input_qubits):
    """Rewrite CCX -> AND / ANDd where legal. Returns (new_circ, stats)."""
    v = all_inputs(nq, input_qubits)
    rec = []
    classical_sim(circ, v.copy(), rec)
    out, stats = [], dict(CCX=0, AND=0, ANDd=0, idle=0)
    ri = 0
    for g in circ:
        if g[0] != "CCX":
            out.append(g)
            if g[0] in ("AND", "ANDd"):
                ri += 1
            continue
        before, c = rec[ri]; ri += 1
        if not before.any() and not c.any():
            stats["idle"] += 1          # gate acts as identity on every basis input (boundary effect)
            out.append(g)
        elif not before.any():
            out.append(("AND",) + g[1:]); stats["AND"] += 1
        elif np.array_equal(before, c):
            out.append(("ANDd",) + g[1:]); stats["ANDd"] += 1
        else:
            out.append(g); stats["CCX"] += 1
    return out, stats


def schedule(circ, nq, which, table=COST):
    """ASAP schedule; which = 1 (depth) or 2 (T-depth). Returns max finish time."""
    free = [0] * nq
    for g in circ:
        qs = g[1:]
        dur = table[g[0]][which]
        t = max(free[q] for q in qs) + dur
        for q in qs:
            free[q] = t
    return max(free) if free else 0


def cost(circ, nq, table=COST):
    t = sum(table[g[0]][0] for g in circ)
    return dict(t_count=t, depth=schedule(circ, nq, 1, table), t_depth=schedule(circ, nq, 2, table),
                toffolis=sum(g[0] in ("CCX", "AND", "ANDd") for g in circ),
                n_ccx=sum(g[0] == "CCX" for g in circ), n_and=sum(g[0] == "AND" for g in circ),
                n_andd=sum(g[0] == "ANDd" for g in circ), n_cx=sum(g[0] == "CX" for g in circ))


# ---------------------------------------------------------------- quantum simulation (small n)
I2 = np.eye(2)
H_ = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
S_ = np.diag([1, 1j])
T_ = np.diag([1, np.exp(1j * np.pi / 4)])
Td_ = T_.conj()
X_ = np.array([[0, 1], [1, 0]])
Z_ = np.diag([1, -1])


def q_apply1(psi, n, M, q):
    psi = psi.reshape([2] * n)
    psi = np.moveaxis(np.tensordot(M, psi, axes=([1], [q])), 0, q)
    return psi.reshape(-1)


def q_apply_cx(psi, n, c, t):
    psi = psi.reshape([2] * n).copy()
    idx = [slice(None)] * n; idx[c] = 1
    sub = psi[tuple(idx)]
    ax = t if t < c else t - 1
    psi[tuple(idx)] = np.flip(sub, axis=ax)
    return psi.reshape(-1)


def q_apply_cz(psi, n, a, b):
    psi = psi.reshape([2] * n).copy()
    idx = [slice(None)] * n; idx[a] = 1; idx[b] = 1
    psi[tuple(idx)] *= -1
    return psi.reshape(-1)


# Gidney AND gadget (compute side), controls c0,c1, target t starts |0>  (same gate list as toffoli_depth.py)
def and_gadget(c0, c1, t):
    return [("H", t), ("T", t), ("CX", c0, t), ("CX", c1, t), ("CX", t, c0), ("CX", t, c1),
            ("Td", c0), ("Td", c1), ("T", t), ("CX", t, c0), ("CX", t, c1), ("H", t), ("S", t)]


def q_run(psi, n, gates):
    mats = {"H": H_, "S": S_, "T": T_, "Td": Td_, "X": X_, "Z": Z_}
    for g in gates:
        if g[0] == "CX":
            psi = q_apply_cx(psi, n, g[1], g[2])
        elif g[0] == "CZ":
            psi = q_apply_cz(psi, n, g[1], g[2])
        else:
            psi = q_apply1(psi, n, mats[g[0]], g[1])
    return psi


def q_measure_x(psi, n, q, outcome):
    """Project qubit q onto X-basis outcome (0:+, 1:-), leave q in |0>. Returns (unnormalised psi)."""
    psi = q_apply1(psi, n, H_, q)
    psi = psi.reshape([2] * n).copy()
    idx = [slice(None)] * n; idx[q] = 1 - outcome
    psi[tuple(idx)] = 0
    psi = psi.reshape(-1)
    if outcome == 1:
        psi = q_apply1(psi, n, X_, q)
    return psi
