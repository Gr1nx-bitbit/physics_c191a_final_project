"""Gate IR, expansion to Clifford+T, ASAP scheduler and resource counting.

High-level IR (tuples, first element is the name):
  h x z s sdg t tdg q          single-qubit
  cx c t | cz a b              two-qubit Clifford
  ccx a b t                    Toffoli (Nielsen-Chuang 7T, 15 gates, depth 11)
  and a b t                    Gidney temporary AND onto a fresh |0> target (4T, depth 11)
  andm a b t                   measurement-based uncompute of 'and' (H, measure, classically-controlled CZ;
                               target is reset to |0>); depth 3, 0 T
  andu a b t                   unitary uncompute of 'and' (reverse of the gadget; used to cross-check andm)
Expanded (Clifford+T) IR additionally has
  meas q tag                   Z-measurement of q (after the H), outcome stored under tag, qubit reset to |0>
  czif a b tag                 CZ applied iff outcome[tag] == 1
"""

# Nielsen & Chuang Toffoli (copied from track_a/toffoli_depth.py, checked there and again in tests.py)
NC = [("h", 2), ("cx", 1, 2), ("tdg", 2), ("cx", 0, 2), ("t", 2), ("cx", 1, 2), ("tdg", 2), ("cx", 0, 2),
      ("t", 1), ("t", 2), ("h", 2), ("cx", 0, 1), ("t", 0), ("tdg", 1), ("cx", 0, 1)]
# Gidney temporary AND (controls 0,1; target 2 starts in |0>)
AND = [("h", 2), ("t", 2), ("cx", 0, 2), ("cx", 1, 2), ("cx", 2, 0), ("cx", 2, 1), ("tdg", 0), ("tdg", 1),
       ("t", 2), ("cx", 2, 0), ("cx", 2, 1), ("h", 2), ("s", 2)]

_DAG = {"h": "h", "x": "x", "z": "z", "s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "cx": "cx", "cz": "cz"}


def dagger(circ):
    return [(_DAG[g[0]],) + g[1:] for g in reversed(circ)]


def _sub(tmpl, wires):
    return [(g[0],) + tuple(wires[i] for i in g[1:]) for g in tmpl]


_ctr = [0]


def expand(circ, uncompute="meas", sync=False):
    """Expand ccx/and/andm/andu to Clifford+T (+meas/czif). uncompute in {'meas','unitary'} chooses what
    'andm' becomes (so the same circuit can be simulated unitarily and costed with measurement-based uncompute)."""
    out = []
    for g in circ:
        k = g[0]
        if k == "ccx":
            out += _sub(NC, g[1:])
        elif k == "and":
            if sync:      # conservative: forbid hoisting the target preparation (H, T on the fresh qubit) ahead of the controls
                out.append(("sync",) + g[1:])
            out += _sub(AND, g[1:])
        elif k == "andu" or (k == "andm" and uncompute == "unitary"):
            out += _sub(dagger(AND), g[1:])
        elif k == "andm":
            _ctr[0] += 1
            tag = _ctr[0]
            a, b, t = g[1:]
            out += [("h", t), ("meas", t, tag), ("czif", a, b, tag)]
        else:
            out.append(g)
    return out


def qubits_of(g):
    k = g[0]
    if k in ("meas",):
        return (g[1],)
    if k == "czif":
        return (g[1], g[2])
    return g[1:]


def schedule(circ, weight=None):
    """ASAP schedule in program order. weight(g) -> duration (default 1 per gate).
    Returns (depth, free_times)."""
    free = {}
    d = 0
    for g in circ:
        qs = qubits_of(g)
        w = (0 if g[0] == "sync" else 1) if weight is None else weight(g)
        t0 = max((free.get(q, 0) for q in qs), default=0)
        t = t0 + w
        for q in qs:
            free[q] = t
        if t > d:
            d = t
    return d


def stats(circ_hl, uncompute="meas"):
    """Resource numbers of a high-level circuit after Clifford+T expansion."""
    ex = expand(circ_hl, uncompute)
    qs = set()
    for g in ex:
        qs.update(qubits_of(g))
    tc = sum(g[0] in ("t", "tdg") for g in ex)
    depth = schedule(ex)
    tdepth = schedule(ex, lambda g: 1 if g[0] in ("t", "tdg") else 0)
    cl = sum(g[0] in ("cx", "cz", "czif") for g in ex)
    # Toffoli-layer depth: ccx / and / andm count 1 layer each, everything else 0
    tofdepth = schedule(circ_hl, lambda g: 1 if g[0] in ("ccx", "and", "andm", "andu") else 0)
    ntof = sum(g[0] in ("ccx", "and") for g in circ_hl)
    ntof_unc = sum(g[0] in ("andm", "andu") for g in circ_hl)
    exs = expand(circ_hl, uncompute, sync=True)
    depth_s = schedule(exs)
    tdepth_s = schedule(exs, lambda g: 1 if g[0] in ("t", "tdg") else 0)
    return dict(qubits=len(qs), t_count=tc, t_depth=tdepth, depth=depth, t_depth_sync=tdepth_s, depth_sync=depth_s, toff_depth=tofdepth,
                n_compute_toff=ntof, n_uncompute_toff=ntof_unc, n_gates=len(ex), n_cnot=cl)
