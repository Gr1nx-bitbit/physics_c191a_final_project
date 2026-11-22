"""Compile wide-gate lists (mcx / fan / par) to ordinary Toffoli-type gates + CNOTs, then to Clifford+T with the
red team's compiler (Gidney temporary AND with measurement-based uncompute, or Nielsen-Chuang / AMM Toffoli).

mcx (c0..cn-1) t, n controls, balanced AND tree (depth ceil(log2 n)) of two-input ANDs on fresh ancillas:
  mode 'c' (t fresh |0>):   inner nodes by 'and', last 'and' onto t, then the inner nodes are uncomputed ('andd')
  mode 'u' (t == AND):      inner nodes recomputed, 'andd' onto t (measurement-based: no T), inner nodes uncomputed
  mode None (t arbitrary):  tree into a fresh root r, cx r -> t, uncompute the whole tree
fan s (t0..): CNOT doubling tree (depth ceil(log2(n+1))) when the targets are |0> (compute) and its exact inverse
  when they hold copies (uncompute); decided by a zero-tracking pass.
par (s0..) t: in-place CNOT tree on the sources, cx s0 -> t, tree undone (depth 2 ceil(log2 n) + 1).
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import wg  # noqa: E402
import circ as rc  # noqa: E402  (redteam circ via wg's sys.path)


def _tree_levels(ctrls):
    """Return list of and-gates (a, b, idx) levels and the final pair; ctrls reduced pairwise."""
    return ctrls


def _prescan_pairs(circ):
    """Find pairs (i, j) of identical mcx gates (opposite modes for c/u) with no modification of their qubits in between;
    the tree of AND ancillas can then stay alive from i to j (no recompute).  Returns {i: j}, {j: i}."""
    ver = {}
    pend = {}
    op, cl = {}, {}

    def bump(q):
        ver[q] = ver.get(q, 0) + 1

    for idx, g in enumerate(circ):
        k = g[0]
        if k == "mcx":
            mode = g[3] if len(g) == 4 else None
            key = (tuple(g[1]), g[2])
            snap = tuple(ver.get(q, 0) for q in key[0]) + (ver.get(key[1], 0),)
            if key in pend:
                i, snap_i, mode_i = pend[key]
                ok = snap_i == snap and ((mode is None and mode_i is None) or {mode, mode_i} == {"c", "u"})
                if ok:
                    op[i] = idx
                    cl[idx] = i
                    del pend[key]
                    bump(g[2])
                    continue
            bump(g[2])
            pend[key] = (idx, tuple(ver.get(q, 0) for q in key[0]) + (ver.get(key[1], 0),), mode)
        elif k == "fan":
            for t in g[2]:
                bump(t)
        elif k == "par":
            bump(g[2])
        elif k in ("and", "andd", "ccx"):
            bump(g[3])
        elif k == "cx":
            bump(g[2])
        elif k in ("x", "h"):
            bump(g[1])
        # z s sdg t tdg cz: diagonal, computational-basis values unchanged
    return op, cl


def compile_wide(circ, n0, pair=True, arity=2, fan_arity=None):
    """Lower mcx/fan/par to gates of limited arity.
    arity=2 (default): two-input 'and'/'andd' (-> Clifford+T by rc.compile_circ) and cx;  fan_arity=None means CNOT doubling.
    arity>2: native multi-controlled gates with <= arity controls (mode-tagged mcx), native Fan-Out/parity with <= fan_arity
    targets (fan_arity=None -> CNOT-only fan trees).  Returns (flat list, number of qubit indices)."""
    out = []
    nxt = [n0]
    live = set()
    fa = fan_arity

    def anc():
        q = nxt[0]
        nxt[0] += 1
        return q

    def and_gate(grp, q, mode):
        """one gate computing/uncomputing q = AND(grp) in mode c/u"""
        if arity == 2:
            return ("and" if mode == "c" else "andd", grp[0], grp[1], q)
        return MCXg(grp, q, mode)

    def MCXg(grp, q, mode):
        return wg.MCX(grp, q, mode)

    def tree(ctrls, to_target):
        """Reduce ctrls by arity-ary AND levels.  to_target: stop when <= arity nodes remain (final gate writes the target);
        else reduce to a single root.  Returns (inner list of (group, node), remaining nodes)."""
        nodes = list(ctrls)
        inner = []
        lim = arity if to_target else 1
        while len(nodes) > lim:
            nn = []
            for i in range(0, len(nodes), arity):
                grp = nodes[i:i + arity]
                if len(grp) == 1:
                    nn.append(grp[0])
                    continue
                q = anc()
                inner.append((grp, q))
                nn.append(q)
            nodes = nn
        return inner, nodes

    def fan_seq(s, tg):
        copies = [s]
        seq = []
        idx = 0
        per = fa if fa else 1
        while idx < len(tg):
            for c in list(copies):
                if idx >= len(tg):
                    break
                grp = tg[idx:idx + per]
                seq.append(wg.FAN(c, grp) if fa else ("cx", c, grp[0]))
                copies.extend(grp)
                idx += len(grp)
        return seq

    opener, closer = _prescan_pairs(circ) if pair else ({}, {})
    alive = {}
    for gi, g in enumerate(circ):
        k = g[0]
        if k == "bar":
            out.append(g)
            continue
        if k == "mcx" and gi in closer:
            inner, nodes = alive.pop(closer[gi])
            mode = g[3] if len(g) == 4 else None
            t = g[2]
            unc = [and_gate(grp, q, "u") for grp, q in reversed(inner)]
            if mode in ("c", "u"):
                out += [and_gate(nodes, t, mode)] + unc
            else:
                out += [("cx", nodes[0], t)] + unc
            continue
        if k == "mcx":
            ctrls, t = list(g[1]), g[2]
            mode = g[3] if len(g) == 4 else None
            keep = gi in opener
            if mode in ("c", "u"):
                inner, nodes = tree(ctrls, True)
                comp = [and_gate(grp, q, "c") for grp, q in inner]
                unc = [and_gate(grp, q, "u") for grp, q in reversed(inner)]
                last = and_gate(nodes, t, mode)
                if keep:
                    out += comp + [last]
                    alive[gi] = (inner, nodes)
                else:
                    out += comp + [last] + unc
            else:
                inner, nodes = tree(ctrls, False)
                comp = [and_gate(grp, q, "c") for grp, q in inner]
                unc = [and_gate(grp, q, "u") for grp, q in reversed(inner)]
                if keep:
                    out += comp + [("cx", nodes[0], t)]
                    alive[gi] = (inner, nodes)
                else:
                    out += comp + [("cx", nodes[0], t)] + unc
            continue
        if k == "fan":
            s, tg = g[1], list(g[2])
            is_compute = tg[0] not in live
            seq = fan_seq(s, tg)
            out += seq if is_compute else list(reversed(seq))
            for t_ in tg:
                (live.discard if not is_compute else live.add)(t_)
            continue
        if k == "par":
            srcs, t = list(g[1]), g[2]
            lv = []
            cur = list(srcs)
            per = fa if fa else 1
            while len(cur) > per:
                nc = []
                for i in range(0, len(cur), per + 1):
                    grp = cur[i:i + per + 1]
                    if len(grp) > 1:
                        lv.append(wg.PAR(grp[1:], grp[0]))
                    nc.append(grp[0])
                cur = nc
            out += lv + [wg.PAR(cur, t)] + list(reversed(lv))
            continue
        out.append(g)
    return out, nxt[0]


def rc_qubits(g):
    return g[1:]


def cliffordT(abstract, style):
    return rc.compile_circ(abstract, style)


def cost(abstract, n_logical_peak, n_total_idx, label=""):
    """Metrics of a flat abstract (and/andd/ccx + Cliffords) circuit under Gidney and standard-Toffoli compilations."""
    res = {}
    c = rc.counts(abstract)
    res["n_and"] = c.get("and", 0) + c.get("ccx", 0)
    res["n_andd"] = c.get("andd", 0)
    res["toffoli_depth"] = rc.toffoli_depth(abstract)
    g = rc.compile_circ(abstract, "gidney")
    res["gidney"] = dict(T=rc.tcount(g), Td=rc.t_depth(g), D=rc.total_depth(g, 1), D3=rc.total_depth(g, 3),
                         D10=rc.total_depth(g, 10), D30=rc.total_depth(g, 30),
                         Td_nohoist=rc.t_depth(rc.compile_nohoist(abstract)))
    s = rc.compile_circ(abstract, "amm")
    res["amm"] = dict(T=rc.tcount(s), Td=rc.t_depth(s), D=rc.total_depth(s, 1))
    res["qubits_total_idx"] = n_total_idx
    return res, g, s


def ancilla_peak(abstract, n_logical):
    """Peak number of simultaneously live compile ancillas (index >= n_logical) in the ASAP schedule of the
    Gidney-compiled circuit: interval [start of first gate, end of last gate] per ancilla."""
    comp = rc.compile_circ(abstract, "gidney")
    free = {}
    first, last = {}, {}
    for g in rc.expand_mu(comp):
        k = g[0]
        if k == "bar":
            continue
        if k == "fcz":
            qs, wait = g[1:3], g[3:4]
        else:
            qs, wait = g[1:], ()
        t0 = max([free.get(q, 0) for q in list(qs) + list(wait)] + [0])
        t1 = t0 + 1
        for q in qs:
            free[q] = t1
            if q >= n_logical:
                first.setdefault(q, t0)
                last[q] = t1
    ev = []
    for q in first:
        ev.append((first[q], 1))
        ev.append((last[q], -1))
    ev.sort(key=lambda e: (e[0], e[1]))
    cur = peak = 0
    for _, d in ev:
        cur += d
        peak = max(peak, cur)
    return peak
