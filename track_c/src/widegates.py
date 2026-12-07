"""Part B: the same R_z synthesis, but with native k-controlled gates.

Gate set: Clifford single-qubit gates + CX + MCX with at most k controls
(e.g. neutral-atom C^kZ, which equals MCX up to Hadamards on the target),
optionally + native Fan-Out ("FO": one control, many targets).
Every native gate counts as one layer of depth.

The comparator tree branches k ways (Lemma 4 style merge, one level of the
paper's construction per tree level), and the reflection's AND-tree uses
k-controlled gates. Uses the "lazy" structure (trees uncomputed once at the
end of the block encoding), which was the best variant in section 1.
"""
import math, cmath, json
from synth import Circuit, Workspace, inverse, dyadic_weights, simulate, depth
from verify import circuit_error
from synth import amplified_error
from analyze import m_needed_paper


def copies(src, n, ws, native_fo):
    """Return [src] + n fresh copies of src, and the gates making them."""
    cs = [ws.alloc() for _ in range(n)]
    if n == 0:
        return [src], []
    if native_fo:
        return [src] + cs, [("FO", [src] + cs)]
    have, rest, g = [src], list(cs), []
    while rest:                                   # doubling CNOT tree
        new = []
        for h in have:
            if rest:
                c = rest.pop(0)
                g.append(("CX", [h, c]))
                new.append(c)
        have += new
    return [src] + cs, g


def comparator_k(ws, x, M, k, native_fo):
    """Compute [int(x) < M] with a k-ary tree. Returns (gates, root, const).
    Garbage is left in place (caller uncomputes with inverse())."""
    m = len(x)
    if M <= 0:
        return [], None, 0
    if M >= 2**m:
        return [], None, 1
    b = max(2, min(k, m))
    levels = max(1, math.ceil(math.log(m, b) - 1e-12))
    mp = b**levels
    g, nodes = [], []
    for j in range(mp):
        E, L = ws.alloc(), ws.alloc()
        Mj = (M >> j) & 1
        if j < m:
            if Mj == 0:
                g += [("CX", [x[j], E]), ("X", [E])]
            else:
                g += [("CX", [x[j], E]), ("CX", [x[j], L]), ("X", [L])]
        else:
            g.append(("X", [E]))
        nodes.append((E, L))
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes), b):
            kids = nodes[i:i + b]                 # index s: 0 = least significant
            Ecop = []
            for t, (E_t, _) in enumerate(kids):  # E_t used by parent + t clauses
                cl, cg = copies(E_t, t, ws, native_fo)
                Ecop.append(cl)
                g += cg
            Ep, Lp = ws.alloc(), ws.alloc()
            g.append(("MCX", [Ecop[t][-1] for t in range(b)] + [Ep]))
            # clause C_s = L_s AND E_{s+1} AND ... AND E_{b-1}  (exclusive, so OR = XOR)
            clause = []
            for s in range(b - 1):
                C = ws.alloc()
                ctrls = [kids[s][1]] + [Ecop[t][s] for t in range(s + 1, b)]
                g.append(("MCX", ctrls + [C]))
                clause.append(C)
            clause.append(kids[b - 1][1])         # C_{b-1} = L_{b-1}
            # L_parent = OR(clauses) via De Morgan with one b-controlled gate
            g += [("X", [c]) for c in clause]
            g += [("MCX", clause + [Lp]), ("X", [Lp])]
            g += [("X", [c]) for c in clause]
            nxt.append((Ep, Lp))
        nodes = nxt
    return g, nodes[0][1], None


def build_R0_k(C, addr, k):
    Xs = [("X", [a]) for a in addr]
    nodes, tree = list(addr), []
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes), k):
            grp = nodes[i:i + k]
            if len(grp) == 1:
                nxt.append(grp[0])
                continue
            a = C.new()[0]
            tree.append(("MCX", grp + [a]))
            nxt.append(a)
        nodes = nxt
    return Xs + tree + [("Z", [nodes[0]])] + inverse(tree) + Xs


def build_rz_k(theta, m, k, native_fo=False, optimize=False):
    C = Circuit()
    addr = C.new(m)
    s = C.new()[0]
    ns = dyadic_weights(theta, m, optimize)
    M = [ns[0], ns[0] + ns[1], ns[0] + ns[1] + ns[2]]
    Lg, t = [], []
    for j in range(3):
        ws = Workspace(C)
        comp, root, const = comparator_k(ws, addr, M[j], k, native_fo)
        if root is None:
            q = C.new()[0]
            if const:
                Lg.append(("X", [q]))
            t.append(q)
        else:
            Lg += comp
            t.append(root)
    e = C.new(4)
    Lg += [("CX", [t[0], e[0]]), ("CX", [t[1], e[1]]), ("CX", [t[0], e[1]]),
           ("CX", [t[2], e[2]]), ("CX", [t[1], e[2]]),
           ("X", [e[3]]), ("CX", [t[2], e[3]])]
    sel = [("Z", [e[1]]), ("Sdg", [e[2]]), ("CZ", [e[2], s]),
           ("S", [e[3]]), ("CZ", [e[3], s])]
    Hs = [("H", [a]) for a in addr]
    W = Hs + Lg + sel + inverse(Lg) + Hs
    R0 = build_R0_k(C, addr, k)
    return W + R0 + inverse(W) + R0 + W, C.n, addr, s, ns


def check():
    n = 0
    for m in range(2, 7):
        for k in (2, 3, 4, 8):
            for fo in (False, True):
                for th in (math.pi / 3, 2.5, 5.0):
                    g, nq, addr, s, ns = build_rz_k(th, m, k, fo)
                    z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
                    err = circuit_error(g, s, th)
                    assert abs(err - amplified_error(z, th / 2)) < 1e-9, (m, k, fo, th)
                    n += 1
    print(f"{n} wide-gate circuits simulated (m=2..6, k=2,3,4,8, with/without Fan-Out): all correct")


def main():
    check()
    ks = [2, 3, 4, 6, 8, 16, "m"]
    eps_list = [1e-3, 1e-6, 1e-10, 1e-15, 1e-30]
    thetas = [1.0, 2.5, 4.0, 5.5]
    out = {}
    print("\nTotal depth of one R_z (every native gate = 1 layer); worst over angles")
    print("k    FO   " + "  ".join(f"{e:>7.0e}" for e in eps_list) + "   max qubits")
    for k in ks:
        for fo in (False, True):
            row, qmax = [], 0
            for eps in eps_list:
                m = m_needed_paper(eps)
                kk = m if k == "m" else k
                d = 0
                for th in thetas:
                    g, nq, *_ = build_rz_k(th, m, kk, fo)
                    d = max(d, depth(g))
                    qmax = max(qmax, nq)
                row.append(d)
            out[f"k={k},fo={fo}"] = {"depth": row, "qubits": qmax}
            print(f"{str(k):4s} {'yes' if fo else 'no ':4s} " +
                  "  ".join(f"{d:7d}" for d in row) + f"   {qmax}")
    lb = {str(k): round(1 / math.log2(k + 1), 3) for k in ks if k != "m"}
    print("\nlower-bound leading constant 1/log2(r), r = k+1:", lb)
    json.dump({"eps": eps_list, "results": out, "lb_constant": lb},
              open("results_wide.json", "w"), indent=1)
    print("wrote results_wide.json")


if __name__ == "__main__":
    main()
