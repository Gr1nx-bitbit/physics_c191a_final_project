"""E601: EXHAUSTIVE set of distinct data->out channels at depth d, using the R1-reduced canonical circuits (count_dp.py,
verify_r1.py: R1 provably loses no channel and was checked against the full enumeration for d<=3).
Pruned generation: the first d-1 reverse layers are enumerated plainly, the last (earliest in time) layer is
generated under the constraint 'at most one dead wire' (the data wire), so only R1 circuits are ever simulated.
usage: enum_channels.py SET DEPTH [procs]   -> writes channels_SET_dDEPTH.npy (stack of 4x4 Choi/2 matrices)
"""
import sys, math, time, itertools
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, "../track_a/redteam/lb")
import chan

DIAG = {"T", "Tdg", "S", "Sdg", "Z"}


def layer_configs(W, nxt, g1, g2):
    out = []

    def rec(i, used, cur, nx):
        if i == W:
            out.append((list(cur), nx)); return
        if i in used:
            rec(i + 1, used, cur, nx); return
        rec(i + 1, used, cur, nx)
        for g in g1:
            cur.append(("g", g, i)); rec(i + 1, used, cur, nx); cur.pop()
        for j in range(i + 1, W):
            if j in used: continue
            for kind in g2:
                for (a, b) in (((i, j), (j, i)) if kind == "CX" else ((i, j),)):
                    cur.append(("2", kind, a, b)); rec(i + 1, used | {i, j}, cur, nx); cur.pop()
        for kind in g2:
            for (a, b) in (((i, nx), (nx, i)) if kind == "CX" else ((i, nx),)):
                cur.append(("2", kind, a, b)); rec(i + 1, used | {i}, cur, nx + 1); cur.pop()

    rec(0, frozenset(), [], nxt)
    return out


def update_status(status, gates):
    """status[w] True = dead-if-final (earliest gate so far is a dead type). returns new list (extended for fresh wires)"""
    st = dict(status)
    for g in gates:
        if g[0] == "g":
            st[g[2]] = g[1] in DIAG
        else:
            _, kind, a, b = g
            if kind == "CX":
                st[a] = True; st[b] = False
            else:
                st[a] = True; st[b] = True
    return st


def last_layer_constrained(W, nxt, status, g1, g2):
    """configs of the earliest layer where at most one wire is dead at the end. yields (gates, nx, dead_wire_or_None)"""
    out = []

    def rec(i, used, cur, nx, dead, st):
        if len(dead) > 1:
            return
        if i == W:
            # fresh wires created here have their status recorded in st
            out.append((list(cur), nx, tuple(dead))); return
        if i in used:
            rec(i + 1, used, cur, nx, dead, st); return
        # idle
        d2 = dead | {i} if st.get(i, False) else dead
        rec(i + 1, used, cur, nx, d2, st)
        for g in g1:
            dd = dead | {i} if g in DIAG else dead
            cur.append(("g", g, i)); rec(i + 1, used, cur, nx, dd, st); cur.pop()
        for j in range(i + 1, W):
            if j in used: continue
            for kind in g2:
                for (a, b) in (((i, j), (j, i)) if kind == "CX" else ((i, j),)):
                    dd = set(dead)
                    # j's previous status is overwritten: remove if it was counted dead (only idle-after-dead wires are counted; j > i not yet processed)
                    dd |= ({a} if kind == "CX" else {a, b})
                    cur.append(("2", kind, a, b)); rec(i + 1, used | {i, j}, cur, nx, frozenset(dd), st); cur.pop()
        for kind in g2:
            for (a, b) in (((i, nx), (nx, i)) if kind == "CX" else ((i, nx),)):
                dd = set(dead)
                dd |= ({a} if kind == "CX" else {a, b})
                cur.append(("2", kind, a, b)); rec(i + 1, used | {i}, cur, nx + 1, frozenset(dd), st); cur.pop()

    rec(0, frozenset(), [], nxt, frozenset(), status)
    return out


def work(args):
    name, d, prefix = args           # prefix: reverse layers, distance 0 first
    g1, g2 = chan.SETS[name]
    status = {}
    wires = {0}
    for gates in prefix:
        status = update_status(status, gates)
        for g in gates:
            wires |= set(g[2:])
    W = len(wires)
    res = {}
    npairs = 0
    for gates, nx, dead in last_layer_constrained(W, W, status, g1, g2):
        Wf = nx
        layers = [gates] + list(reversed(prefix))   # time order
        ks = [next(iter(dead))] if dead else list(range(Wf + 1))
        for k in ks:
            npairs += 1
            r = chan.run(layers, Wf + 1, k)
            res.setdefault(chan.key(r), r)
    return res, npairs


def prefixes(depth, g1, g2):
    """all plain reverse-layer prefixes of length depth-1 (list of layers, distance 0 first)"""
    def rec(l, W, acc):
        if l == depth - 1:
            yield acc; return
        for gates, nx in layer_configs(W, W, g1, g2):
            yield from rec(l + 1, nx, acc + [gates])
    yield from rec(0, 1, [])


if __name__ == "__main__":
    name, d = sys.argv[1], int(sys.argv[2])
    procs = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    g1, g2 = chan.SETS[name]
    t0 = time.time()
    if d == 1:
        tasks = [(name, d, [])]
    else:
        tasks = [(name, d, p) for p in prefixes(d, g1, g2)]
    print(f"{len(tasks)} prefix tasks", flush=True)
    allres = {}
    done = 0
    total_pairs = 0
    with Pool(procs) as pool:
        for res, npairs in pool.imap_unordered(work, tasks, chunksize=8):
            total_pairs += npairs
            for k_, v in res.items():
                allres.setdefault(k_, v)
            done += 1
            if done % 2000 == 0:
                print(f"  {done}/{len(tasks)} distinct so far {len(allres)} t={time.time()-t0:.0f}s", flush=True)
    arr = np.array(list(allres.values()))
    np.save(f"channels_{name}_d{d}.npy", arr)
    print(f"{name} d={d}: R1 (circuit,data) pairs simulated {total_pairs}; distinct channels {len(allres)} (log2 {math.log2(len(allres)):.3f}) time {time.time()-t0:.0f}s")
