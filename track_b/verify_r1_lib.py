"""shared canonical-circuit generator (same as verify_r1.py), importable"""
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

def circuits(depth, g1, g2):
    def rec(l, W, layers_rev):
        if l == depth:
            yield layers_rev, W; return
        for gates, nx in layer_configs(W, W, g1, g2):
            yield from rec(l + 1, nx, layers_rev + [gates])
    yield from rec(0, 1, [])
