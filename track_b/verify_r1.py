"""E600 check: enumerate canonical cone circuits explicitly, (a) count them (plain and with rule R1) and compare with the DP
in count_dp.py, (b) simulate every circuit (dense, red-team chan.run) and verify that the set of distinct channels from the
R1-circuits equals the set from all circuits (so R1 loses no channel).  usage: verify_r1.py SET DEPTH"""
import sys, math
sys.path.insert(0, "../track_a/redteam/lb")
import chan
import count_dp

name, d = sys.argv[1], int(sys.argv[2])
g1, g2 = chan.SETS[name]
DIAG = {"T", "Tdg", "S", "Sdg", "Z"}


def layer_configs(W, nxt):
    """all layer configs on cone wires 0..W-1 with canonical fresh labels starting at nxt. yields (gates, new_nxt)"""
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
        for kind in g2:   # fresh partner
            for (a, b) in (((i, nx), (nx, i)) if kind == "CX" else ((i, nx),)):
                cur.append(("2", kind, a, b)); rec(i + 1, used | {i}, cur, nx + 1); cur.pop()

    rec(0, frozenset(), [], nxt)
    return out


def circuits(depth):
    def rec(l, W, layers_rev):
        if l == depth:
            yield layers_rev, W; return
        for gates, nx in layer_configs(W, W):
            # W cone wires so far = labels 0..W-1, fresh labels start at W
            yield from rec(l + 1, nx, layers_rev + [gates])
    yield from rec(0, 1, [])


def r1_ok(layers_time, k, nwires):
    first = {}
    for layer in layers_time:
        for g in layer:
            if g[0] == "g":
                first.setdefault(g[2], ("g", g[1]))
            else:
                _, kind, a, b = g
                if kind == "CX":
                    first.setdefault(a, ("c",)); first.setdefault(b, ("t",))
                else:
                    first.setdefault(a, ("c",)); first.setdefault(b, ("c",))
    for w, f in first.items():
        if w == k: continue
        if f[0] == "c" or (f[0] == "g" and f[1] in DIAG):
            return False
    return True


all_ch, r1_ch = set(), set()
n_plain = n_r1 = 0
for layers_rev, W in circuits(d):
    layers = layers_rev[::-1]
    for k in range(W + 1):               # k == W : data wire not in cone
        n_plain += 1
        ok = r1_ok(layers, k, W)
        key = chan.key(chan.run(layers, W + 1, k))
        all_ch.add(key)
        if ok:
            n_r1 += 1; r1_ch.add(key)
gd = sum(1 for g in g1 if g in DIAG); gn = len(g1) - gd
ncx = 1 if "CX" in g2 else 0; ncz = 1 if "CZ" in g2 else 0
print(f"{name} d={d}: circuits plain {n_plain} (DP {count_dp.count_reduced(d, gd, gn, ncx, ncz, False)}), "
      f"R1 {n_r1} (DP {count_dp.count_reduced(d, gd, gn, ncx, ncz, True)}); distinct channels all {len(all_ch)}, from R1 circuits {len(r1_ch)}, "
      f"R1 loses none: {r1_ch == all_ch}")
