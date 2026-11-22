import random, sys
from verify_res3 import run
rng = random.Random(5); m = 4; Q = 16; w = 0
cases = [(Q, 0, Q, 0), (0, Q, Q - 1, Q - 1), (5, 5, 5, 5)] + [tuple(rng.randint(0, Q) for _ in range(4)) for _ in range(3)]
for M in cases:
    for fan in (1, 4):
        for pool in ("fifo", "phase"):
            e, nw = run(m, M, fan, pool, rng.randint(0, 10**6)); w = max(w, e)
print(f"m=4: {len(cases)} threshold sets x fan{{1,4}} x pool{{fifo,phase}}: max |sim - ideal| = {w:.2e}")
