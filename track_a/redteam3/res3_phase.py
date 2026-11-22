import sys, random
from res3 import metrics
m=int(sys.argv[1]) if len(sys.argv)>1 else 19; Q=1<<m
rng=random.Random(7)
pats={"all-terms (0,Q-1,Q-1,Q-1)":(0,Q-1,Q-1,Q-1),"with M_j=Q (0,Q,Q-1,Q-1)":(0,Q,Q-1,Q-1),"random":tuple(rng.randint(0,Q) for _ in range(4))}
for name,M in pats.items():
    for fan in (1,4,8,m):
        for pool in ("phase",):
            r=metrics(m,M,fan,pool)
            print(f"m={m} {name:28s} fan={fan:2d} pool={pool}: T={r['T']} Tdepth={r['Td']} depth(FF)={r['D']} qubits={r['q']} (ids {r['qalloc']})",flush=True)
