import random
from circ import *
from build import *
m=38
rng=random.Random(1); Q=2**m
thr=tuple(sorted(rng.randrange(1,Q) for _ in range(3)))
for persist in (False,True):
    al=Alloc(m+1); xs=list(range(m))
    W=build_W_paper(al,xs,m,thr,"std",persist,False)
    print("persist",persist,"W toffoli depth",toffoli_depth(W), "count", counts(W).get("ccx",0)+counts(W).get("and",0), "bars", counts(W).get("bar",0))
    print("  expected sweeps*levels: ", 12*6*2 if not persist else 2*6*2)
