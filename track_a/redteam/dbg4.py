import random
from circ import *
from build import *
import build
m=35
rng=random.Random(1); Q=2**m
thr=tuple(sorted(rng.randrange(1,Q) for _ in range(3)))
for reuse in (True,False):
    circ,al=build_amp_paper(m,thr,"gidney",True,True,reuse=reuse)
    comp=compile_circ(circ,"gidney")
    print("reuse",reuse,"peak",al.peak,"alloc",al.n,"T-depth",t_depth(comp),"depth",total_depth(comp),"T",tcount(comp))
    # pieces
    al2=Alloc(m+1); al2.reuse=reuse
    W=build_W_paper(al2,list(range(m)),m,thr,"gidney",True,True)
    cw=compile_circ(W,"gidney")
    print("   one W: T-depth",t_depth(cw),"depth",total_depth(cw),"toffoli depth",toffoli_depth(W))
    al3=Alloc(m+1); al3.reuse=reuse
    R=build_reflection(al3,list(range(m)),"gidney")
    cr=compile_circ(R,"gidney")
    print("   one R0: T-depth",t_depth(cr),"depth",total_depth(cr),"toffoli depth",toffoli_depth(R))
