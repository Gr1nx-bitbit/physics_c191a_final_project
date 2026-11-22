import random
from circ import *
from build import *
m=35
rng=random.Random(1)
Q=2**m
thr=tuple(sorted(rng.randrange(1,Q) for _ in range(3)))
for style in ("std","gidney"):
    al=Alloc(m+1)
    xs=list(range(m))
    leaf=[("const",(thr[0]>>b)&1) for b in range(m)]
    Gt,root,used=build_tree(al,xs,leaf,style,True)
    print(style,"tree fwd toffoli depth",toffoli_depth(Gt), "gates",counts(Gt))
    R=build_reflection(Alloc(m+1),xs,style)
    print(style,"reflection toffoli depth",toffoli_depth(R))
    W=build_W_paper(Alloc(m+1),xs,m,thr,style,True,True)
    print(style,"W toffoli depth",toffoli_depth(W))
    A,_=build_amp_paper(m,thr,style,True,True)
    print(style,"Amp toffoli depth",toffoli_depth(A))
