import random
from circ import *
from build import *
for m in (2,4,8,16,32):
    Q=2**m
    thr=Q-1
    for style in ("std","gidney"):
        al=Alloc(m)
        xs=list(range(m))
        leaf=[("const",1) for b in range(m)]
        Gt,root,used=build_tree(al,xs,leaf,style,True)
        print(m,style,toffoli_depth(Gt))
m=4; al=Alloc(m); Gt,root,used=build_tree(al,list(range(m)),[("const",1)]*m,"std",True)
for g in Gt: print(g)
