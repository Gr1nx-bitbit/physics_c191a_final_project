from circ import *
from build import *
m=35; Q=2**m
al=Alloc(m+2); xs=list(range(m)); beta=m; s=m+1
W=build_W_one(al,beta,xs,s,Q-1,0,"gidney",False)
cw=compile_circ(W,"gidney")
print("W: toffoli depth",toffoli_depth(W),"depth",total_depth(cw),"T-depth",t_depth(cw))
# forward-only tree
al=Alloc(m+2)
leaf=[("beta",1,0)]*m
fg,copies,newq=fanout(al,beta,m)
Gt,root,used=build_tree(al,xs,leaf,"gidney",False,True,beta_copies=copies)
for name,g in (("fanout",fg),("tree fwd",fg+Gt),("tree rev only",inverse(Gt)+inverse(fg))):
    c=compile_circ(g,"gidney")
    print(name,"toffoli depth",toffoli_depth(g),"depth",total_depth(c))
R=build_reflection(Alloc(m+2),xs+[beta],"gidney")
print("R0 depth",total_depth(compile_circ(R,"gidney")), "toffoli", toffoli_depth(R))
print(sorted(counts(compile_circ(Gt,'gidney')).items()))
