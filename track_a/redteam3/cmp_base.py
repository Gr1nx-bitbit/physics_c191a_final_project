import sys
sys.path.insert(0,"../redteam")
from circ import *
from build import build_amp_one, build_amp_paper
for m,kind in ((35,"one"),(38,"paper"),(19,"one"),(19,"paper")):
    Q=1<<m
    for reuse in (True,False):
        circ,al = build_amp_one(m,Q-1,0,"gidney",True,reuse) if kind=="one" else build_amp_paper(m,(Q-1,Q-1,Q-1),"gidney",True,True,reuse)
        comp=compile_circ(circ,"gidney")
        print(f"m={m} {kind:5s} reuse={reuse!s:5s}: T={tcount(comp)} Tdepth={t_depth(comp)} depth(FF)={total_depth(comp)} qubits peak={al.peak} ids={al.n}",flush=True)
