import sys
sys.path.insert(0,'..')
from circ import *
from build import *
import wide_gates
for m in (35,100,335):
    al=Alloc(m)
    Gt,root,used=build_tree(al,list(range(m)),[("const",1)]*m,"gidney",False)
    c=compile_circ(Gt+[("cx",root,m)]+inverse(Gt),"gidney")
    print(f"m={m}: pipelined binary clean comparator (Gidney): T-depth {t_depth(c)}; E011 binary formula {wide_gates.binary(m)}; wide k=1..3 compiled T-depth {[wide_gates.wide(m,k)['t_depth'] for k in (1,2,3)]}")
