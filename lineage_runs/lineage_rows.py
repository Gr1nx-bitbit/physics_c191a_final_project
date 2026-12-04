import sys, os, json
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,"..","track_a","redteam"))
from circ import *
from build import build_amp_one, build_amp_paper
out=[]
def run(label, m, kind, style, **kw):
    Q=1<<m
    if kind=="paper":
        circ,al=build_amp_paper(m,(Q-1,Q-1,Q-1),style,**kw)
    else:
        circ,al=build_amp_one(m,Q-1,0,style,**kw)
    comp=compile_circ(circ,style if style!="std" else "nc")
    r=dict(label=label,m=m,T=tcount(comp),Td=t_depth(comp),D=total_depth(comp),q=al.peak)
    out.append(r); print(r,flush=True)
run("paper as written, std Toffoli (NC 7T)",38,"paper","nc",persist=False,fast=False,reuse=True)
run("paper as written, AMM Toffoli (T-depth 3)",38,"paper","amm",persist=False,fast=False,reuse=True)
run("rearranged (persist+fast), std Toffoli",38,"paper","nc",persist=True,fast=True,reuse=True)
run("rearranged, Gidney AND + measurement",38,"paper","gidney",persist=True,fast=True,reuse=True)
run("same, tight weights m=35",35,"paper","gidney",persist=True,fast=True,reuse=True)
run("one comparator, m=35",35,"one","gidney",fast=True,reuse=True)
json.dump(out,open(os.path.join(HERE,"lineage_rows.json"),"w"),indent=1)
