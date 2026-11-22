import math, numpy as np
from search import brute_best
from gatesim import FourType
for m, ts in ((4,[0.7726117817438054,0.0,math.pi/4,math.pi/2,math.pi,1e-3,math.pi-1e-3, 3*math.pi/4]),(5,[0.5582208521772596,0.0,math.pi/8,math.pi/2,math.pi])):
    Q=2**m
    for t in ts:
        e,n=brute_best(t,m)
        M=tuple(Q//2-nj for nj in n)
        F=FourType(m,M)
        e1,e2=F.error([2*t])
        print(f"m={m} t={t:.6f} theta={2*t:.6f} n={n} M={M}  brute E*4^m={e*Q*Q:.5f}  gate-level E*4^m={e1[0]*Q*Q:.5f}  (other sign conv {e2[0]*Q*Q:.3f})")
