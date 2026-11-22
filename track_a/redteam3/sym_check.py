"""Check by brute force over ALL (Q+1)^4 vectors that E_best(t) has the claimed symmetry (rotation by pi/4, conjugation)
and that the wedge sup equals the full-circle grid sup."""
import numpy as np, math, sys
from search import *
for m in (4,5):
    Q=2**m
    ts=np.linspace(0,2*math.pi,6*Q*Q//4+1)[:-1]
    ts=np.concatenate([ts, [math.pi/8, math.pi/4, 0.0]])
    Eb=np.array([brute_best(t,m)[0] for t in ts])
    print("m",m,"full-circle grid max E*Q^2 =",Eb.max()*Q*Q," at t=",ts[Eb.argmax()], " min E*Q^2:",Eb.min()*Q*Q)
    # symmetry
    rng=np.random.default_rng(0)
    for t in rng.uniform(0,2*math.pi,5):
        e0=brute_best(t,m)[0]; e1=brute_best(t+math.pi/4,m)[0]; e2=brute_best(-t,m)[0]; e3=brute_best(t+math.pi,m)[0]
        print("   sym:",e0,e1,e2,e3)
    phi,rho,al,n = points(m, math.pi/8, math.pi/4, 40.0)
    sup,g=sup_cover(phi,rho,al,math.pi/8,math.pi/4,40.0/Q**2)
    print("   wedge exact sup E*Q^2:",sup*Q*Q, "at t≈",g[0])
