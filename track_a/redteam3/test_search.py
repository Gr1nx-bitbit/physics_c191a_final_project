import numpy as np, math, time
from search import *
for m in (3,4,5):
    Q=2**m
    phi,rho,al,n = points(m, math.pi/8, math.pi/4, 40.0)
    print("m",m,"points",len(phi))
    rng=np.random.default_rng(m)
    mx=0
    for t in list(rng.uniform(math.pi/8, math.pi/4, 12)):
        e,v = brute_best(t,m)
        # via point set
        sr = np.cos(phi)
        # E_k(t)
        ek = np.sqrt(rho + 4*al*np.sin((phi-t)/2)**2)
        k = np.argmin(ek)
        mx=max(mx,abs(ek[k]-e)/e)
    print("  max rel diff points-vs-brute at 12 random t:",mx)
    sup,g=sup_cover(phi,rho,al,math.pi/8,math.pi/4,40.0/Q**2*1.0 if False else 40.0/Q**2)
    print("  sup cover E*Q^2 =", None if sup is None else sup*Q**2, g[:1] if g else g)
