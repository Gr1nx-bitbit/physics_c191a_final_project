---
id: E241
title: channel counts for gate sets with S, Sdg, Tdg, X, Y, Z, CZ; no violation of the counting bound
status: verified
track: B
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam/lb && ../../../.venv/bin/python table.py (exhaustive d<=2, sampled d=3,4; about 3 min)
supersedes: none
---
**Claim:** For gate sets actually used by the upper-bound circuits, the number of distinct depth-d channels never exceeds 2^bits_tight(d, g1) generalised to n2 two-qubit role types (CNOT = 2, CZ = 1). No refutation of the counting bound, but also far from tight.
**Method:** chan.py exhaustive enumeration of cone-structured layers for d=1,2; random cone sampling (sample.py / floor.collect_sampled) for d=3,4 as lower estimates (Chao1 shows d=3 saturated for HT, not for the big sets at d=4).
**Result:** (log2 of distinct channels; B_d = bound bits with data term)
| gate set | d=1 | d=2 | d=3 | d=4 (sampled lower est.) | B_1..B_4 |
|---|---|---|---|---|---|
| H,T,CX (g1=2,n2=2) | 6 (2.6) | 15 (3.9) | 48 (5.6, exhaustive too) | >=149 (7.2) | 4.4, 11.5, 27.1, 63.2 |
| H,S,Sdg,T,Tdg,CX (g1=5) | 9 (3.2) | 32 (5.0) | >=140 (7.1) | >=330 (8.4) | 4.9, 12.8, 29.7, 67.3 |
| H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ (g1=8,n2=3) | 13 (3.7) | 49 (5.6) | >=169 (7.4) | >=265 (8.0, undersampled) | 5.5, 14.6, 33.8, 76.0 |
Larger gate sets add only a few channels (most products collapse: S^2 = Z, T^2 = S, T Tdg = I, Pauli twirls).
**Caveats / what would falsify it:** d=3,4 for the larger sets are lower estimates (cannot refute or confirm a bound violation, but the gap is 20+ bits so a violation is implausible). Original lower_bound.py has no CZ term; I used n2=3 (see E242). Uniform random sampling under-explores wide cones at d=4.
