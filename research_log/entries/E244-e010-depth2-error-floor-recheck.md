---
id: E244
title: E010 (depth <= 2 cannot beat Choi error 1.0) survives for {H,T,CNOT} but is false for Clifford+T with S/Tdg/X/Y/Z/CZ
status: verified
track: B
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam/lb && ../../../.venv/bin/python floor.py (about 2 min)
supersedes: none (qualifies E010)
---
**Claim:** E010's "surprising negative" is specific to the {H,T,CNOT} gate set; E010 also used the invalid-layer superset of E240, which only makes its statement more conservative, so it still holds for H,T.
**Method:** best worst-case Choi trace-norm error min over channels of sup_theta ||rho_E - rho_Rz(theta)||_1, 720 thetas, on my valid-layer channel sets (exhaustive d<=2; sampled d=3,4, which makes d=3,4 values upper bounds on the optimum).
**Result:** {H,T,CX}: d=1: 1.0000 (6 channels), d=2: 1.0000 (15), d=3: 1.0000 (48), d=4: <= 0.7318 (sampled 141). Gate set H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ: d=1: 0.7654 (13 channels), d=2: 0.3902 (49), d=3,4 sampled: 0.3902 (no improvement found). So the claim "reality is much worse than counting" applies only to the restricted set; with the gates the upper-bound circuits actually use, a depth-2 circuit already reaches Choi error 0.39 (error in trace-norm units, up to 2).
**Caveats / what would falsify it:** Choi trace norm lower-bounds the diamond error. Sampled d=3,4 sets may miss better channels; those numbers are not exact.
