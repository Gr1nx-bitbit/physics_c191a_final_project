---
id: E243
title: packing/diamond conventions: factor 2 between operator-norm eps and diamond eps; forced depths recomputed
status: verified
track: B
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam/lb && ../../../.venv/bin/python packing.py ; ../../../.venv/bin/python models.py
supersedes: partially E008 (constants)
---
**Claim:** The headline "lower bound 4 at 1e-10 (>=5 at 1e-20, >=6 at 1e-100), gap about 120x" survives the diamond/operator-norm factor 2 at 1e-10 and 1e-100 but not at 1e-20 for gate sets with g1 >= 5; the factor-2 fix slightly weakens the bound.
**Method:** (i) brute-force diamond distance of Rz(a) vs Rz(b) over 4000 random pure inputs with a reference qubit + maximally entangled input, against 2|sin((a-b)/2)|: agrees to 5 digits at 7 values of a-b including pi (2.0). (ii) 3000 random unitaries C with ||C(|0>x I)+|0>x U||=eps (log-uniform eps in 1e-4..0.3): max of ||rho_out - rho_ideal||_1/eps on the maximally-entangled input = 1.50 <= 2 (consistent with the proof: diamond <= 2 eps in the unnormalised trace-norm convention). lower_bound.py uses eps as the unnormalised-diamond error, and crossover.py feeds it the operator-norm eps; the correct N is pi/arcsin(2 eps), i.e. one bit less. (iii) forced depths with 2 eps, g1 in {2,4,5,6,8}, CX and CX+CZ.
**Result:** forced minimum depth, code eps -> corrected (2 eps), identical for g1=2,4,5,6,8 (CX only and CX+CZ) at all eps below except where noted: 1e-3: 3->2 (g1=2 only), 1e-6: 3->3, 1e-10: 4->4, 1e-15: 4->4, 1e-30: 5->5, 1e-100: 6->6, 1e-300: 8->8. At 1e-20: 5->5 for g1=2,4 but 5->4 for g1=5 and 4->4 for g1>=6 (and the code's own 4 for g1=6 contradicts the REPORT line ">=5 at 1e-20", which is for {H,T} only). Toffoli-level / feed-forward models (E242): 3 at 1e-10, 3 at 1e-20, 4 at 1e-100. So the 1e-10 number 4 is robust to the gate set, but the stated gap 500/4 = 125x compares a total-depth upper bound over {H,S,T,CNOT,...} with a lower bound that (a) E240 shows is much weaker than the true minimum and (b) is derived for 2-qubit unitary gates only. crossover.py plots the {H,T} bound (g1=2) against circuits that use S, Sdg, Tdg: the bound for g1=5 is the right comparison and is weaker or equal.
**Caveats / what would falsify it:** (ii) is a lower estimate of the diamond norm (max-entangled input), not an SDP; the analytic <= 2 eps is a short proof, the test only checks no counterexample appears. The depth numbers are the bound's, not the truth (E240).
