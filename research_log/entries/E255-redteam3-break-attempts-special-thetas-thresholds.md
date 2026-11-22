---
id: E255
title: Break attempts (special angles, M_j = 0 or Q, equal thresholds, m up to 22): nothing breaks; optimal vectors avoid the box boundary for m >= 10, worst-case T-count needs no extra leaf
status: verified
track: A
author: red-team-verifier (wave 3, second instance)
date: 2026-11-21
evidence: cd track_a/redteam3 && ../../.venv/bin/python special_thetas.py   (special_thetas_out.txt); gate-level part: verify_res3.py (E254)
supersedes: none
---
**Claim tested (target 4):** E502's bound E*4^m <= ~9 and its gate-level correctness hold at special thresholds and angles and for large m.
**Method:** exact candidate set (points_narrow, every weight vector with E <= 14/Q^2), optimum per theta, using the invariance t -> t + pi/4, t -> -t (E251) so theta = multiples of pi/4 are t = 0 ~ pi/4 and t = pi/8 (wedge endpoints); offsets d = 0, -1e-11 ... -1e-3 (scaled 1/Q^2, 1/Q) around both. Also the share of optimal vectors with M_j in {0, Q} (n_j = +-Q/2) or two equal thresholds over 60 random theta per m = 6..19, and 25 random thetas at m = 20, 21, 22.
**Result:** (i) Special angles m = 6, 9, 12, 15, 18, 19: E*4^m between 0.18 and 4.31 (e.g. m=19: t = pi/4: 1.65, pi/8: 0.18; offsets 1.0-2.5; m=18: 2.55-3.79). The angles that are exact Clifford+T (theta = multiples of pi/4) are NOT exactly synthesised (error ~1-3/4^m, not 0) and not worse than generic. The worst angles of E251 are generic, not special. (ii) Boundary thresholds: M_j = 0 appears in the optimum for 15/60 (m=6), 8/60 (7), 3/60 (8), 1/60 (9), 1/60 (11) random thetas and never for m = 10, 12..19; M_j = Q in 1/60 (m=8) and never otherwise; equal thresholds in 8/60 (m=6) falling to 0/60 for m >= 13 (1/60 at m = 12). So for m = 19 the generic circuit never needs the M_j = Q extra leaf (T 806 not 818), and when M_j in {0,Q} or thresholds are equal the circuit is cheaper (T 362-566 for the patterns (0,0,0,0), (Q,0,Q,0), equal; E252 res3_run.py). (iii) Gate-level correctness at thresholds 0, Q, equal and mixed: E254 (m <= 4). (iv) m = 20, 21, 22 (25 random t): means 2.7, 2.2, 2.4, max 5.2, 4.8, 4.9 (double precision; at m = 22 the phase noise is ~1e-3 relative, so only the order of magnitude is meaningful, but there is no growth). (v) Sup exact only to m = 18, window lower bound at m = 19 (8.68, E253).
**Verdict:** nothing broke. No special angle or threshold pattern gives a worse error or a larger circuit than the generic worst case. I did not find a counterexample, but I also did not attempt a proof for all m; the prover's three-gap bound (<= 19.74, m <= 128) remains un-audited.
**Caveats:** for m >= 20 the numerics are lower-quality (double precision, no sup). Only the first-quadrant wedge was swept (symmetry verified numerically in E251, not re-proved). The cost of an M_j = Q top leaf (+12 T) matters only for m <= 9.
