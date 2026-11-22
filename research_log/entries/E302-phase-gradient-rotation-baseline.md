---
id: E302
title: Phase-gradient Rz synthesis baseline (ripple and log-depth adder), built and checked
status: verified
track: A
author: baseline-builder
date: 2026-11-21
evidence: cd track_a/baselines && ../../.venv/bin/python phase_gradient.py 6
supersedes: none
---
**Claim:** Rz(theta) = write c=round(theta 2^b/2pi) into a b-bit register by CNOTs from the data qubit, add it into a phase-gradient register, uncompute the register. Per rotation (gradient state supplied) at eps=1e-10 (op-norm up to global phase, like gridsynth): b=35; ripple adder: 105 qubits, T 136, T-depth 68, depth 655; DKRS adder: 132 qubits, T 1192, T-depth 60, depth 257. gridsynth: 1 qubit, T 103, T-depth 103, depth 265.
**Method:** (1) Functional check for b=2..6 and both adders: the built gate list, run on all basis inputs (q, gradient), adds q*c to the gradient register with x and ancillas clean; with the exact eigenstate |phi_b>=2^(-b/2) sum e^(-2 pi i k/2^b)|k> this is exactly P(2 pi c/2^b) on q. (2) Rounding error up to global phase = 2 sin(|d|/4), |d|<=pi/2^b, max 2 sin(pi/2^(b+2)) (grid check b=3,6,10,20 agrees to 3 digits) -> b = 35 for 0.5e-10. (3) Error budget: eps/2 rounding + eps/2 gradient-state error, gradient factors Rz(2pi/2^k), k=4..b (b-3 rotations; k<=3 are Z,S,T) synthesised to eta=eps/(2(b-3)) each. See E303 for why this is conservative. Gradient preparation is one-time and reusable: eps=1e-10 needs 3884 T by the gridsynth fit, 4002 T with real pygridsynth on the actual angles (eps=1e-6: 1500 fit / 1514 real; 1e-3: 410 / 404); including it, a single-use rotation costs T 4020, T-depth 189.
Other eps (qubits / T / T-depth / depth): 1e-6 b=22: ripple 66/84/42/406, DKRS 80/672/48/211; 1e-20 b=69: ripple 207/272/136/1303, DKRS 267/2530/72/303; 1e-30 b=102: ripple 306/404/202/1930, DKRS 397/3806/78/325.
**Result in words:** Phase gradient with a ripple adder has ~1.3x gridsynth's T-count (4 log2(1/eps) vs 3.02) and ~3 log2(1/eps) qubits instead of 1 (105 vs 1 at 1e-10); its T-depth is below gridsynth's (68 vs 103 at 1e-10; 0.66x asymptotically, 0.33x if the T-prep of AND is hoisted). The log-depth adder reaches T-depth 60 at 1e-10 but pays 8.8x the T-count of ripple. It never beats gridsynth in T-count or qubits x T-depth (7140 ripple vs 103).
**Caveats / what would falsify it:** Gradient-prep is modelled (gridsynth fit + real counts at three eps), not built end to end. Total depth counts the worst case c = all ones for the CNOT fan-out. AND T-depth 2 convention, feed-forward latency ignored. Controlled constant addition could be cheaper than writing x then adding (e.g. a dedicated constant adder); I did not try. The comparison with Vasconcelos rows uses different error conventions (that model is phase-fixed).
