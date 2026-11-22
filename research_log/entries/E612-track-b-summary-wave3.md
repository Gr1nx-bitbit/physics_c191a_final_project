---
id: E612
title: track B wave-3 summary (E608-E611): feed-forward model, extra reductions, joint lattice, gaps; what is still open
status: modelled
track: B
author: track-b-researcher
date: 2026-11-21
evidence: see E608-E611 (code track_b/feedforward_model.py, count_dp2.py, verify_dp2.py, verify_dp3.py, count4_rules.py, forced_new.py, joint_lattice.py, joint_exact_circle.py, joint_forced.py; logs track_b/out/count4_rules.log)
supersedes: none
---
**(a) E608 (modelled):** with measurement and feed-forward, the cone/sde/counting bounds hold in the dependency-DAG model where each operation has fan-in <= r (classical inputs count), classical fan-out free: forced depth at 1e-10 is 5 (r=2), 4 (r=3), 3 (r=4..8); 1e-100: 9, 6, 5, 5, 4. Fails for free unbounded-fan-in classical processing: a teleportation chain has constant quantum depth 5 and unbounded cone (simulated exactly n<=4). Open: bounding adaptive rounds in that model.
**(b) E609 (verified):** new rules HH, CXCX, H-then-CX-target, ASAP layering; explicit d=4 count 261,717 = 2^18.0 (R1: 2^21.2) still yields all 235 channels; HH DP: d=5 2^39.77. Forced depth rises from 3 to 4 at 1e-3 and from 4 to 5 at 1e-6 (below 1.9e-3 / 6.0e-6), unchanged at 1e-10 (needs a factor 59.5 at d=5, extrapolated reduction ~20-40x). Exhaustive d=5 and MITM: not done (inconclusive).
**(c) E610 (modelled, numerics h<=6):** joint (cos, sin) bound D >= ~2.3-2.6/4^(h+1) vs ~1/4^(h+1) for one entry: constant only, no exponent doubling; exact circle points over Z[sqrt2]/2^(h+1) are only the 8 T-grid points (h<=7). Depths unchanged at 1e-10.
**(d) E611 (modelled):** gaps at 1e-10: four-type circuit 266 vs 4 (fan-in 3) = 66x (53x vs 5), single comparator 285/4 = 71x, unitary paper circuit 154-159x, native-arity circuits 33-39x, wide-gate 64/2 = 32x.
**Next:** (1) exact d=5 channel count by prefix-state dedupe (the all-rules count is ~1e10-1e11 pairs; needs C++/numba or a stabiliser-like canonical form for the 2-layer prefix); (2) DP for the all-five rule set (class-tracking DP sketched in E609, 5 wire classes plus pair constraints) to get exact d=5 reduced count without enumeration; (3) bound adaptive rounds in the free-classical-processing model; (4) rigorous annulus lattice-point count for E610; (5) extend E609 reductions to the S/Sdg/Tdg and full sets.
