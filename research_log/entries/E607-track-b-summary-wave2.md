---
id: E607
title: track B summary (E600-E606): what changed in the lower-bound story, what is still open
status: modelled
track: B
author: track-b-researcher
date: 2026-11-21
evidence: see E600-E606 (all code in track_b/, logs in track_b/out/)
supersedes: none
---
**Headline numbers.**
- Exact distinct channels over {H,T,CX}: 6, 15, 48, **235** (d=1..4) [E601]; {H,S,Sdg,T,Tdg,CX}: 9, 32, 144, **793**; 8 1q gates + CX,CZ: 13, 49, **189** (d<=3). Counting circuits exactly (E600): 2^2.8, 2^5.9, 2^11.2, 2^21.2 (HT, d=1..4) vs old formula 2^4.4, 2^11.5, 2^27.1, 2^63.2; truth 2^7.9 at d=4.
- Forced depth at eps_op = 1e-10: **5** (was 4), by exact circuit counting with the |0>-input reduction (E600) and, independently, by the sde bound (E603). At 1e-100: 9 (sde) vs 8 (counting) vs 6 before; 1e-300: 10. Toffoli-level (arity 3) sde: 4 at 1e-10, 6 at 1e-100 (E242 had 3, 4). The gaps to the upper bounds at 1e-10 become 457/5 = about 90x (measurement-based, not comparable to the bound's model) and 768-797/5 = about 150-160x (unitary, standard Toffoli; E208 had 190-200x against 4); the model mismatches of E208/E242 remain.
- Exact worst-angle diamond error floor (SDP) f_d: with S and T, 0.7654 (d=1), then **0.3902 = 2 sin(pi/16) for d=2,3,4** (nothing beats rounding to multiples of pi/4); {H,T,CX} 1.0, 1.0, 1.0, 0.732 (d=1..4). Counting-implied floors are 2-55x lower than these (E602). Ancilla-free optimum stays at 0.390 until length 9 and first improves at length 10 (0.338) (E602).
- New technique: sde / Z[sqrt2]/2^(h+1) lattice bound with h <= r^(d-1) Hadamards in a cone; gives an arity-depth trade-off r^(d-1) >= (1/2)log2(1/2eps) (E603).
- Loopholes: classical randomness breaks finiteness but costs only ~1 layer (E604; mixtures give quadratic error gains, 0.390 -> 0.076 at d=2); a fixed catalyst on b qubits costs ~2 layers at b ~ 100 (E605); worst-angle is not a loophole (>= 99.93% of angles at 1e-10 need depth >= 5, E605).
**Dead ends:** annealing found nothing; random sampling underestimates channel counts by 26% at d=4 despite Good-Turing coverage 1.0 (E606); exact d=5 enumeration needs ~1.7e12 R1 circuits (E600), infeasible with this method; 2-wire BFS at d=6 unfinished.
**Corrections to earlier claims:** E241's d=3,4 counts for HSTdg/full were undercounts (true 144 / 793 / 189); E241's "Chao1 shows saturation" is unreliable (E606); REPORT's forced-depth entries 4 / 6 / "gap about 120x-190x" should read 5 / 8-9 / about 150-160x like-for-like with these constants (the model caveats of E242 still hold). E010/E244 are confirmed by exact diamond values.
**Next:** (a) exhaustive d=5 over {H,T,CX} via meet-in-the-middle on the earliest two layers (needs a dedup of the reduced states sigma, which I estimated at 1e7-1e8 candidates); (b) HH / CX CX / T^8 cancellation reductions in the DP to shrink counts further; (c) a rigorous joint (cos, sin) lattice-point bound to double the sde exponent; (d) a lower bound model with measurement and bounded fan-out of classical bits (the part of E242 pt. 3 that is unresolved); (e) finish 2-wire d=6 and 3-wire d=5 BFS.
