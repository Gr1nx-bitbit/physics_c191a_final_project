---
id: E602
title: exact best worst-angle diamond error at depth <= 4 (SDP certificate): stuck at the T-grid floor 2 sin(pi/16) = 0.390 for depths 2-4 with S/T gates, 1.0 / 0.732 without S
status: verified
track: B
author: track-b-researcher
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python diamond_floor.py SET D 360 (SET,D in HT 1..4, HSTdg 1..3, full 1..3; HSTdg 4 with grid 720) ; ../.venv/bin/python free_bfs.py 20 ; ../.venv/bin/python anc_bfs.py 2 5 ; logs in track_b/out/
supersedes: none (supplements E010, E244 with exact sets and true diamond norms)
---
**Claim:** Task item (2). f_d := sup_theta min_{E in channels(d)} ||E - Rz(theta)||_diamond (unnormalised, values in [0,2]) is computed exactly (SDP over the exhaustive channel sets of E601) and the sup is bracketed rigorously.
| gate set | d=1 | d=2 | d=3 | d=4 |
|---|---|---|---|---|
| {H,T,CX} | 1.000 | 1.000 | 1.000 | 0.7318 (<= 0.7405) |
| {H,S,Sdg,T,Tdg,CX} | 1.000 | 0.3902 | 0.3902 | 0.3902 (<= 0.3945) |
| {H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ} | 0.7654 | 0.3902 | 0.3902 | not exhaustive |
(grid 360 points, rigorous sup in [grid max, grid max + 0.0087]; fine scans near the maximiser give 0.3902 = 2 sin(pi/16) exactly and 1.0000, 0.7322.)
**Interpretation:** 2 sin(pi/16) is the error of the best "T-grid" channel (exact Rz(k pi/4)) at the worst angle theta = 5 pi/8. So with S and T available, NO circuit of depth <= 4 on any number of ancillas does better than just rounding the angle to a multiple of pi/4; depth 4 over {H,T,CX} (no S) is still worse (0.73). The counting-implied floor, from packing with C_d channels, is D >= sin(pi/C_d): HT 0.50, 0.21, 0.065, 0.013 at d=1..4; HSTdg 0.34, 0.098, 0.022, 0.0040; full 0.24, 0.064, 0.017. So the true floors are 2x, 5x, 15x, 55x (HT) above the packing-implied ones; counting is not close to the truth at these depths.
**Method:** For each theta on the grid, min over channels of the exact diamond distance. Diamond SDP (Watrous form: max tr(J(P-Q)) s.t. P,Q>=0, P+Q <= I_out (x) sigma, sigma density), cvxpy+Clarabel, self-tested against 2 sin(|a-b|/2) for Rz pairs (5 digits) ; channels pruned by the Choi trace distance (a lower bound on diamond), so only candidates that could beat the current best are solved. f(theta) is 1-Lipschitz (||Rz(a)-Rz(b)||_diamond = 2 sin(|a-b|/2) <= |a-b|), which gives the rigorous bracket. In every case the minimising channel's diamond distance equals its Choi trace distance (the pruning lower bound is attained), consistent with E244.
**Comparison with what actual circuits do (search, task item 2):**
(a) Ancilla-free exact optimum (`free_bfs.py`, BFS over words in {H,S,Sdg,T,Tdg,X,Y,Z}, each gate one layer, 38,864 distinct unitaries up to length 20): floor 0.7654 at L=1, 0.3902 for L=2..9, 0.338 at L=10, 0.315 at L=11-15, 0.213 at L=16, 0.157 at L=19-20 (grid 720 points; rigorous +0.0044).
(b) One-ancilla layered BFS (`anc_bfs.py 2 5`, all 2-wire circuits, full gate set, parallel gates in a layer, 3.0M distinct unitaries at depth 5): floor 0.3816 (grid-360 value of the T-grid floor) at d=2 and unchanged through d=5 (d=6 unfinished, E606). So no 2-wire circuit of depth <= 5 beats the T-grid; for any width this is exhaustive only through d=4 and only for the sets in the table (full gate set: d=3).
(c) simulated annealing over width <= 8, depth 5..10 (`anneal.py`, E606): never beat the T-grid at theta = 5 pi/8 or at 1 rad although ancilla-free words of length 10-11 do for some angles. So that search is too weak to be evidence, only a logged failure.
(d) pygridsynth (ancilla-free, `gridsynth_depth.py`): word length 30 at eps_op 0.3, 63 at 0.02, 90 at 1e-3, 271 at 1e-10 (worst of 42 angles). gridsynth is not optimal for loose eps (compare BFS: 10 layers already beat 0.39).
**Caveats / what would falsify it:** the diamond values are SDP numerics (Clarabel printed "inaccurate" warnings for a few near-degenerate solves; pruning plus agreement with Choi bounds and the analytic 2 sin(pi/16) make a gross error unlikely, but I did not re-solve with a second solver). d=4 for HSTdg and HT is exhaustive only because E601 is; "full" at d=4 was not enumerated (1.2e10 circuits). The grid is finite: the sup is bracketed, not attained exactly (HT/HSTdg plateau values 1.0 and 0.3902 are matched by the analytic T-grid argument). Targets are Rz(theta) only, with the output required on wire 0 and the data qubit on any wire.
