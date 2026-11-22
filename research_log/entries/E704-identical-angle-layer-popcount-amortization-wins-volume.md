---
id: E704
title: a layer of n identical rotations Rz(theta): popcount + log2 n gridsynth rotations cuts T-count 20-25x and beats n gridsynth rotations in volume by 1.5-3x when Cliffords are cheap; it loses when they are not
status: modelled
track: A
author: ft-modeler
date: 2026-11-21
evidence: cd track_a/ftmodel && ../../.venv/bin/python -c "import circuits as C; [C.verify_popcount(n,40) for n in (1,2,3,5,8,13,31,64,100)]" && P_BUDGET=1e9 OUT=e703_L1.json EPSL=1e-10 ../../.venv/bin/python run_e703.py   (popcount, popcount_union rows of e703_L1.json / e703.json; figure figures/e703_volume_vs_n.png)
supersedes: none
---
**Claim:** The one regime found where a construction beats gridsynth in volume is not any of the Vasconcelos, KL or phase-gradient circuits but a classical-arithmetic amortization of gridsynth itself: when many qubits get the SAME angle (translation-invariant Trotter or QAOA layers), compute the population count k = sum q_i, apply Rz(2^j theta) on bit j of k (log2(n)+1 gridsynth rotations, in parallel), and uncompute. T-count falls from 102 n to about 4n + 100 log2 n (n = 1000: 4974 vs 1.02e5 at eps = 1e-10; n = 1e4: 41,380 vs 1.02e6, 25x). Space-time volume is 0.36-0.73x of n gridsynth rotations for n = 3-1000 in the Pauli-based and neutral-atom models, but 0.9-5x (a loss) in gate-based lattice surgery for n >= 30, because the counter's Clifford depth dominates there. For n <= 1000 wall-clock is 1.0-2.3x longer in the Pauli-based and neutral-atom models and 1.2-4.5x longer in lattice surgery.
I make no novelty claim: this is the standard way to share rotations of equal angle; I did not search the literature for it.

**Method:** circuits.build_popcount (n data qubits modified in place and restored by the exact inverse; full adders with Gidney AND carries, column by column, half adder in the last columns), verified by classical simulation with the AND-fresh/uncompute assertions (n <= 100, forward and inverse). Rotations: real pygridsynth words for theta 2^j mod 2 pi, theta = 0.7, requested 2 eps (E205). Error budget: "popcount" uses per-rotation precision eps for the L = log2(n)+1 rotations (error L eps, below the n eps budget of n separate rotations, so the comparison is conservative against popcount); "popcount_union" spends the n eps budget on the L rotations (eps' = n eps / L). Scheduled and compared to n lockstep gridsynth copies exactly as in E703. Single-level factory for all (clean comparison); the error-budget policy (e703.json) adds a cliff at n about 2200 where gridsynth x n needs the two-level factory and popcount does not.

**Result (eps = 1e-10, ratio popcount / (gridsynth x n); V = min volume, Q = time-optimal qubits, t = time-optimal wall-clock):**
| n | SC-PBC V (Q, t) | NA V (Q, t) | SC-LS V (Q, t) |
|---|---|---|---|
| 3 | 0.73 (0.72, 1.01) | 0.71 (0.70, 1.01) | 1.05 (0.86, 1.23) |
| 30 | 0.41 (0.50, 1.17) | 0.36 (0.26, 1.35) | 0.97 (0.46, 2.0) |
| 100 | 0.45 (0.48, 1.32) | 0.37 (0.25, 1.61) | 1.09 (0.44, 2.4) |
| 1000 | 0.66 (0.45, 1.71) | 0.56 (0.29, 2.31) | 2.99 (0.67, 4.5) |
| 10000 | 0.97 (0.47, 2.18) | 0.86 (0.25, 3.32) | 5.06 (0.71, 7.1) |
union variant: 3-15 percent lower V. Pauli-based at eps = 1e-6 / 1e-20: V = 0.48-0.65 (n = 10-300; 0.98 at n = 1000) / 0.36-0.57 (n = 10-1000). Break-even in volume is already at n = 3 (Pauli-based, neutral atom); in lattice surgery V < 1 only for n = 10-30 (0.85-0.97) and eps >= 1e-20 (0.71-0.77 at n = 10-100, 1e-20).
Why V is only 0.4-0.6 although T-count is 20x lower: the counter holds about 2n logical qubits (data plus carry ancillas) for a time of the same order as one gridsynth rotation, whereas gridsynth x n holds n qubits; with 15-to-1 factories at 2e5 qubit-cycles per T state the T saving dominates only while n qubits x time is small compared with 100 n T-states x 2e5. The volume ratio therefore rises again for n >= 1e3 (more counter depth, log n) and the win disappears around n = 1e4 for Pauli-based and neutral atom (0.86-0.97).
**Caveats / what would falsify it:** (1) Applies only to identical (or few distinct, group by angle) angles; for generic angles E703 applies. (2) Error accounting: the layer is compared at union-bound budget n eps; popcount's own total error is L eps (not simulated end to end; the circuit is checked classically, the rotation synthesis by pygridsynth word counts, not by multiplying the full layer). (3) Counter built with full adders in column-by-column order, depth about L + log n stages; a Wallace-tree counter with log-depth final adder would shorten the lattice-surgery time and might move the lattice-surgery volume below 1 for larger n (not built). (4) Lockstep-copy baseline and Litinski tile layout as in E703. (5) Not literature-checked.
