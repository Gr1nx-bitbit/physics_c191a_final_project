---
id: E600
title: exact canonical-circuit counts (DP) plus the |0>-input reduction R1 raise the forced depth at 1e-10 from 4 to 5
status: verified
track: B
author: track-b-researcher
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python count_dp.py ; ../.venv/bin/python count_dp.py r1upper ; ../.venv/bin/python verify_r1.py HT 3 (also HT 1, HT 2, HSTdg 2, full 2)
supersedes: improves E008/E243 constants (does not contradict them); uses E242's circuit model
---
**Claim:** Replacing the closed-form bound B_d (E008) by the EXACT number of canonical cone circuits (the quantity E242 audited), and then deleting circuits that
are redundant because wires start in |0>, gives much smaller circuit counts and a larger forced depth. Packing is unchanged (diamond 2 eps, E243).
At eps = 1e-10: forced depth 5 (was 4) for {H,T,CX}, {H,S,Sdg,T,Tdg,CX} and the 8-gate + CX/CZ set. At 1e-100: 8 (was 6); at 1e-300: 10 (was 8).

**Method:** (1) `count_dp.py`: DP over (cone size W) with the exact layer-configuration count (k cone-cone pairs, f fresh partners, rest idle/1q); matches
count_circuits.py (E242) at d<=4 (12, 238, 6.91e4, 5.74e9 for H,T,CX) and is asserted against a second DP. (2) Rule R1: a non-data wire starts in |0>, so a diagonal
1q gate (T,S,Sdg,Tdg,Z), a CX with that wire as control, or a CZ, acting as the wire's EARLIEST gate is the identity up to phase and can be deleted (gate count strictly
drops, so every channel keeps a representative in the reduced set; reduced circuits are again circuits of depth <= d). The DP tracks the number of "dead if final" wires.
Consequence: the earliest layer contains at most one 2q gate (a CX whose control is the data wire). (3) `verify_r1.py` enumerates the canonical circuits explicitly,
simulates every one (red-team chan.run) and checks both counts against the DP and that R1 loses no channel: HT d=1,2,3 (12/238/69104 circuits -> 7/58/2383 after R1,
channels 6/15/48 both before and after), HSTdg d=2 (32), full d=2 (49): all equal. (4) `r1upper`: a superset count valid at any depth (plain DP for the first d-1 layers, exact R1 earliest layer, prefix statuses ignored), checked >= exact R1 for d<=6.
**Result:** log2 of the number of circuits x data choices (plain / R1 exact / old formula B_d):
HT: d=1..6: 3.58/2.81/4.39, 7.89/5.86/11.47, 16.08/11.22/27.12, 32.42/21.21/63.17, 66.12/40.65/147.5, 137.3/79.8/343.9.
HSTdg (H,S,Sdg,T,Tdg+CX): R1 3.3, 6.8, 12.6, 23.4, 44.1, 85.6. full (8 1q + CX,CZ): R1 3.9, 8.6, 17.1, 33.4, 65.2, 128.3.
Forced depth (eps = operator-norm error; need log2 count >= log2 pi/arcsin(2 eps)); cells = old formula / exact plain / exact R1 (R1 exact for d<=6, else r1upper):
| eps | HT | HSTdg | full |
|---|---|---|---|
| 1e-3 | 2/3/3 | 2/3/3 | 2/2/3 |
| 1e-6 | 3/4/4 | 3/4/4 | 3/3/4 |
| 1e-10 | 4/5/5 | 4/4/5 | 4/4/5 |
| 1e-15 | 4/5/6 | 4/5/6 | 4/5/5 |
| 1e-20 | 5/6/6 | 4/5/6 | 4/5/6 |
| 1e-30 | 5/6/7* | 5/6/7* | 5/6/6 |
| 1e-100 | 6/8/8* | 6/8/8* | 6/7/8* |
| 1e-300 | 8/9/10* | 8/9/10* | 8/9/9* |
(* = r1upper superset, still a valid bound; exact R1 only to d=6.)
**Caveats / what would falsify it:** this is still a bound on a count, and E240 shows the true number of channels is far smaller (E601: 6, 15, 48, 235 for HT at d=1..4 vs R1 count 7, 58, 2383, 2.4e6),
so the forced depth is still not the truth. R1 is the only reduction used; HH cancellation, CX CX cancellation, T^8 = I etc. would reduce counts further but were not implemented. Model scope as in E242: measurement-free, 1- and 2-qubit gates.
The `HSTdg` and `full` columns are for the stated gate sets only; the first (buggy) printout of count_dp.py in my own session used the wrong diag/non-diag split for HSTdg and was fixed before these numbers.
