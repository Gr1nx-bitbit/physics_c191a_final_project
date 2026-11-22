---
id: E907
title: Noise-modeler summary: total failure probability does not rescue the Vasconcelos-type constructions for a single rotation; their only route is wall-clock depth against idle error on many bystander qubits, and that route depends on Clifford cost and precision
status: modelled
track: A
author: noise-modeler
date: 2026-11-21
evidence: see E900-E906; all scripts in track_a/noise (gatelists.py, faultinj.py, analyse_fi.py, physical.py, run_physical.py, fttable.py, ftnoise.py, run_ft.py, appendix_three_rz.py); outputs out_*.txt; figures in track_a/noise/figures (fig1-fig5)
supersedes: none
---
**Claim:** An explicit noise model (physical and surface-code) confirms the proxy-based verdict of E206/E702 on total failure probability, and sharpens when the depth advantage can matter.

**Robust (no counterexample in the grids tried):**
1. One rotation, no bystanders. Physical model: gridsynth has the lowest min-over-eps total error at p = 1e-2..1e-10, by 12-620x (pessimistic) or 6-130x (measured fault damage) (E901). Over a 5 x 3 x 3 x 4 x 2 x 2 grid (p, p_1q/p, p_meas/p, p_idle/p, measurement latency, pessimistic/optimistic) the best any Vasconcelos variant gets is 3.3x worse. Fault-tolerant model: gridsynth has the smallest qubits x time at delta = 1e-10, p = 1e-3 by 29-142x (Vasconcelos and phase gradient, SC-LS) or 3.9-59x (SC-PBC); the catalyst-free KL step 3.8x / 1.2x (E903).
2. Fault locations are the cause, not the code distance: 300-960x more fault locations for the Vasconcelos circuits at 1e-10 (E900), only partly offset by faults being 5-10x less harmful per location than on a lone data qubit (E902).
3. n rotations in a layer with independent angles: ratios change by 10-25% (E905). Overlapping the three Rz of U = Rz H Rz H Rz saves at most 14-17% of depth (E906).
4. Ancilla count enters through exposure but never changes a sign: at fixed delta the qubit ratio is 7-120x at N = 0 and tends to 1.0 as N grows (E903).

**Conditional (these flip with explicit assumptions):**
5. Bystanders. A Vasconcelos-type circuit beats gridsynth only if it is faster, and then only for N > N*. N* = (extra fault weight of the ancilla circuit)/(idle error per layer x depth saved). Fault-tolerant, p = 1e-3, delta = 1e-10: SC-PBC (Cliffords free): N* = 1.8e3 (one-comparator), 5.6e2 (four-type), 5.6e3 (paper); SC-LS (CX = 2d): never, until delta below about 1e-27, where N* = 3e3-1e4; 1e-4 physical error raises PBC N* by 2-3x (E903). Physical model: depth crossover at eps = 1e-17..1e-18 (wmeas = 1) or 1e-30..1e-34 (wmeas = 10), N* = 5e2-1e5 and p <= 1e-6 needed to keep failure below 10% at break-even (E904).
6. Which baseline wins depends on damage assumptions: with measured Vasconcelos fault damage transferred to the baselines, ripple phase gradient (0.81x) and the KL step (0.87x) beat gridsynth in a corner (p_1q = p, p_idle = 0); all Vasconcelos variants stay >= 2.6x worse even if damage per fault were 100x smaller (E901).
7. Hardware Clifford cost: SC-LS vs SC-PBC moves the N* from none to 1e2-1e4 (E903), as the wall-clock crossover of E701 predicts.

**What did not hold / failed:** (a) an exhaustive m <= 5 fault-injection run and a 250 x 3 sampled run at m = 6, 7 were started in addition to the reported sampled runs; they had not finished in the time available and their output is not used (two background processes of mine, PIDs 52280 and 49447 as started, may still be running and will write `faultinj_one_four.json` / `faultinj_one_four_m6-7.json` into track_a/noise if allowed to finish); (b) concurrent writes of pygridsynth words into `track_a/ftmodel/gs_words.json` by my first parallel run (6 new keys added, file valid); (c) the first FT table with d <= 45 and the Litinski factory table ending at 4.5e-20 returned 'infeasible' for delta <= 1e-20; fixed by raising the d range and two EXTRAPOLATED factories (E903); (d) gate lists exist only for eps >= 1e-60; delta < 1e-60 not covered.

**Not done / next steps:** (1) damage per fault at m = 19-35: the m <= 6 data cannot separate a 1/m decay from a constant; a Pauli-frame propagation (fault tracking through the Clifford part, sampling only over T-gate neighbourhoods) or sparse simulation at m = 8-10 would settle it; (2) correlated and two-qubit-gate noise, leakage, measurement latency in the logical model beyond tau = 10 cycles; (3) a lattice-surgery-compiled Gidney AND with real routing (the tiles(n) layout is Litinski's block estimate); (4) fault-injection of the phase-gradient and KL circuits themselves (damage transferred here); (5) FT-model check of the 1e-30..1e-40 rows against better-than-extrapolated factory designs; (6) the shallower-by-design variants (hand-scheduled AND gadgets, REPORT section 7 item 4) only move the depth-crossover; they do not change items 1-4.

**Caveats:** everything is modelled; the hardware latencies, p_c(d) heuristic, factory table and extrapolated factories are assumptions listed in `physical.py` (A1-A6) and `ftnoise.py` (F1-F5). Entries E901-E906 give the numbers and caveats; this entry only states what I consider robust.
