---
id: E906
title: Appendix (idea study): overlapping the comparator work of the three Rz in U = Rz H Rz H Rz saves at most about 14-17% of the 3-rotation depth, because the system qubit is touched during almost the whole circuit
status: modelled
track: A
author: noise-modeler
date: 2026-11-21
evidence: cd track_a/noise && ../../.venv/bin/python appendix_three_rz.py   (out_appendix.txt, appendix.json)
supersedes: none (quantifies REPORT section 7 item 8, which assumed no number)
---
**Claim:** Rotation i+1 can start its classical-angle-only work early with a separate ancilla set; the only dependency between consecutive rotations is the system qubit. With unlimited ancillas the earliest start of rotation i+1 is (t_last - t_first) after the start of rotation i, where t_first and t_last are the first start and last finish of any gate on the system qubit in the built gate list. For the built circuits this window is 80-99% of the circuit depth, so overlapping three rotations saves only 14-17% (2 (D - window) of 3D + 2).

**Method:** ASAP schedules (feed-forward dependency included) of the actual lowered gate lists for the one-comparator, paper and four-type circuits at eps = 1e-6 .. 1e-40, with unit-layer, SC-LS (d = 31, tau = 10) and SC-PBC latencies. D_seq = 3D + 2 Clifford layers (the two H); D_ovl = D_seq - 2 (D - (t_last - t_first)). Gridsynth baseline: three words in sequence (no overlap possible; synthesizing U directly as a 3-angle Clifford+T word would cost about the same T-count and is not modelled).

**Result (unit layers, eps = 1e-10):** one-comparator D = 442, window [15, 352] -> D_U 1328 -> 1118 (-15.8%); paper D = 441, [64, 408] -> 1325 -> 1131 (-14.6%); four-type D = 411, [99, 410] -> 1235 -> 1035 (-16.2%); gridsynth 761. SC-LS: -16.1% / -14.8% / -16.5%; SC-PBC: -14.1% / -13.3% / -14.2%. Effect on the crossovers: at eps = 1e-10 gridsynth's U takes 761 layers versus 1035-1118 overlapped, so the unit-layer depth crossover with gridsynth moves from eps ~ 1e-17.6 (sequential) to about 1e-14.8 (one-comparator) / 1e-13.7 (four-type) when the overlap is granted (U depths 1523 vs 1283 at 1e-20; 2288 vs 1283 at 1e-30). Unit-layer model only; the SC-LS crossover (about 1e-27 for a single rotation, E903) would move by a similar 3-4 decades, not recomputed. The gate count and fault count are unchanged (3 rotations' worth), ancilla qubits triple, so the saving only helps via bystander idle error: break-even N* shrinks by about the saved fraction of the depth difference.

**Caveats:** (1) best case: unlimited parallel hardware and no contention on the shared system qubit and address fan-out; (2) the three system touches are kept at their built positions; a re-ordering of the OAA structure (e.g. computing the comparator of all three rotations jointly or reordering the W blocks) is not studied and could give more; the 80-99% window means the system touches are spread over the whole circuit because the controlled phases sit between compute and uncompute of each comparator inside each of the three W blocks; (3) the Clifford H between rotations is a single layer here; (4) the idea is not built or simulated end to end, only scheduled.
