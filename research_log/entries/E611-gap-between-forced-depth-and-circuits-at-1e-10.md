---
id: E611
title: gap between the best forced depth and the constructed circuits at eps = 1e-10: 50-70x in elementary layers, about 15x in Toffoli layers, about 30-40x in the wide-gate/native-arity model
status: modelled
track: B
author: track-b-researcher
date: 2026-11-21
evidence: arithmetic on E600, E603, E608 (feedforward_model.py table), E502, E105/E208, E801, E803; no new simulation
supersedes: updates the gap statements of E208/E607 (150-160x unitary, ~90x measurement-based)
---
**Claim:** (Task d.) Lower bound L (node layers, eps_op = 1e-10, sde and exact counting agree): 5 for 1-/2-qubit unitary gates (E600, E603); **4** for nodes of fan-in 3 (Toffoli, or measurement-conditioned CZ, E608); 3 for fan-in 4-5; 2 for fan-in >= 15 (E603 arity table, d=1 impossible). Gap = constructed depth / L, depth counted as every gate = one layer unless noted:
| construction (1e-10) | depth | model covered by the bound | L | gap |
|---|---|---|---|---|
| four-type circuit (E502, m=19, Gidney AND, measurement + feed-forward; verified E250/E251 m<=5 gate level, m<=17 sup) total depth, compiler scheduler | 266 (T-depth 26, Toffoli layers 62) | M(3) of E608 (fan-in 3 nodes), bound holds if feed-forward fan-in <= 3 | 4 | **66x**; if E203's feed-forward latency factor 1.4-1.8 is added: 93-119x; vs 5: 53x |
| same, Toffoli layers only | 62 | fan-in 3 | 4 | 15.5x (counts Toffoli layers, not all layers: not like-for-like) |
| single comparator (E006/E105, m=35) | 285 (249 worst), Toffoli layers 66, T-depth 30 | M(3) | 4 | 71x (62x worst) |
| paper circuit, unitary, standard Toffoli (E208) | 768-797 | 1-/2-qubit unitaries (Toffoli compiled) | 5 | 154-159x |
| one-comparator, native Toffoli + 2-target Fan-Out (E803 a=f=2, m=35; fit 46+18 ceil(log2 m) gives about 136 for m=19) | 150 | fan-in 3 | 4 | 37x |
| same with a=f=3 / 4 (E803) | 116 / 100 | fan-in 4 / 5 | 3 | 39x / 33x |
| wide-gate, arity >= m (E801/E803, one comparator) | 64 | fan-in about 36 | 2 | 32x |
**What each does and does not cover.** (1) The bound covers any circuit whose operations have bounded fan-in, including measurement and classical feed-forward with free classical fan-out (E608); the four-type and single-comparator circuits satisfy this only if every classically controlled gate reads one bit and classical fan-out is free, which they do, but their depth numbers come from a scheduler that ignores latency (E203). (2) The bound is for a single output wire at the stated error, uses Clifford+T-type entries (sde) or any finite gate set (counting, 5 at 1e-10), assumes no external randomness (E604: about -1 layer), no catalyst (E605: -2 layers at 100-qubit catalysts), and measures layers of arbitrary gates of the stated arity, whereas the constructions' layers are individually cheaper (Clifford) or costlier (Toffoli, T) than that; the Toffoli-layer row only shows how much of the 266 is Toffoli-type. (3) The four-type circuit improves the single comparator by about 1.1x in total depth (285 -> 266) because depth is O(log m): the gap in depth does not close by shrinking m, only the log-depth scaling (and wide-gate constants) matter. (4) The true minimum is between 5 and 266; E602 shows that depth <= 4 with S/T gates does not beat rounding to pi/4 for ANY ancilla count and 2-wire circuits to depth 5 do not either, so at 1e-10 the lower bound 5 is almost certainly far from the truth (E601: true channel count 2^7.9 at d=4 vs the 2^33.9 needed).
**Caveats:** the 136 for m=19 is a fit extrapolation, not a built circuit. Gaps mix node-layer counts from different schedulers. The 66x uses 4 (fan-in 3); a purist 2-qubit-gate count against 5 gives 53x. No new circuits were built.
