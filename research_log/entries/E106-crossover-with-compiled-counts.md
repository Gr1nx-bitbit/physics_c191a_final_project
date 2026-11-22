---
id: E106
title: Crossover with gridsynth recomputed from compiled counts: depth crossover moves from ~1e-23 to ~1e-10..1e-17, T-depth from 1e-4 to below 1e-2; T-count and volume still never
status: modelled
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python crossover_measured.py && ../../.venv/bin/python summary.py   (results_crossover.json, out_summary.txt)
supersedes: none
---
**Claim:** Replacing the hand model by the compiled one-comparator circuit (Gidney AND, spine pruned, beta copies; eps(m) = 2.05/2^m) and keeping the gridsynth baseline of E012 (T = 3.024 log2(1/eps) + 2.74, depth = 7.543 log2(1/eps) + 14.67):
- total depth: compiled < gridsynth first at m = 40 (eps 2e-12) when target preparation can be hoisted, at m = 56 (eps 3e-17) when it cannot. Sampled points: compiled 277 vs gridsynth 271 at m = 35 (1e-10), 341 vs 271 without hoisting. E001/REPORT claimed 1e-23 (Gidney), i.e. 6-11 decades too pessimistic.
- T-depth: compiled < gridsynth already at m = 8 (eps 8e-3: 19 vs 24) with hoisting, and from m = 16 (3e-5) without; model said 1e-4. At 1e-10: 28-54 vs 105 (1.9-3.7x better).
- T-count: ratio compiled(worst)/gridsynth = 12.3 (m = 8) to 14.4 (m = 256): never crosses (both linear in log 1/eps).
- space-time volume qubits x T-depth / gridsynth T: 55 (hoisted) to 106 (no hoist) at m = 35 and growing slowly (87 to 170 at m = 256): never crosses.
**Method:** crossover_measured.py compiles the circuit for m up to 256 with 4 random threshold pairs (random bit patterns, so m is not limited by float precision; structure and not the rounding value determines counts) and records max depth, T-depth, worst-case T-count, qubits. The compiled circuits for m >= 17 are not simulated (E100 covers m <= 16).
**Result:** see Claim. Compiled depth is non-monotone in m (e.g. 299 at m = 56, 288 at m = 64, 351 at m = 80, hoisted) because it depends on the threshold bit pattern; the crossover m is therefore only good to about +-8 in m (about +-2.5 decades).
**Caveats / what would falsify it:** (1) gridsynth baseline is single-qubit word length with operator-norm eps up to global phase (E012), while the construction fixes the global phase and its eps is the operator-norm error of the isometry; (2) feed-forward latency of the measurement-based uncompute is ignored (adds some depth per level); (3) hoisted vs no-hoist spans the whole range quoted; (4) no amortisation across many rotations; (5) at 1e-12..1e-17 other baselines (phase-gradient, Kim-Laakkonen) are not included; (6) 4 random thresholds per m only. The finding "T-depth wins early, total depth near 1e-10..1e-17, count/volume never" is robust to these; the exact crossover decades are not.
