---
id: E900
title: Per-circuit gate-type counts and idle (qubit-layer) exposure for every method, eps = 1e-2 .. 1e-60, from the built gate lists
status: verified
track: A
author: noise-modeler
date: 2026-11-21
evidence: cd track_a/noise && ../../.venv/bin/python gatelists.py   (writes gatelists.json; prints eps 1e-6, 1e-10, 1e-30 rows); also ../../.venv/bin/python run_physical.py (out_physical.txt section 1)
supersedes: none
---
**Claim:** The inputs of every noise model below are explicit counts of the already-built, already-verified gate lists (no new circuit): H/S/T/in-place magic state (MAG), CX, classically controlled CZ (FCZ), measurements, depth, and idle qubit-layers. At eps = 1e-10 a Vasconcelos-type circuit has 300-960 times the fault locations of gridsynth.

**Method:** `gatelists.py` reuses `ftmodel/circuits.py` (gridsynth words by pygridsynth, Vasconcelos one-comparator and paper circuit at worst-case thresholds, phase-gradient ripple/DKRS, Kim-Laakkonen online step) and `redteam3/res3.py` (four-type circuit, m = ceil(log4(8.9/eps)), fan-out = m, pooled workspace; the constant 8.9 is the observed sup E*4^m, E251/E253, not proved for all m). Gate lists are lowered with `ftmodel/sched.py` (Gidney AND = 4 T with the first T|+> prepared in place = MAG; uncompute = H, measure, FCZ). Unit-time ASAP schedule with the feed-forward dependency (E203); measurement latency wmeas = 1 or 10 layers. Idle exposure: for every qubit, segments are cut at measurements (reset) and idle = (last finish - first start - busy layers); `idle_UB` = peak qubits x depth - busy is the upper bound.

**Result (eps = 1e-10, wmeas = 1):**

| method | qubits | depth | H+S+T+MAG | CX+FCZ | meas | idle q-layers (seg / UB) |
|---|---|---|---|---|---|---|
| gridsynth | 1 | 253 | 253 (T 102) | 0 | 0 | 0 |
| Vasconcelos one-comparator (m=35) | 203 | 442 | 2746 | 3358 | 361 | 76.6k / 79.9k |
| Vasconcelos paper (m=38) | 436 | 441 | 4598 | 6296 | 626 | 168.7k / 174.5k |
| four-type (m=19) | 149 | 411 | 1535 | 2641 | 200 | 46.1k / 54.2k |
| phase gradient ripple | 105 | 554 | 238 | 509 | 34 | 42.9k / 56.9k |
| phase gradient log-depth | 132 | 237 | 1696 | 1781 | 88 | 23.8k / 25.9k |
| Kim-Laakkonen step (catalyst excluded) | 108 | 49 | 252 | 912 | 36 | 1.2k / 3.2k |

Depth vs eps (unit layers, wmeas = 1): gridsynth 78 / 152 / 253 / 509 / 762 / 1010 / 1503 at 1e-3 / -6 / -10 / -20 / -30 / -40 / -60; one-comparator 312 / 377 / 442 / 507 / 507 / 572 / 572 (step function of m); four-type 300 / 342 / 411 / 480 / 480 / 549 / 549. The Vasconcelos-type circuits become shallower than gridsynth only below eps = 1e-17.6 (one-comparator), 1e-16.7 (four-type) at wmeas = 1, and below about 1e-30..1e-34 at wmeas = 10 (all from `out_physical.txt` section 4). Phase gradient (log-depth adder) is shallower already below 1e-8.7; ripple never. The segment-based idle count is within 4-30% of the upper bound, so the choice of idle convention is a second-order sensitivity.

**Caveats / what would falsify it:** Counts, not noise, so `verified` means "the numbers are recomputed from the gate lists by the script". The gridsynth word is not Clifford-merged (253 layers instead of about 206). Worst-case thresholds fix the T-count of the Vasconcelos circuits (E102); random thresholds give 3-10% fewer. Four-type at large m uses the builder of E252 with fan-out m (depth-oriented; qubit-lean variants exist, E252). Pooled workspace qubit reuse means 'idle' includes the layers a pooled ancilla waits between its uses within one allocation; truly released qubits are not counted (the builders do not export allocation events, so release is inferred from measurement only; hence UB and seg differ). I wrote 6 new keys into `track_a/ftmodel/gs_words.json` (pygridsynth word cache, valid JSON, entries only added) before switching to my own copy `track_a/noise/gs_words.json`.
