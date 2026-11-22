---
id: E905
title: n rotations in one layer: with independent angles the comparison does not change beyond a log-precision shift (per-rotation volume ratio 59 -> 52 at n = 1e4 for the one-comparator circuit)
status: modelled
track: A
author: noise-modeler
date: 2026-11-21
evidence: cd track_a/noise && ../../.venv/bin/python run_ft.py   (out_ft.txt section D)
supersedes: none
---
**Claim:** For n rotations on n different qubits executed in lockstep, failure and cost scale linearly in n for every method (independent circuits, shared factories sized to the aggregate demand), so the method ratio is that of one rotation at the per-rotation budget delta/n. Within the E903 model this changes the one-comparator / gridsynth volume ratio from 59 to 66 (per-rotation budget fixed at 1e-10, n = 1e4, SC-LS, ratio drifts up 12% through d) or to 52 (total budget fixed at 1e-10, per-rotation 1e-14: precision cost grows faster for gridsynth). No crossover appears.

**Method:** `ftnoise.evaluate(..., n=n)`: logical qubits, tokens, exposures x n; (i) delta_total = n x 1e-10, (ii) delta_total = 1e-10 so eps per rotation = f 1e-10/n.

**Result (SC-LS, p = 1e-3; V and t ratios to gridsynth):**
| n | budget | one-comparator V / t | four-type V / t | log-depth PG V / t | KL V / t |
|---|---|---|---|---|---|
| 1 | | 59.1 / 2.24 | 40.2 / 2.21 | 29.4 / 1.41 | 3.8 / 0.28 |
| 10 | (i) | 63.0 / 2.47 | 42.1 / 2.45 | 29.5 / 1.47 | 3.9 / 0.30 |
| 10 | (ii) | 85.7 / 2.19 | 53.2 / 2.04 | 45.7 / 1.30 | 5.2 / 0.30 |
| 100 | (i) | 65.7 / 2.53 | 43.8 / 2.50 | 30.7 / 1.50 | 4.0 / 0.31 |
| 100 | (ii) | 43.0 / 2.00 | 28.1 / 1.98 | 22.7 / 1.19 | 3.4 / 0.28 |
| 1e4 | (i) | 66.2 / 2.53 | 44.0 / 2.50 | 30.9 / 1.50 | 4.0 / 0.31 |
| 1e4 | (ii) | 52.3 / 1.72 | 34.2 / 1.70 | 28.1 / 1.12 | 4.1 / 0.26 |
(The non-monotone (ii) column is the integer code-distance step: gridsynth d = 29, 29, 33, 37 and the method's d is one step above.)

**What this does not include:** (1) shared-gradient phase-gradient amortization, identical-angle popcount tricks (E703, E704, E706) -- those change the T-count per rotation and are not recomputed here; (2) the Vasconcelos comparator tree depends only on the classical angle, so for n DISTINCT angles the trees cannot be shared; for n identical angles one circuit could control n system qubits via fan-out of the branch qubits -- not built; (3) bystanders: a layer of n rotations has no idle qubits during the rotation, but the n finish times are equal only if all angles have the same depth (gridsynth word length varies, +-10%, so an n-fold layer waits for the slowest word; not modelled).

**Caveats:** same assumptions as E903 (volume exposure, tau = 10, factories sized to avoid stalls). With n = 1e4 the factory count is large; no routing congestion is modelled.
