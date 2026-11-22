---
id: E103
title: resource_model depths are 1.5-3x too pessimistic: merge pipelining, T-prep hoisting, and NC T-depth is 4 not 3
status: verified
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 > res_table.txt && ../../.venv/bin/python summary.py > out_summary.txt   (results_resources.json)
supersedes: none
---
**Claim:** Measured ASAP depths of the compiled circuits (same m, same assumptions on which gadget is used) differ from resource_model.py as follows. Toffoli-layer depth: exact for fast-merge (`all+fast_merge`, `one_tree`), but for the unoptimised merge the model's 2 layers per tree level is wrong: the E-AND of every level only depends on the previous level's E, so the L-ANDs pipeline behind it and a tree costs ell+1 layers, not 2 ell. T-depth (Gidney AND): the model charges 2 per compute layer; measured critical path is 1 per layer when the fresh target's H,T preparation is done early (it does not depend on the controls) and about 2 when it is not. T-depth (NC Toffoli): the model uses 3 per layer but the NC circuit that toffoli_depth.py checks and that the model's depth constants (11) refer to has T-depth 4 (wire 2 carries Td,T,Td,T); measured 3.9 per layer, i.e. model is 25-30% optimistic there. Total depth: model 11 (compute) + 3 (uncompute) per layer; measured 4.3 (hoisted) to 5.3 (not hoisted) per Toffoli layer for Gidney, 10.7 for NC.
**Method:** Compiled circuits (E100/E101) expanded to Clifford+T (+measure/CZ-if for uncompute) and scheduled ASAP in program order, each gate (incl. measurement and classically controlled CZ) one layer, T-depth = longest T-weighted path with Cliffords free. "Hoisted" is plain ASAP; "no-hoist" inserts a zero-length barrier so an AND's target prep cannot start before its controls are ready (conservative). Model evaluated at the same m (address_bits patched). Angle dependence: max over 12 random angles.
**Result (m = 35, Gidney AND, compiled hoisted-no-hoist vs model):**
| variant | Toffoli depth | T-depth | total depth |
|---|---|---|---|
| paper as written (seq) | 276 vs 456 | 147-276 vs 456 | 1335-1661 vs 3228 |
| paper parallel | 108 vs 168 | 55-108 vs 168 | 537-674 vs 1212 |
| paper persist + fast merge | 60 vs 60 | 31-60 vs 60 | 336-412 vs 492 |
| one_tree (model assumptions) | 66 vs 66 | 30-58 vs 66 | 295-367 vs 570 |
Ratios compiled/model for one_tree/Gidney, m = 8..38: T-depth 0.45-0.57 hoisted, about 0.88 not hoisted; total depth 0.51-0.59 hoisted, 0.64-0.73 not hoisted. For NC: one_tree total depth 729 vs 834 (0.87), T-depth 262 vs 198 (1.32), same ratios at m = 8..38.
Regression over m = 9..40 (one_tree, fast merge, spine pruned): total depth = 4.31 x (Toffoli layers) + 16 (hoisted), 5.34 x layers + 17.5 (no hoist), NC: 10.7 x layers + 17; Gidney T-depth = 0.36 x layers + 6 (hoisted), 0.83 x layers + 2 (no hoist), NC 3.9 x layers.
**Caveats / what would falsify it:** (1) Measurement-based uncompute counts depth 3 (H, measure, CZ-if) and ignores classical feed-forward latency, as in the model. (2) Whether target-prep hoisting is acceptable depends on the architecture (it needs the fresh qubits to be prepared in a T-state-like form early); the no-hoist column is the conservative bound. (3) ASAP in program order treats gates sharing a control qubit as ordered; a smarter scheduler cannot overlap them anyway because both gadgets act on the control (CNOT from target to control). (4) Max over only 12 random angles; true worst-case depth over all angles is a few percent higher (worstcase_check.py shows sampled depth maxima vary by about 10% across thresholds). (5) I did not implement the T-depth-3 7T Toffoli of Amy et al.; the model's td=3 may be attainable with it, but its total depth is then not 11.
