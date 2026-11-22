---
id: E107
title: Corrected constants for resource_model.py fitted to compiled circuits
status: modelled
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 > res_table.txt && ../../.venv/bin/python fit.py 9 > out_fit.txt && ../../.venv/bin/python summary.py > out_summary.txt   (fits.json)
supersedes: none
---
**Claim:** Fits to the compiled circuits (m = 9..40; ell = ceil(log2 m); exact where "exact" is stated, otherwise max residual shown):
- T-count, structural worst case, one_tree, model assumptions: 44 m - 24 (Gidney AND), 154 m - 84 (NC Toffoli), exact for all m = 4..40 (equals the model). Spine-pruned: 43.1 m - 62 (resid 6); with cz_last about 8 T less. Typical angle: 0.82-0.87 x worst.
- T-count paper (worst): as written 152 m - 176 (Gidney) / 532 m - 616 (NC); persist or persist+fast-merge 80 m - 92 / 280 m - 322; all exact.
- Toffoli layers: persist + fast merge: 10 ell (paper, exact), 2 [3 (ell+1) + 2 ceil(log2(m+1))] (one_tree, same as model); non-fast merge persist: 10 ell + 6 (model: 16 ell); parallel: 16 ell + 12 (model 28 ell...) ; as written: 40 ell + 36 (model 76 ell). Rule: a tree costs ell+1 layers (not 2 ell) because the E chain pipelines; fast merge removes the +1.
- T-depth: Gidney AND: one T layer per compute layer when the target prep is hoisted, two when not; uncompute 0: T-depth = (#compute layers) x (1 or 2) minus ~2; one_tree: 0.36 L + 6 (hoisted) / 0.83 L + 2 (no hoist), L = Toffoli-layer count; NC Toffoli: 3.9 L (not 3 L).
- Total depth (ASAP, every gate a layer): Gidney: 4.3 L + 16 (hoisted) .. 5.3 L + 17 (no hoist) for one_tree, 4.3 L + 70 (paper persist); NC: 10.7 L + 17 (one_tree), 10.5 L + 60..70 (paper). Replace the model's per-layer 11 (compute) + 3 (uncompute) and CLIFFORD_OVERHEAD = 36 by these. In terms of ell alone (m >= 9): one_tree Gidney total depth ~ 41 ell + 56 (resid <= 27), T-depth 3.4 ell + 9.6 (resid 1.8).
- Qubits: one_tree 6.2 m + 2.3 (model assumptions), 6.1 m - 5 (spine pruned, resid 4); paper persist+fast-merge 12.8 m + 11 (resid 23) vs the model's about 16 m (556 at m = 35, 604 at m = 38); paper as written 4.4 m + 5.6.
**Method:** least squares on max-over-12-angles (qubits, depth) or structural worst case (T-count) from resources.py; fit.py.
**Result:** see Claim and E102/E103 for per-m comparisons.
**Caveats / what would falsify it:** Depth fits in ell have +-5-10% residuals because depth also depends on the threshold bit pattern (beta copies, AND present or not) and on ceil(log2(m+1)) vs ceil(log2 m); use results_resources.json for exact per-m values. Fit window m >= 9; small m (4..8) deviates. The hoist/no-hoist spread is an unresolved architectural assumption.
