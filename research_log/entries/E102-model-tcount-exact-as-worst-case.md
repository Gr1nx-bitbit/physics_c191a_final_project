---
id: E102
title: resource_model Toffoli/T-count is an exact worst-case count of the compiled circuit (44m-24 T for one_tree)
status: verified
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 > res_table.txt && ../../.venv/bin/python worstcase_check.py && ../../.venv/bin/python summary.py   (results_resources.json, out_worstcase.txt, out_summary.txt)
supersedes: none
---
**Claim:** For the variant `one_tree` (Gidney AND, parallel merge) the model's T-count (E006: 1516 at eps = 1e-10, m = 35) equals the T-count of the compiled circuit at the structurally worst thresholds, (A,B) = (Q-1, 0): compiled worst case = 44 m - 24 (Gidney AND) or 154 m - 84 (NC Toffoli), identical to the model for every m = 4..40. The model's count of Toffolis is therefore right as an upper bound; the real count for an actual angle is 13% lower (max over 12 random angles: 1324 vs 1516 at m = 35) to 18% lower (mean 1245).
**Method:** Compiled circuit (build_one with prune_spine=False, fast_merge=True = the model's assumptions) expanded to Clifford+T; T gates counted in the expanded list (Gidney: 4 per compute AND, 0 per measurement-based uncompute; NC: 7 per Toffoli both ways). Model evaluated at the same m by monkey-patching resource_model.address_bits. worstcase_check.py: exhaustively over all (A,B) for m <= 5 and 300 random pairs for m = 6..16, no pair exceeds the (Q-1,0) T-count (equality for m <= 6).
**Result:** compiled/model T-count (worst): one_tree 1.000 at every m; paper variants 0.977 (m=8) to 0.996 (m=38) (the model charges 12 T = 3 Toffolis more at m <= 40 than my chosen paper worst case M = Q-3, Q-2, Q-1: three distinct thresholds cannot all have every bit set, so I believe this is not a model error, but I did not search for a better paper worst case). Paper as written at m = 38: 5048/5624 (Gidney) in max-over-angles, 5144 structural worst at m = 35 vs model 5168.
**Caveats / what would falsify it:** Angle-dependent counts are max/mean over 12 (resources.py) or 300 (worstcase_check) angles, not all angles. T-count of the structural-worst thresholds may be unreachable by any single theta (it is a bound). E102 says nothing about depth (E103).
