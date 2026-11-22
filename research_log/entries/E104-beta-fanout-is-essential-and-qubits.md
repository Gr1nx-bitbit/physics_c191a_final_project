---
id: E104
title: Fan-out of beta is mandatory (without copies the one-comparator depth is 2.6x), costs about 5% qubits vs the model
status: verified
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python resources.py 8 16 35 38 | grep -E "one_tree_(model|best|nofan)"   (variants one_tree_best vs one_tree_nofan; also results_resources.json)
supersedes: none
---
**Claim:** In the one-comparator circuit every leaf with A_j != B_j reads beta twice (CNOT into E_j and as AND control for L_j). Using beta directly serialises all leaves: at m = 35 (Gidney AND) Toffoli depth 180 vs 66, T-depth 79 vs 30, total depth 770 vs 298 (2.6x). The CNOT doubling tree of beta copies (one copy per leaf with A_j != B_j, up to m copies) restores the model's depth at a cost of up to m extra qubits, which is why the compiled qubit count is above the model (one_tree: 220 vs 209 at m = 35, +5%; compiled/model qubit ratio 1.05-1.11 for m = 8..38) although the model has no copies. E006's statement "beta fan-out: Clifford depth ~log m, no Toffoli depth" is true only with these copies; the model's qubit count (209 at m=35, 1e-10) omits them, the correct figure with copies is 220 (model assumptions) and 207 with the spine-pruning optimisation (below).
**Method:** build_one with Cfg(fanout='tree') vs 'none'; ASAP schedule of the expanded circuit; qubit count = distinct qubits touched (pool reuse of freed workspace is enabled).
**Result:** m = 35 Gidney: one_tree_model 220 qubits, 295 depth; one_tree_best (equality bit skipped on the all-low spine) 207 qubits, 298 depth, 30 T-depth; one_tree_nofan 185 qubits, 770 depth, 79 T-depth. NC Toffoli: no-fan-out depth 1741 vs 721.
**Spine pruning:** the equality bit E of the all-low-index nodes (block 0 at every level) is never used by any L, so it is not computed (saves ell Toffolis + one leaf per comparator): T-count worst case 1516 -> 1444 at m = 35 (-5%), qubits 220 -> 207, depth unchanged (298 vs 295, within scheduling noise). The compiled circuit with `cz_last` (final level of the R0 AND tree replaced by CZ between the last two nodes) saves 4 Toffoli layers and 8 T more (1436, total depth 278-346).
**Caveats / what would falsify it:** Qubit counts are the compiled circuits' peak distinct qubits for max-over-12-angles thresholds (copies depend on how many leaves have A_j != B_j; worst case m). Workspace reuse across the tree/reflection phases is exploited; a layout that forbids reuse would add the 2 m-ish qubits of the reflection tree. Not checked against other fan-out schemes (e.g. measurement-based or ancilla-free).
