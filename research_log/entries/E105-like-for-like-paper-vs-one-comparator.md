---
id: E105
title: Like-for-like at equal m: one-comparator circuit uses 1.7x fewer T and 2x fewer qubits than the paper's 3-comparator circuit with the same optimisations, depth about equal
status: verified
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 && ../../.venv/bin/python summary.py   (out_summary.txt, last block)
supersedes: none
---
**Claim:** Both circuits compiled with the same tools, Gidney AND/measurement uncompute, fast merge, spine pruning, trees kept alive across SELECT (`paper_best`, `one_tree_best`), at m = 35 (the one-comparator's eps ~ 1e-10 address width; the paper's own m is 38, but m is held equal here so only the construction differs):

| | qubits | T-count (struct. worst) | T-depth (hoist - no hoist) | total depth (hoist - no hoist) | Toffoli layers |
|---|---|---|---|---|---|
| paper as written (sequential, no optimisation) | 158 | 5144 | 147-276 | 1335-1661 | 276 |
| paper, all optimisations | 410 | 2492 | 31-60 | 331-406 | 60 |
| one comparator | 207 | 1444 | 30-58 | 298-368 | 66 |
| one comparator + cz_last | 207 | 1436 | 28-54 | 278-346 | 62 |

So the single comparator beats the optimised paper circuit by 1.73x in T-count and 2.0x in qubits at about 10% lower total depth, the same T-depth, and only +6 Toffoli layers (leaf layer + reflection on m+1 bits). The gain is in space and gate count, not depth, because the paper circuit's three trees already run in parallel. Against the paper as written the one-comparator circuit is 3.6x fewer T, 4.5x less depth, but the as-written circuit uses 24% fewer qubits (shared workspace). At the paper's own m = 38 (its proof constant 5 delta) the as-written paper circuit is 5600 T (worst case), 1327-1656 depth, 169 qubits.
**Method:** E100/E101 circuits; counts as in E102/E103. T-count is the structural worst case over thresholds (E102), depth is max over 12 random angles.
**Result / interpretation:** With the tight error constants (E005: 2.8 for the paper's lattice, E006: 1.95 here) both circuits need m = 35 at eps = 1e-10 (ceil log2(2.85e10) = ceil log2(2.05e10) = 35), so the equal-m table is also the equal-eps table at 1e-10.
**Caveats / what would falsify it:** Same-m comparison deliberately ignores the half-bit rounding advantage. Hoisted/no-hoist spread (20%) is larger than the one-comparator vs paper depth gap, so the depth equality is only meaningful as "not worse". The paper circuit with 3 parallel trees has 3x the tree qubits; a variant that runs paper trees sequentially (`seq`) trades that for 4.5x depth.
