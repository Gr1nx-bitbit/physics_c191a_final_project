---
id: E204
title: explicit gate-list counts vs resource_model at eps = 1e-3, 1e-10, 1e-20, 1e-100: T-count and Toffoli count are upper bounds, qubits conservative for paper, Clifford constant 36 is fine (+-5-20% depth)
status: verified
track: A
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam && ../../.venv/bin/python counts.py 3 10 20 100 > counts_out.txt   (counts_out.txt holds eps 3, 20, 100; eps 10 printed to the terminal, same code)
supersedes: none
---
**Claim:** Re-derive resource_model counts from explicit gate lists (ASAP depth, T/Toffoli counts, peak live qubits with workspace reuse) rather than formulas; each variant at the m the model picks for that eps.
**Method:** counts.py builds the circuits for three threshold sets per variant (trial 0: worst case = all-ones thresholds, or (A,B) = (Q-1,0) so every leaf is non-Clifford; two random) and prints model and built counts side by side.
**Result (eps = 1e-10; model vs built worst/random; Gidney depth includes the feed-forward dependency):**
| variant | Toffolis | Toffoli depth | T-count | T-depth | total depth | qubits |
|---|---|---|---|---|---|---|
| paper as written, std | 4684 vs 2596/2044/2188 | 456 vs 276 | 32788 vs 18172/14308/15316 | 1368 vs 828 | 5052 vs 3246 | 300 vs 189/154/163 |
| paper all fixes, std | 1360 vs 1252/1012/1000 | 60 vs 60 | 9520 vs 8764/7084/7000 | 180 vs 180 | 732 vs 768/762/768 | 556 vs 520/381/375 |
| paper all fixes, Gidney | 1360 vs 1252/1042/1048 | 60 vs 60 | 2720 vs 2504/2084/2096 | 60 vs 35 | 492 vs 462/455/462 | 556 vs 520/395/401 |
| one comparator, std | 758 vs 722/602/584 | 66 vs 66 | 5306 vs 5054/4214/4088 | 198 vs 198 | 834 vs 797/789/797 | 209 vs 231/201/194 |
| one comparator, Gidney | 758 vs 722/566/608 | 66 vs 66 (60 at random) | 1516 vs 1444/1132/1216 | 66 vs 38/35/38 | 570 vs 457/427/443 | 209 vs 231/187/202 |
Built/model total depth of the optimized circuits: paper Gidney 0.91-0.98, paper std 1.03-1.07, one-comparator Gidney 0.72-0.81, one-comparator std 0.93-0.96, as written (std) 0.62-0.68, over eps = 1e-3 .. 1e-100 (worst-case-threshold row of counts_out.txt), so the Clifford constant 36 and the 11/3 per-layer constants are accurate to about 5% for std and 2-9% pessimistic for the paper Gidney circuit, 20-28% pessimistic for the Gidney one-comparator (leafcost.py: beta fan-out plus the leaf Toffoli layer add only 52-58 total depth and +6 Toffoli layers to the one-comparator circuit). Toffoli counts: the model is the structural worst case (agrees with E102: equal at the one-comparator worst case within 5% here because I also drop the unused root E and spine E); the as-written paper count in the model (4684) charges padded constant leaves, a literal gate list with constant folding has 2044-2596, so the REPORT's "9.4k T as written" is 1.8x high (5.2k Gidney at m = 38). Qubits: the model is conservative for the paper circuit by 7-30% but the one-comparator model (209) is 3-10% low at the worst case (231 at m = 35, beta copies, as E104 found).
**Caveats / what would falsify it:** Peak live qubits depend on the allocation/reuse policy (reuse of freed workspace by the reflection tree is on). Random thresholds are random integers, not rounding of a real angle. Depth is ASAP in program order with unlimited parallelism and no connectivity.
