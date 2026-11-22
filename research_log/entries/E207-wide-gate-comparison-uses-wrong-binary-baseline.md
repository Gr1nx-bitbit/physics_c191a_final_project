---
id: E207
title: E011's "binary tree T-depth 48 = compiled wide-gate T-depth 48" compares against an inflated baseline (7 measured); the no-benefit conclusion is not established
status: inconclusive
track: A
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam && ../../.venv/bin/python wide_check.py
supersedes: none
---
**Claim tested (E011, REPORT result D):** compiling each b-control Toffoli of Lemma 4's constant-depth comparator to a log2(b)-deep AND tree gives compiled T-depth equal to the binary tree's (48 vs 48 at m = 35, k <= 3), so wide gates give "no compiled benefit".
**Method:** built the binary clean comparator (forward tree, copy root, reverse tree) as an explicit Gidney gate list with my builder (build_tree + inverse), ASAP T-depth; compared with wide_gates.binary(m) and wide_gates.wide(m,k)['t_depth'].
**Result:** pipelined binary clean comparator T-depth 7 (m = 35), 8 (m = 100), 10 (m = 335); wide_gates.binary gives 48, 56, 72 (it charges 2 Toffoli layers per level, T-depth 2 each, and counts the sweep twice although the uncompute has T-depth 0, see E201/E202). wide_gates.wide gives 48/48/48 (m = 35), 56/64/56, 72/72/80 for k = 1,2,3 under the same inflated rules. The equality 48 = 48 is an artifact of using the same crude per-level factor on both sides; with the measured baseline the binary tree has T-depth 7 and the wide-gate compile needs at least sum_i ceil(log2 b_i) >= log2 m' = ell AND layers per sweep even if its E and L layers pipeline perfectly (they are not shown to), i.e. no better than 7-10 either. So the direction (no benefit) is plausible but the quantitative claim and its stated equality are unsupported.
**Caveats / what would falsify it:** I did not build the Lemma 4 comparator (Fan-Out, clause bits, b-control Toffolis) as a gate list; that would be needed to settle it. Status inconclusive for that reason.
