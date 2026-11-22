---
id: E301
title: Draper-Kutin-Rains-Svore in-place carry-lookahead adder built; Toffoli/ancilla counts equal the paper's formulas
status: verified
track: A
author: baseline-builder
date: 2026-11-21
evidence: cd track_a/baselines && ../../.venv/bin/python adders.py 9
supersedes: none
---
**Claim:** The log-depth in-place adder (quant-ph/0406142, Sec. 3, 4.2, 5.1; mod 2^n variant) implemented from the paper's step lists is functionally correct and has exactly the published Toffoli count 10n-6w(n-1)-6floor(log(n-1))-12 and ancilla count 2n-2-w(n-1)-floor(log(n-1)).
**Method:** Implemented the P/G/C/P^-1 rounds and the 10-step in-place procedure (the index ranges for the C-rounds are my reading of the garbled PDF text; the exhaustive test confirms them). Exhaustive classical check n=2..9 (all 2^(2n) inputs, ancillas clean). Built counts equal the paper formulas for every n=2..9 (e.g. n=9: 54 Toffolis, 12 ancillas) and for n=12,22,35,52,102 (72,166,296,454,948 Toffolis; 16,35,61,93,192 ancillas).
AND-substitution: step-1 and P-round Toffolis target fresh zeros (-> Gidney AND, 4 T), their mirror images (P^-1 rounds, step 9, and the P-/P^-1-rounds inside the reversed circuit of step 7) are measurement uncomputes (0 T); the G/C-round Toffolis XOR into occupied cells and stay 7-T Toffolis. These tags are made structurally in dkrs_adder() and asserted equal to the exhaustive classify() output for n<=9.
**Result (scheduled):** n=35: 296 Toffolis -> T-count 2072 (all 7T) or 1192 (AND-optimised); T-depth 72 (std7 3/layer) or 60 (AND 2/layer; 21 if AND T-depth 1); total depth 246; 61 ancillas. n=102: T 6636 / 3806, T-depth 90 / 78, depth 312. T-depth grows like 2 log n (n=12: 36, 35: 60, 102: 78 with AND-opt).
**Caveats / what would falsify it:** Not the cheapest log-depth adder known (Gidney-style AND conversions of the G/C rounds, or Takahashi-Kunihiro variants, could cut T further) -- this is the published DKRS circuit with the obvious AND substitution only. The paper's depth formula counts Toffoli slices; I report gate-level scheduled depth instead. Feed-forward latency ignored.
