---
id: E300
title: Gidney temporary-AND ripple-carry adder built as a gate list and verified (T = 4(n-1))
status: verified
track: A
author: baseline-builder
date: 2026-11-21
evidence: cd track_a/baselines && ../../.venv/bin/python adders.py 9   (ripple section); gates.py has the simulators/scheduler
supersedes: none
---
**Claim:** In-place B <- A+B mod 2^n with n-1 clean carry ancillas, n-1 Gidney ANDs (4 T each, compute) and n-1 measurement uncomputes (0 T): T-count 4(n-1) exactly, Toffoli depth n-1.
**Method:** Built from Gidney's 2018 description (my own gate list, not copied). Checks: (1) exhaustive classical simulation over all 2^(2n) inputs for n=1..9: B=A+B mod 2^n, A unchanged, ancillas 0. (2) gates.classify(): every Toffoli is legally a temporary AND (target identically 0) or its measurement uncompute (target identically equals c1&c2). Exhaustive for n<=9, 65k random samples above that. (3) Full state-vector simulation at n=3 with the real 13-gate AND gadget (H,T,CNOT,Tdg,S), both measurement outcomes per uncompute, classically controlled CZ fix-ups, random input superposition: ideal state recovered exactly (overlap 1). Negative control: dropping the fix-ups makes it fail.
**Result (scheduled with resource_model's gate costs, AND = 11 layers/T-depth 2, uncompute = 3 layers):**
n=12: T 44, T-depth 22, depth 206. n=22: T 84, 42, 396. n=35: T 136, T-depth 68, depth 643. n=52: T 204, 102, 966. n=102: T 404, 202, 1916. Total depth ~ 18.9 n. If the data-independent T|+> preparation inside each AND is hoisted (magic state supplied), T-depth halves (n=35: 34).
**Caveats / what would falsify it:** Measurement feed-forward latency ignored (uncompute depth 3 is an assumption inherited from E001's model). T-depth 2 per AND is the model's conservative convention. Matches Gidney's published 4(n-1) T count (cited, and reproduced here by the built circuit).
