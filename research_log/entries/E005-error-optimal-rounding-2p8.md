---
id: E005
title: error optimal rounding 2p8
status: verified
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python explore_rounding.py
supersedes: none
---
**Claim:** Choosing the n_j that minimize the exact error gives sup_theta E*2^m ~ 2.8 (m=4..20) vs 14.1 certified by the paper's proof: ~2.3 fewer address bits (m=35 vs 38 at 1e-10).
**Method:** Grid search over lattice neighbours of target, 20-40k thetas.
**Caveats / what would falsify it:** Empirical sup over a theta grid, not a proof. Float cancellation at m>=30.
