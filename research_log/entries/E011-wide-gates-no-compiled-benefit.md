---
id: E011
title: wide gates no compiled benefit
status: modelled
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python wide_gates.py
supersedes: none
---
**Claim:** Lemma 4's constant-depth wide-gate comparator needs ~m^(1+1/(2^k-1)) workspace and, once each b-control Toffoli is compiled to an AND tree, has the same T-depth as the binary tree (48 vs 48 at m=35, k<=3).
**Method:** Per-level layer counts and AND-tree depth.
**Caveats / what would falsify it:** Crude T-depth formula; uses Gidney AND depths; wide-gate hardware cost not modelled.
