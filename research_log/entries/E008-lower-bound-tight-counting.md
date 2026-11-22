---
id: E008
title: lower bound tight counting
status: conjectured
track: B
author: lead
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python lower_bound.py
supersedes: none
---
**Claim:** With explicit constants over {H,T,CNOT}: paper's counting forces depth>=3 at 1e-10; my tighter per-layer count plus packing N>=pi/arcsin(eps) forces >=4 at 1e-10, >=5 at 1e-20, >=6 at 1e-100.
**Method:** B_d = sum_l 2^l log2(1+g1+2(2^l+1)) + log2(2^d+1) bits of cone circuits.
**Caveats / what would falsify it:** The tight counting argument is my own derivation and has not been checked by anyone else; independent review wanted.
