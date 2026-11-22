---
id: E002
title: comparator bit level correct
status: verified
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python verify_comparator.py 8
supersedes: none
---
**Claim:** Lemma 3 tree comparator (padded and pruned) is correct and clean for all x, all M in [0,2^m), m<=8.
**Method:** Explicit reversible gate list on a bit vector, exhaustive.
**Caveats / what would falsify it:** Only Toffoli-layer count is checked; no Clifford+T compilation.
