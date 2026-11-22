---
id: E012
title: gridsynth baseline fit
status: verified
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python baseline_gridsynth.py 12
supersedes: none
---
**Claim:** pygridsynth on random angles: T-count = 3.024*log2(1/eps)+2.74, word length (total depth on one wire) = 7.54*log2(1/eps)+14.7, eps=1e-2..1e-40.
**Method:** 12 random angles per eps.
**Caveats / what would falsify it:** pygridsynth eps is operator norm up to global phase; our circuit fixes the phase. Word length may overstate depth (Clifford merging).
