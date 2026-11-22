---
id: E205
title: gridsynth baseline: achieved error is 0.45-0.49 of the requested eps; word length counts global-phase W gates; Clifford-merged depth is about 2.0 T
status: verified
track: A
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam && ../../.venv/bin/python gs_check.py
supersedes: none
---
**Claim:** E012's baseline (T = 3.024 log2(1/eps) + 2.74, depth = word length = 7.54 log2(1/eps) + 14.7 with eps the requested precision) is what resource_model.gridsynth uses in every crossover. Three things are off by constant factors.
**Method:** gs_check.py runs pygridsynth on 6 random angles for eps = 1e-3, 1e-6, 1e-10, 1e-20, 1e-40, multiplies the returned word out in mpmath (120 digits, both word orders tried) and measures the operator-norm distance to Rz(theta) with the global phase fixed and up to a global phase, plus counts letters.
**Result:** achieved error / requested eps = 0.49, 0.49, 0.48, 0.45, 0.48 (max over 6 angles), the same with the phase fixed (gridsynth emits W gates so its phase is exact: the "construction fixes the phase, gridsynth does not" caveat in REPORT is moot). T-count 32.0, 61.7, 101.7, 204.7, 403.7. Word length with W 85.8, 163.5, 258.7, 517.7, 1015.8; without W 82.5, 159.0, 256.8, 514.8, 1012.0; depth if each maximal run of consecutive Clifford letters is one layer (any single-qubit Clifford is one native gate): 65.0, 124.3, 204.3, 410.2, 808.3, i.e. depth = 2.0 T (vs 2.5 T for the letter count the model uses). So at equal achieved error gridsynth needs 1 bit less than requested (about 3 T fewer) and 20% fewer layers than the model's depth: the baseline in E012/crossover.py is conservative against gridsynth by about 20% in depth and 3 T in T-count.
**Caveats / what would falsify it:** Six angles per eps; the 0.45-0.49 factor may be an artifact of pygridsynth's internal normalisation (it could be using eps for a different norm) but the measured quantity is the operator norm I computed. Effect on crossovers is small (E206): 1-3 decades in total depth, none in qualitative conclusions.
