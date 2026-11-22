---
id: E221
title: finite-m sup of E*2^m exceeds the claimed 1.95 and 2.8 for m >= 10 (single) and m >= 8 (even)
status: refuted
track: A
author: red-team-verifier (err-const fork)
date: 2026-11-21
evidence: cd track_a/redteam/err_const && ../../../.venv/bin/python finite_m.py > finite_m_full.log   (about 15 min; `finite_m.py quick` ~80 s); log kept in finite_m_full.log
supersedes: partially E005, E006 (the constants 2.8 and 1.95; their closed forms and verification stand)
---
**Claim (refuted):** sup_theta E*2^m = 2.8 (paper lattice, error-optimal rounding, E005) and 1.95 (single comparator, E006). True: both are exceeded, and the sups approach 2.0 and 2.828 (E220).
**Method:** independent implementation (does not import explore_rounding.py or single_comparator.py): exact integer r^2-1/4, stable 1-alpha = Delta^2(6+4 Delta), candidate radius 4 (original 3), clamping A,B in [0,Q] for single and |a|+|b|<=Q, a=b mod 2 for even. For each m=3..30 (all m, odd and even): 100k random thetas on [0,4pi), 20001-point grids of width +-3*sqrt(8/Q) around theta = 0, pi, 2pi, 3pi (saturation/boundary), 300k random thetas concentrated near the continuum maximisers, then 20 rounds of population hill-climb on theta with step 1/Q halving each round. These are lower bounds on the sup.
**Result:** single, best found E*2^m: m=8 1.912, m=9 1.918, m=10 1.9559 (first > 1.95), m=12 1.978, m=14 1.9889, m=16 1.9921, m=20 1.9983, m=24 1.99966, m=29 1.99976, m=30 1.9994; attained at theta near 0 / pi / 2pi (thetas 0.0004..0.002, 3.14, 6.28), as predicted by E220. even: m=8 2.8052 (first > 2.8), m=10 2.7537, m=14 2.8173, m=18 2.8243, m=24 2.8274, m=28 2.8280, m=30 2.8257; attained at theta ~ pi/2 and 3pi/2 mod 2pi (t ~ 45 deg). No finite m exceeds the continuum suprema 2.0 / 2.8284 (any m in 3..30, and 31..60 in E222). The original E006 grid (8000 thetas, step 7.9e-4) aliases against the offset period 4/(Q sin t) = 2.4e-4 at m=14 so it misses the maxima; E005's 20-40k thetas at m=20 miss the 1e-3-wide window.
**Caveats / what would falsify it:** The sup is a max over a search, so true sups are >= the numbers above; "no m exceeds the continuum value" is empirical (no proof of c(m) <= 2 for every finite m). The 1.95 and 2.8 claims are off by 2.5% and 1%: harmless for the headline, but they were stated as sups.
