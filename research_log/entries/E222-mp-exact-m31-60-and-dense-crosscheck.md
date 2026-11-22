---
id: E222
title: mpmath-exact search m=31..60 and dense-simulation cross-check of the error closed form
status: verified
track: A
author: red-team-verifier (err-const fork)
date: 2026-11-21
evidence: cd track_a/redteam/err_const && ../../../.venv/bin/python mp_search.py   (~2 min; log mp_search.log);  PYTHONDONTWRITEBYTECODE=1 ../../../.venv/bin/python dense_check.py
supersedes: none
---
**Claim:** (a) The float64 implementation agrees with the direct definition E = sqrt(2 - 2 alpha(|z|) cos(arg z - t)) at 150-digit precision; (b) for m = 31, 32, 36, 40, 48, 60 the sup is still below the continuum value and approaches it; (c) the closed form agrees with the dense simulation of Amp(W) at adversarial thetas.
**Method:** (a) 64 random (lattice, m in {6,12,20,30}, theta). (b) mp dps 150; scan thetas with a cheap surrogate on exact offsets (single: t near sqrt(4(k+1/2)/Q), k<3, +-3/Q window; even: t = pi/4 +- 0.004), polish at scales 4/Q/6^j, then evaluate the exact E over candidate radius 4 in mpmath. (c) dense_check.py imports track_a/single_comparator.dense_error and verify_block.full_amp_error (read-only), at m=5,6,7: hill-climb maximisers, theta = 0, 1e-3, pi, 2pi, 3pi-1e-3, 4pi-1e-3, random.
**Result:** (a) max relative difference 3.2e-8 (float64 error at m=30). (b) single: m=31 1.999950, 32 1.999962, 36 1.999994, 40 1.999998, 48 2.000000, 60 2.000000 (never > 2); even: 2.82578, 2.82296, 2.82628, 2.82677, 2.82619, 2.82573 (never > 2.8284; the even search is weaker, deficit ~0.002). (c) 48 comparisons, max |dense - closed form| = 1.3e-15; this includes theta = 0, pi, 2pi where thresholds saturate at 0 or Q.
**Caveats / what would falsify it:** m <= 7 for the dense check. The even-lattice mp search is a lower bound only (0.002 below the limit), so it cannot rule out a tiny excess over 2.8284 at some m.
