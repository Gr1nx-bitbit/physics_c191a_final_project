---
id: E220
title: exact continuum sup of E*2^m is 2 (single comparator) and 2*sqrt2 (even-sum lattice)
status: verified
track: A
author: red-team-verifier (err-const fork)
date: 2026-11-21
evidence: cd track_a/redteam/err_const && ../../../.venv/bin/python continuum.py   (needs sympy: uv pip install sympy)
supersedes: none
---
**Claim:** The expansion E^2 ~ 4 tau^2 + 12 Delta^2 is right, and the m->infinity sup over theta of E*2^m is exactly 2 for the single-comparator lattice Z^2/Q and exactly 2*sqrt2 = 2.8284 for the paper's even-sum lattice. The ledger values 1.95 (E006) and 2.8 (E005) are therefore below the true suprema.
**Method:** (i) sympy series of 2-2*alpha(1/2+Delta)*cos(atan(tau/r)) gives 4 s^2 (tau^2 + 3 Delta^2), confirmed. (ii) In units of 1/Q, E*Q = sqrt(4 u_tau^2 + 12 u_rad^2) for a lattice point at displacement u; the sup over torus offset of the min is the covering radius of the lattice D R_t L (D = diag(2, 2 sqrt3)), computed as the circumradius of the acute Delaunay triangle of the Gauss-reduced basis, then maximised over direction t (grid of 200001 on [0, pi/2] + bounded refine).
**Result:** single: sup_t = 2.0000000000 at t = 0 mod pi/2 (rectangular lattice 2 x 2sqrt3, circumradius sqrt(1+3)); minimum over t is 1.6330 (t=45 deg). even: sup_t = 2.8284271247 = sqrt2 * 2 at t = 45 deg mod 90 deg; min 2.3094. The even lattice is sqrt2 * (Z^2 rotated 45 deg), so sup_even = sqrt2 * sup_single exactly. Single covering radius vs t: 1.9983 (0.1 deg), 1.9914 (0.5), 1.9829 (1), 1.9209 (5), 1.8561 (10), 1.7573 (20).
**Caveats / what would falsify it:** Continuum limit only; finite-m corrections are O(1/sqrt(Q)) (single, worst direction t=0 needs t >= sqrt(2/Q) for the radial offset to reach 1/2) and are checked in E221. Worst angles: single theta = 0 mod 2pi (and pi) small offsets; even theta = pi/2 mod pi. The constants 2.05 / 2.85 used in resource_model.address_bits are >= these suprema (margins 2.5% / 0.8%).
