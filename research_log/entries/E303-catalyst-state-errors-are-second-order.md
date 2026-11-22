---
id: E303
title: Errors in a gradient/eigenstate catalyst enter the data channel at second order; padding error is 2^-b not 2^(-b/2)
status: verified
track: A
author: baseline-builder
date: 2026-11-21
evidence: cd track_a/baselines && ../../.venv/bin/python phase_gradient.py 3 | grep budget ; ../../.venv/bin/python kl.py | grep -A8 "padded-component"
supersedes: none
---
**Claim:** If the catalyst psi' = a psi + Delta_perp (psi an exact eigenstate of the unitary U^d, Delta_perp orthogonal to psi), the coherence multiplier of the data qubit is lam = <psi'|U^d|psi'> = |a|^2 lam0 + <Delta_perp|U^d|Delta_perp>, so |lam - lam0| <= 2 ||Delta_perp||^2 -- quadratic in the catalyst error, provided the catalyst is not reused coherently/uncomputed against. Paper's Theorem 11 charges ||Delta|| (first order) because it uncomputes the factory and compares pure states.
**Method / Result (numerical, kl.py and phase_gradient.py):** (i) Kim-Laakkonen catalyst prepared exactly as in Section 5 (pi|chi_b>): squared overlap with psi_1 is 1-2^-b exactly for b=3..10, leftover all on |0..0>. The resulting data-channel error max_d |lam-lam0|/2 = 6.2e-2, 1.56e-2, 3.90e-3, 9.76e-4 for b=4,6,8,10 = 2^-b (not 2^(-b/2) = 0.25 .. 0.031). (ii) b=8 with every one of the 8 phase-factor rotations carrying a worst-sign angle error of op-norm 1e-3: worst channel error 3.91e-3 vs 3.90e-3 from padding alone (first-order bound b*eta would be 8e-3). (iii) phase gradient, b=8, eta=1e-3: worst ratio (|lam-lam0|/2)/(b eta) = 4.9e-4; b=12, eta=1e-5: 5.6e-6.
**Consequences:** (a) kl_model.py's "tight" variant uses b = min b: 2 sin(pi/(4N)) + 4*2^-b <= eps with eta = 2^(-b/2)/b, giving b = 36 at 1e-10 instead of the Theorem-11 constants' b = 74 (2^b >= 128/delta^2). (b) The gradient-state budget in E302 (eps/2 over b-3 rotations) is very conservative; sqrt(eps)-scale per-rotation precision would suffice for a single use. Only affects the one-time prep (a few thousand T), not per-rotation cost.
**Caveats / what would falsify it:** Channel error is measured as |lam-lam0|/2 (operator-norm-up-to-phase proxy), not a diamond-norm computation. Valid for a single use or for reuse where the catalyst is returned in a state whose Delta_perp does not grow; many-rotation accumulation was not analysed. The identity lam = ... is exact algebra; the numerics only confirm the implementation.
