---
id: E223
title: address bits implied by the true suprema; model margins 2.05/2.85 survive, claimed 1.95/2.8 would under-provision
status: verified
track: A
author: red-team-verifier (err-const fork)
date: 2026-11-21
evidence: cd track_a/redteam/err_const && ../../../.venv/bin/python bits.py   (reads finite_m_full.log from E221)
supersedes: none
---
**Claim:** Using m = ceil(log2(c/eps)): the model constants (2.05, 2.85) give a sufficient m for every eps = 10^-k, k = 1..300, but the stated sups (1.95, 2.8) would give an insufficient m in some decades.
**Method:** m for c = 1.95 / 2.05 / 2.0 (single) and 2.8 / 2.85 / 2sqrt2 (even); an m is insufficient if the measured c(m) (E221 lower bounds for m<=30; 1.9999 / 2.8225 for m>30 from E222) exceeds 2^m eps.
**Result:** m at eps = 1e-3/1e-6/1e-10/1e-15/1e-20/1e-100: single 11/21/35/51/68/334 for c=2.0 (and for 1.95; 2.05 differs only at 1e-3: 12); even 12/22/35/52/68/334 for all three even constants; paper proof (14.14) 14/24/38/54/71/337, so the saving is 3 bits (even) / 3 bits (single) at 1e-10 against the proof, unchanged from the ledger. Across k = 1..300: c=1.95 yields an insufficient m for 11 values of k (e.g. 1e-28 gets m=94 but needs 95), c=2.8 for 2 (k=14, 160), while 2.05 and 2.85 give 0 insufficient and 10-11 / 2 over-provisioned by one bit.
**Caveats / what would falsify it:** Operator-norm error against the exact-phase target only. Sufficiency of 2.05 / 2.85 relies on c(m) <= 2 / 2.83 for all m, which is empirical. Headline resource numbers (m=35 at 1e-10, 209 qubits, etc.) do not change.
