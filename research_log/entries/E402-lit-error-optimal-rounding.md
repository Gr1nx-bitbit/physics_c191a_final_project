---
id: E402
title: literature check (b2) error-optimal rounding of the dyadic block against the exact OAA error
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: track_a/lit/NOTES.md; helpers track_a/lit/{ax.sh,oa.sh}. "verified" = literature-search-negative only. Numerical content is E004/E005.
supersedes: none
---
**Claim:** Not found. Choosing the integers n_j to minimise the exact post-OAA error E(z) (anisotropic: E^2 ~ 4 tau^2 + 12 Delta^2 near r=1/2) instead of Euclidean distance, giving sup E*2^m ~ 2.8 (4-interval) or ~1.95 (single comparator), about 2.3 fewer address bits than the proof's 14.1/2^m, is not in any paper I found. It is a modest observation about constants, not a new technique, and it is empirical (E005 says so).
**Method:** Queries: "robust oblivious amplitude amplification error bound"; "Exponential improvement in precision for simulating sparse Hamiltonians"; "oblivious amplitude amplification single-qubit rotation synthesis"; "rotation synthesis linear combination of unitaries comparator block encoding"; arXiv ti/abs combinations of oblivious amplitude amplification with rotation/Clifford. Read the OAA robustness statements in arXiv:1501.01715 Lemma 6, arXiv:1806.01838 Thm 28, and Vasconcelos Lemma 5.
**Result:** All known robust-OAA results state a linear bound in the block error delta measured in a metric chosen for the proof (O(delta); 2n*eps with sin(pi/2n) normalisation in GSLW Thm 28; sqrt(13) delta in Vasconcelos Lemma 5). None picks the block to minimise the post-amplification error. Related but different: Yoder-Low-Chuang fixed-point amplitude amplification (not searched in detail; it changes the amplification polynomial, not the rounding). For the dyadic grid, the paper (Sec. 3.1) rounds by largest remainder (Euclidean).
Caution for how to state it: the 14.1 number is the constant the PROOF certifies (eps = 5 delta, delta = 2 sqrt2/2^m). The paper's own rounding already achieves about 1.4/2^m in the BLOCK error (REPORT, note under A), so the honest comparison is "proof-certified 14.1 vs achievable 2.8 (or 1.95)", and the saving is in the proof constant and in realised error, not necessarily a change to the paper's circuit.
**Caveats / what would falsify it:** Same limits as E400. The 2.8 and 1.95 are empirical suprema (E005, E006), not proofs; a published covering-radius argument for Z^2 or the even-sum lattice would only strengthen, not contradict, this. A paper on "optimal lattice rounding for dyadic LCU coefficients" or "quantisation of LCU coefficients" could exist under terms I did not try (e.g. "coefficient quantization", "dyadic LCU", "discretized amplitudes"); I did not run those queries.
