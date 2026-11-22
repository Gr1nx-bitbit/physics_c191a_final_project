---
id: E451
title: lit: Naito-Suzuki-Tokunaga (IEEE QCE 2025) LCU synthesis of Rz as positive-integer combination of I and iZ (abstract only; exact for rational tan(theta/2)); no higher-rank types found
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: OpenAlex W4416875304 (doi 10.1109/qce65121.2025.10432), abstract only; not on arXiv (arXiv API queries by title/authors/abstract terms returned nothing, 4 attempts); queries in track_a/lit/NOTES_E502.md. "verified" = literature-search result (abstract-level), not a math check.
supersedes: none
---
**Claim.** S. Naito, Y. Suzuki, Y. Tokunaga, "LCU-Based Synthesis of Rotation Gates for Fault-Tolerant Quantum Computing", 2025 IEEE International Conference on Quantum Computing and Engineering (QCE). Abstract (the only text I could read; IEEE paywalled): prepare the magic state for an arbitrary-angle Rz using the LCU framework "where the Rz gate is represented as a linear combination of I and iZ with positive integer coefficients"; for angles with rational tangent the protocol prepares the state with no approximation error; the number of Clifford+T gates is proportional to the number of ancilla qubits; the probabilistic behavior of magic-state preparation and injection is mitigated by parallelising and combining with other approximation methods.
**What it covers.** The rank-2 integer-coefficient LCU of {I, iZ} with exactness at rational tan(theta/2) (the same algebra as E006 / Corollary 1 of E450), with an emphasis on magic-state preparation (probabilistic, postselected/injected), not on a unitary depth-optimal block encoding plus OAA.
**What it does not (as far as the abstract shows).** No four-type or Z[omega] weights, no 4^(-m) error, no OAA, no comparator-depth analysis. I could not read the body, so I cannot exclude a remark about further Clifford types (e.g. S, T conjugates) in the paper; this is the single biggest hole in the search for E502.
**Caveats.** Abstract-level only. Not on arXiv as far as the arXiv API shows (searched titles, authors, abstract phrases "positive integer coefficients", "rational tangent", "zero-level distillation"); possible arXiv listing under a different title is not excluded. Cited_by_count in OpenAlex = 0, so no citer list to follow.
