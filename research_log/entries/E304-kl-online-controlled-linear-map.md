---
id: E304
title: Kim-Laakkonen online step (controlled C^d on the catalyst) built: 4b T, T-depth 2, verified incl. measurement fix-ups
status: verified
track: A
author: baseline-builder
date: 2026-11-21
evidence: cd track_a/baselines && ../../.venv/bin/python kl.py | sed -n '1,/(c)/p'
supersedes: none
---
**Claim:** Applying P(2 pi d/N), N=2^b-1, to a data qubit c with catalyst |psi_1> costs b Gidney ANDs: T-count 4b, T-depth 2 (constant), 3b qubits (c + b-1 control copies + b catalyst + b AND targets), no catalyst-size-dependent depth beyond Clifford CNOT layers. At eps=1e-10 (tight b=36): 108 qubits, T 144, T-depth 2, total depth 49 (built circuit, dense A=C^d; 555 CNOTs in the update).
**Method:** Own single-pass construction of the in-place controlled map |c>|x> -> |c>|A^c x>, A=C^d: fan-out c to b copies (CNOT tree), p_j = AND(c_j,x_j), x <- x xor (A xor I)p (Latin-square CNOT schedule, depth b), measure p in the X basis, apply (-1)^{c (s.x')} with s = sum_j m_j row_j(A^-1) via a log-depth parity tree + CZ. Key identity checked exhaustively: p_j = c (A^-1 x')_j after the update, which is why the fix-up needs only the current state. Verification: (a) catalyst is an eigenstate of U|z>=|Cz>, controlled-U^d gives diag(1,w^d) and returns the catalyst, b=3..8 (state vector); (b) exhaustive classical check of x'=A^c x and the identity above, b=3..8, 6 random d each (primitive polynomials found by search); (c) full state-vector simulation with the real AND gadget, ALL 2^b measurement-outcome branches with the combined CZ fix-up, random input superposition, b=3 and 4: every branch returns exactly the ideal state (phase included), probability 2^-b each.
Costs vs b (built): b=13: 39 qubits, T 52, depth 32; b=23: 69, 92, 38; b=36: 108, 144, 49; b=53: 159, 212, 58; b=103: 309, 412, 96; b=207: 621, 828, 149.
**Caveats / what would falsify it:** The paper takes the constant-depth map from KL25 Thm 3 / its Lemma 11 (Fan-Out based); I did not implement those, so depth here is O(b) CNOT layers (Latin schedule) plus log terms, T-depth is constant either way. For b>8 only the cost model of the same circuit is used (structure identical, matrix dense). Classical feed-forward latency ignored. Worst-case fix-up block (all outcomes 1) is what is scheduled.
