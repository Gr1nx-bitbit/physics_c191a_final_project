---
id: E250
title: E502 four-type circuit survives an independent gate-level simulation (all registers incl. comparator workspace) and a dense operator-norm check
status: verified
track: A
author: red-team-verifier (wave 3)
date: 2026-11-21
evidence: cd track_a/redteam3 && ../../.venv/bin/python gatesim.py 4 && ../../.venv/bin/python dense_check.py && ../../.venv/bin/python adversarial_gate.py
supersedes: none
---
**Claim tested (E502 a, targets 1 and 4):** the block of W = H SELECT H is diag(conj z, z), z = (1/2Q) sum_j n_j w^j with n_j = Q/2 - M_j (equivalently block = (1/4) sum_j c_j U_j, c_j = 1 - 2 M_j/Q), and ||Amp(W) V0 + V0 Rz(theta)|| = sqrt(2 - 2 alpha(|z|) cos(arg z - theta/2)), alpha(r) = 3r - 4r^3 (so the OAA step is valid for any z, not only |z| = 1/2).
**Method:** written from the E502/E006 text only, before reading any prover code. gatesim.py: dense state-vector simulation with ALL qubits (sys, 2 branch qubits, m address qubits, a threshold register loaded from beta by Toffolis with X-conjugation, a borrow-chain comparator x < t on m+1 bits so M_j = Q is allowed, flag Z, exact uncompute, then T^dag(b0) CS(b0,sys) S^dag(b1) CZ(b1,sys), Hadamards). Amp = W R0 W^dag R0 W with R0 = I - 2|beta=0,x=0><.|. The operator norm is taken directly (SVD of (Amp V0 + V0 Rz)), not from the closed form. dense_check.py: reduced dense (beta,x,sys) simulation for m = 3..7 from the physical phase gates, at the optimal weights found by my own exhaustive search (E251).
**Result:** m = 2,3,4 with random thresholds incl. (Q,0,Q,0) and (0,Q,Q/2,Q/3) and theta in {random, 0, pi}: max |block - diag(conj z, z)| = 3.6e-16; max |sim error - closed form| = 2.9e-15; workspace leakage exactly 0.0. At the optimal vectors: dense m = 3..7 and gate level m = 3,4,5 (qubits 15, 18, 21) agree with the exhaustive optimum to <= 2.8e-16. Adversarial thetas at gate level (m = 4: theta = 0, 0.002, pi/2, pi, 2pi, 3pi/2, 2*0.7726 (worst); m = 5: 0, pi/4, pi, 2pi, 2*0.5582 worst): gate-level E*4^m equals brute-force (all (Q+1)^4 vectors) E*4^m to 5 digits (e.g. m=4 worst 4.29597; theta = 0 gives 2.78236 at m = 4 and 1.63133 at m = 5, i.e. identity/Clifford angles are NOT exact). The sign convention is Amp V0 + V0 Rz (the other sign gives error ~ sqrt(2)Q-ish, i.e. wrong). Controlled-phase bookkeeping: T^dag(b0) CS(b0,sys) = T(sys) T^dag(b0 xor sys) (2 T, not 4).
**Result summary:** E502 (a), the block normalisation, and the alpha(r) OAA formula SURVIVE.
**Caveats:** gate-level only m <= 5 (21 qubits); larger m uses the reduced dense model plus the comparator truth table (the comparator is a plain ripple chain here, not the Lemma-3 tree of the compiled circuit; the tree is checked in E800/E100, not here). The measurement-based AND uncompute is not simulated here.
