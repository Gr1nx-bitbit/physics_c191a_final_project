---
id: E453
title: lit: phase-kickback / catalyst / phase-gradient constructions (KSV, Kim, Kim-Laakkonen, Gidney, Xu-Wang, Wu et al.) all get 1 bit of phase precision per register qubit; none uses LCU weights from Z[omega]
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: full text greps of arXiv:2506.15147, 2512.24982 (copies in /tmp/lit3, not kept); abstracts of 2606.27358, 2609.36574; E404/E405 for Gidney. KSV book not reachable. "verified" = literature check.
supersedes: none
---
**Claim.** Every phase-kickback style rotation synthesis I could read puts the target phase on a uniform or dyadic grid indexed by n register qubits, so the angle error is Theta(2^-n): 1 bit per qubit. None encodes the angle as a sum with algebraic-integer (Z[omega]) weights.
**Per paper (what each does / does not cover).**
- Kim, Catalytic z-rotations in constant T-depth, arXiv:2506.15147 (Quantum 2026-08-13): catalyst eigenstates of a Clifford circuit U with eigenphases omega~^k, omega~ = e^(2 pi i/(2^n - 1)) (grid of 2^n - 1 phases from n qubits), phase kickback by controlled-U powers, T-depth 3; universal catalyst needs poly(log 1/eps) qubits (O(log^2) in KL's summary). Grid phases, 1 bit/qubit. No LCU, no OAA.
- Kim and Laakkonen, Any Clifford+T circuit can be controlled with constant T-depth overhead, arXiv:2512.24982, Sec. 5.1: rotation to precision eps with T-depth exactly 1 and a universal catalyst of n = ceil(log2(8/eps)) qubits (grid spacing 2 pi/(2^n - 1) < eps). Again 1 bit/qubit (improves Kim's O(log^2) to O(log)). No LCU.
- Kitaev-Shen-Vyalyi, Classical and Quantum Computation (AMS 2002): cited by Vasconcelos (arXiv:2609.34659 Sec. 1.1) for an end-to-end polylog-depth phase-kickback construction, which Kim observed runs in O(loglog) depth. NOT read (book unreachable); the claim about KSV content rests on Vasconcelos's and Kim's descriptions. Eigenphase estimation with n bits gives error 2^-n by construction.
- Gidney, arXiv:1709.06648 (phase gradient): b-bit gradient state, rotation by one b-bit adder, error ~ pi 2^-b, ~4b T; 1 bit/qubit (E302/E405).
- Xu-Wang, Cultivating logical catalysts for fault-tolerant dyadic phase rotations, arXiv:2606.27358 (abstract only): exact dyadic phase gates Z^(2^-b) by kickback with an O(2^b)-qubit catalyst; not an approximation scheme in the 4^-m sense.
- Wu et al., Shared phase arithmetic for parallel quantum rotations, arXiv:2609.36574 (abstract only): b-bit phase resolution, parallel phase kickback on a phase-gradient state, 4(b-1) T per batch. 1 bit/qubit.
**Does anyone get 4^-m with m address qubits?** Not found. The exponent comparison to remember: Kim/KL/Gidney: eps ~ 2^-n with n qubits; Hindlycke-Larsson and Vasconcelos (rank 2): eps ~ 2^-m with m address qubits; E502 (rank 4): eps ~ 4^-m. I found no source claiming or implying a factor-2 improvement in bits per qubit, nor any lower bound that forbids it. Note the information accounting is not a contradiction: in E502 the 4 thresholds are classical, 4m classical bits specify the weights, whereas the m address qubits carry no angle information; the register is a uniform superposition. (My own remark, not from a source.)
**Caveats.** Absence in title/abstract searches (arXiv API, OpenAlex) plus full-text greps of five papers; KSV not read; Naito et al. body not read (E451).
