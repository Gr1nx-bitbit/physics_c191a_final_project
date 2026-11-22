---
id: E452
title: lit: Vasconcelos Lemma 2 is the rank-2 four-sign dyadic approximation with error 2*sqrt2/2^m; no higher-rank or Z[omega] variant in that paper
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: full text of arXiv:2609.34659 read around Sec. 1.2.1, Sec. 3.1 (Lemma 2, eq. 20-30), grep for omega, cyclotomic, "4^", Z[, dyadic, combination; copy /tmp/lit3/2609.34659.c.txt (not kept). "verified" = literature check.
supersedes: none
---
**Claim.** The baseline that E502 improves is Lemma 2 (Integer Approximation) of Vasconcelos, Depth-Optimal Quantum Compilation, arXiv:2609.34659: for m >= ceil(log2(2 sqrt2/eps)) there are nonnegative integers n0..n3 summing to 2^m with |((n0-n1) + i(n2-n3))/2^m - e^{i theta/2}/2| <= eps; proof: write e^{i theta/2}/2 = (p0-p1) + i(p2-p3) with p_j = (1 +- cos or sin)/4 >= 0 summing to 1, then largest-remainder rounding to multiples of 2^-m, each coordinate error < 2/Q, total < 2 sqrt2 / 2^m. The coefficients multiply {I, -I, -iZ, iZ}, i.e. only the four sign types, which span a rank-2 Z-module (real and imaginary integer parts) and cannot do better than 2^-m (E220/E500 constants refine this). Then one OAA step (Sec. 3.3, eq. (72)).
**Not covered there.** No branch types with omega^j for odd j (no T-type phases), no remark about a rank-4 lattice, 4^-m, or 2 bits per qubit; no Z[omega] anywhere (greps for omega/cyclotomic/Z[ found nothing in Secs. 1-3). The only discussion of precision per qubit is the O(log(1/eps)) address register. The paper cites Kim 2506.15147 and Kim-Laakkonen 2512.24982 for catalytic approaches, and KSV02 for end-to-end phase kickback.
**Caveats.** I read Secs. 1, 3.1-3.3 and grepped the rest; I did not read Secs. 4-8 line by line. OpenAlex lists only two citers of this paper (2610.06551 Cao, 2610.41142 Epperly-Kim-Lee), neither does rotation synthesis (abstract/earlier grep, E406).
