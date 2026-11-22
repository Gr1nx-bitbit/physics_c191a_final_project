---
id: E403
title: literature check (c) explicit-constant Omega(log log 1/eps) depth lower bound by light-cone and packing
status: verified
track: B
author: literature-checker
date: 2026-11-21
evidence: track_a/lit/NOTES.md; helpers track_a/lit/{ax.sh,oa.sh}; text of arXiv:2609.34659 Sec. 4 (Thm 9). "verified" = literature-search-negative only.
supersedes: none
---
**Claim:** The asymptotic bound D_eps = Omega_{g,r}(log log 1/eps) is the source paper's Theorem 9 (not ours). Explicit constants for it (our depth >= 4 at 1e-10, >= 5 at 1e-20, >= 6 at 1e-100 for {H,T,CNOT}, E008) were not found anywhere. The technique (counting circuits in a light cone vs packing the circle of rotations) is a routine combination of two known ingredients.
**Method:** Queries: "constant depth single-qubit gate synthesis lower bound log log"; "depth lower bound approximating single-qubit rotation constant-width gates doubly logarithmic"; "T-depth lower bound approximating single qubit rotation"; "lower bound depth approximating arbitrary single-qubit gate light cone counting argument"; "Toffoli depth lower bound approximating rotation clean ancillas light cone"; "Lower bounds on the non-Clifford resources for quantum computations"; "Efficient discrete approximations of quantum gates". Read Vasconcelos Sec. 4, Beverland et al. Sec. 5, HRC abstract/Sec. 5.
**Result (what exists and what it does not cover):**
- Vasconcelos Thm 9 (arXiv:2609.34659): light cone has <= r^d wires and O(r^d) gates, M_d <= exp(O_{g,r}((d+1) r^d)) light-cone circuits, packing N = floor(1/(4 eps)) rotations with diamond separation >= 16 eps (uses ||R_a - R_b||_diamond >= 2 sin(|a-b|/2) via input |+>, eq. (126)), hence loglog(1/eps) <= O_{g,r}(d+1). The packing step has explicit constants; the counting step is hidden in O_{g,r}. Our E008/E009 make the counting explicit. (The paper's eq. (126) gives only >= 2 sin(|a-b|/2); equality for |a-b| <= pi follows from the standard unitary-channel formula 2 sqrt(1 - cos^2(delta/2)), my own one-line check, not from the literature.)
- Harrow, Recht, Chuang, quant-ph/0111031 (J. Math. Phys. 2002): volume-counting lower bound Omega(log 1/eps) on SEQUENCE LENGTH (gate count) for a finite gate set; no ancillas, no depth, no light cone.
- Beverland, Campbell, Howard, Kliuchnikov, arXiv:1904.01124 (2020), Thm 5.2: for any C>1, eps<1/(28C), some single-qubit U needs N_|T> >= (1/6)log2(1/eps) - (1/6)log2 C - 1 resource T states (and 1/8 for CCZ, 1/6 for CS), with probability >= (C-1)/C, with arbitrary stabilizer ancillas and Pauli measurements, diamond norm. Explicit constants, but for non-Clifford COUNT, not depth, and the paper states it does not hold with a catalyst. At 1e-10 this is ~5.5 T states; unrelated to total depth.
- Kliuchnikov, Maslov, Mosca, arXiv:1212.0822: a gate-count lower bound saturated with a constant number of ancillas; no depth.
- Parham arXiv:2504.19966 (magic hierarchy): lower bounds for state preparation by Clifford + QNC^0 layers, beyond light-cone methods; not a rotation-synthesis depth bound.
- Epperly, Kim, Lee arXiv:2610.41142 (2026-10-30) cites the Theta(log log 1/eps) bounded-width worst-case depth as a known result from the Vasconcelos paper (their [53]); no new constants.
- Issel arXiv:2611.15229 and Cao arXiv:2610.06551 (2026): different models (LCU select depth; exact synthesis with feedforward) - not relevant to the constants.
No paper found that gives numeric depth lower bounds for single-qubit synthesis at practical eps.
**Caveats / what would falsify it:** (1) our explicit constants are E008 (status conjectured, own derivation, and E009/E010 exact brute-force at depth 1-2 only); novelty of unverified numbers is a weak claim. (2) The lower bound is worst-case over theta and for circuits without catalysts/feedforward; Kim and Kim-Laakkonen get T-depth 3 and 1 with catalysts, Kim states constant-T-depth with only clean/dirty ancillas as open; these do not contradict Thm 9 (different cost measure: T-depth, not total depth). (3) A tighter or more careful claim is available: "explicit counting versions of Thm 9 give depth >= 4 at 1e-10 for {H,T,CNOT}; the hidden constants in O_{g,r} are the content". (4) I did not read the QAC0 lower-bound literature (Rosenthal, Nadimpalli et al., Joshi et al.) cited by the paper; counting-with-explicit-constants may appear there for other functions.
