---
id: E401
title: literature check (b1) exact one-step OAA error formula for a diagonal block is already known
status: refuted
track: A
author: literature-checker
date: 2026-11-21
evidence: track_a/lit/NOTES.md; text of arXiv:2609.34659 lines for Lemma 5 / eq. (61), (69), (72); arXiv:1501.01715 Lemma 6 eq. (20); arXiv:1806.01838 Thm 28
supersedes: none
---
**Claim (as stated in REPORT.md, result A):** "Exact end-to-end error E(z)=sqrt(2-2 alpha(|z|) cos(arg z - theta/2)), alpha(r)=3r-4r^3." Status: REFUTED as a new result. The cubic map and the exact formula are both already in the literature, the formula in the source paper itself.
**Method:** Read Vasconcelos Sec. 3.3 in full; located the OAA lemmas in Berry-Childs-Kothari and Gilyen et al.
**Result:**
- Vasconcelos arXiv:2609.34659, eq. (61): block of Amp(W) is -3B+4BB^dag B; eq. (69): alpha(r)=3r-4r^3 with B_z Amp = -alpha(r) V_phi; eq. (72): (K-V0 U)^dag(K-V0 U) = (2-2 alpha(r) cos(phi-t)) I. So the formula in REPORT result A is the paper's own eq. (72) (the paper then relaxes it to the 13 delta^2 bound by Taylor/inequalities in (73)-(75)). Our contribution there is only the verification (E003), not the formula.
- Berry, Childs, Kothari, "Hamiltonian simulation with nearly optimal dependence on all parameters", arXiv:1501.01715, Lemma 6 eq. (20): P R W P = 3Z - 4 Z Z^dag Z, with the general m-step solution in Chebyshev polynomials T_{2m+1}, and the robust bound ||P R^l W P - (|s><s| (x) V)|| = O(delta). Constant not given.
- Berry, Childs, Cleve, Kothari, Somma, arXiv:1412.4687 (PRL 2015): robust OAA with O(delta) error (the text says the earlier reference [18] had O(sqrt(delta)) per segment; I did not check that [18] is arXiv:1312.1414), single-step; no explicit constant seen.
- Gilyen, Su, Low, Wiebe, arXiv:1806.01838 (STOC 2019), Thm 28: robust OAA with explicit constant: if ||sin(pi/2n) W|psi> - Pi~ U|psi>|| <= eps then ||W|psi> - Pi~ U~|psi>|| <= 2 n eps (n odd; n=3 is the one-step case, i.e. 6 eps in their normalisation). So a generic explicit-constant robust-OAA bound exists, versus the paper's sqrt(13) delta ~ 3.6 delta for the diagonal-block special case.
**Caveats / what would falsify it:** The final form E(z) with the leakage term included for a SCALAR block is elementary algebra on top of these; I found it only in the Vasconcelos paper. The question "who first wrote the closed form" is moot for our purposes: it cannot be claimed as ours. See E402 for what may still be new.
