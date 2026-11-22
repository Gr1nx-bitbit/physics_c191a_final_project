---
id: E404
title: literature check (d) published resource counts and constants for Vasconcelos / KSV / Kim / Kim-Laakkonen
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: track_a/lit/NOTES.md; text of arXiv:2609.34659, 2506.15147v3, 2512.24982v1 (downloaded from arxiv.org/pdf and read with gs txtwrite). Derived numbers in the last table are my arithmetic, marked "derived".
supersedes: none
---
**Claim:** No paper gives concrete resource counts at a stated eps for the Vasconcelos construction or for KSV phase kickback. Kim and Kim-Laakkonen do give explicit counts. So our E001/E006 resource tables (T-count, qubits, T-depth at 1e-10 for the Vasconcelos circuit and the single-comparator variant) are new as far as found, but they are our own models (status modelled).
**Method:** Read the resource sections of the three arXiv papers; searched OpenAlex for citers of Vasconcelos (only two found: Cao 2610.06551 and Epperly-Kim-Lee 2610.41142, neither gives counts for it) and of Kim / Kim-Laakkonen (checked titles for resource analyses: Xu-Wang 2606.27358 cultivation of dyadic catalysts, Epperly-Kim-Lee).
**Result:**
- Vasconcelos arXiv:2609.34659: only asymptotics: O(log^{1+delta}(1/eps)) clean ancillae, constant depth with O(log 1/eps)-width Toffoli; O(log log 1/eps) depth with bounded gates; Lemma 5 error 13 delta^2 / 5 delta with delta = 2 sqrt2/2^m (Thm 8). Lemma 11 / Sec. 3.2 comparator trade-off m^{1+1/(2^k-1)} workspace. No numeric T-count, qubit count, or depth for a concrete eps (grep for explicit eps examples found none).
- KSV (book, AMS 2002): not reachable. Secondary statements: Kliuchnikov-Maslov-Mosca arXiv:1212.0822 (2013) describe phase kickback as O(log^2(1/eps) loglog(1/eps)) gates with O(log^2(1/eps)) ancillae (their own accounting of adder-based kickback). Kim 2506.15147 says KSV Thm 13.5 gives O(log 1/eps) qubits and depth O(loglog 1/eps), credited to Aram Harrow. No constants anywhere.
- Kim, Catalytic z-rotations in constant T-depth, arXiv:2506.15147v3 (Quantum 2026-08-13): fixed-angle rotation: T-depth 3 (3 Toffoli layers), Clifford depth O(log n), 3n qubits, n = m+1 for m-bit precision, Toffoli count at most n+3 (sometimes n+1) for n<=660 (a primitive polynomial with <=4 terms exists), n-1 extra fan-out ancillas; with only kappa parallel Toffolis the Toffoli depth is 2 ceil((n-1)/(kappa-1)) + ceil(4/kappa). Variable angle: multiply non-Clifford count by n (O(log^2) catalyst and T-count). Examples in the paper: eps = 1.1e-8 -> n=27; eps = 1.6e-11 -> n=36. Catalyst preparation: polynomial time (QPE / Shor-style). Does not count catalyst preparation in the online T-depth.
- Kim-Laakkonen, arXiv:2512.24982 (2025-12-31): universal catalyst of ceil(log2(8/eps)) qubits (angle-independent), T-depth exactly 1, via controlled-CNOT circuit: Toffoli depth 1, at most n Toffolis, 2n-1 clean ancillas (Thm 4, uses measurement-based uncomputation); T-depth 1 for each Toffoli needs O(1) more ancillas. Catalyst prep: QPE with T-depth O~(log 1/eps) on average. Table 2 there: Ross-Selinger T-depth = T-count 3 log2(1/eps)+O(1) (k rotations: 3k log2(k/eps)); Gidney arithmetic T-depth O(k loglog(k/eps) + log^2(k/eps)); Kim 3k + O~(...); this paper k + O~(log(k/eps)).
Derived at eps = 1e-10 (my arithmetic from the formulas above; the 'derived' n for Kim comes from matching his two data points n = ceil(log2(1/eps)), not from a stated formula):
| scheme | non-Clifford depth | Toffoli count | qubits | needs catalyst prep |
|---|---|---|---|---|
| Kim (fixed angle) | 3 | <= n+3 = 37 (n=34) | 3n = 102 | yes |
| Kim-Laakkonen | T-depth 1 (Toffoli depth 1) | <= n = 37 (n=ceil(log2(8e10))=37) | catalyst 37 + (2n-1)=73 ancillas, plus O(1) per Toffoli for T-depth-1 Toffolis | yes |
| our E006, single comparator (modelled) | T-depth 66 | 758 | 209 | no |
| gridsynth (E012) | ~103 T, depth ~265 | - | 1 | no |
So the catalytic schemes are 20x fewer Toffolis and 60x shallower than our model of the catalyst-free Vasconcelos circuit; the comparison is not like-for-like (catalyst preparation and storage excluded; Vasconcelos' point is end-to-end without a catalyst).
**Caveats / what would falsify it:** Only arXiv/OpenAlex-indexed work searched. KSV book unread. The Kim n-vs-eps relation is inferred from two data points. The KL "Toffoli <= n" is for the controlled CNOT circuit; I did not re-derive the T-count (7 per Toffoli, or 4 with the Gidney AND where its conditions hold) and left it out. If the Vasconcelos paper has a v2 with numeric examples, this entry would need updating (v1 only was read).
