---
id: E400
title: literature check (a) sign-kickback single-comparator LCU block encoding of Rz
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: track_a/lit/NOTES.md; search helpers track_a/lit/{ax.sh,oa.sh,ab2.sh}; queries below. "verified" here means literature-search-negative (not a script check of mathematics); the mathematics is E006.
supersedes: none
---
**Claim:** Not found in the literature as a combination. The specific construction (one threshold comparator, branch qubit beta selecting threshold M(beta) in {A,B}, SELECT = Z_f S^dag_beta CZ_{beta,sys}, block (c' I + s'(-iZ))/2 with c'=1-2A/Q, s'=1-2B/Q, followed by one OAA step) does not appear in anything I could find. Every ingredient is however standard, so it should be presented as "a cheaper variant of Vasconcelos' block encoding", not as a new technique.
**Method:** Free-text arXiv-API and OpenAlex queries (WebSearch was unavailable, see NOTES.md), plus reading the source paper's own positioning (Sec. 1.2, 3) and the closest candidates in full or abstract.
Queries tried (all with 6-8 results scanned): "block encoding of a Z rotation using a comparator threshold phase kickback"; "rotation synthesis linear combination of unitaries comparator block encoding Z rotation"; "single-qubit rotation Clifford+T oblivious amplitude amplification linear combination of unitaries synthesis ancilla"; "oblivious amplitude amplification single-qubit rotation synthesis"; "inequality test uniform superposition amplitude encoding sign flip Hadamard comparator oblivious amplitude amplification"; "phase kickback rotation synthesis depth adder"; arXiv: oblivious+amplitude+amplification+rotation+Clifford; "linear combination of unitaries" + rotation + "T gates"; "block encoding" + rotation + "T count" + synthesis. Results were either off-topic or the papers listed below.
**Result (closest prior art and what each does / does not cover):**
- Vasconcelos, Depth-Optimal Quantum Compilation, arXiv:2609.34659 (2026-09-28), Sec. 3, eq. (19): LCU of {I,-I,-iZ,iZ} with four interval sizes n0..n3, three threshold comparators, one-hot interval register, then one OAA step. This is the baseline we modify. It does NOT use a branch qubit or a single comparator. The paper itself attributes LCU+OAA to Berry et al. and phase kickback to Kitaev-Shen-Vyalyi.
- Berry, Childs, Cleve, Kothari, Somma, arXiv:1312.1414 (STOC 2014) and arXiv:1412.4687 (PRL 2015): LCU + OAA. Generic framework; no rotation-gate synthesis.
- Babbush, Gidney, Berry, Wiebe, McClean, arXiv:1805.03662 (PRX 2018), "inequality test" between a uniform register and a keep register (around line 884 of the text): the same primitive of encoding a probability/amplitude as threshold/2^mu by comparing against a uniform superposition. Used for state preparation (coherent alias sampling), not for Rz.
- Sanders, Low, Scherer, Berry, arXiv:1807.03206: black-box state prep using comparator/inequality tests on uniform superpositions. Same primitive, different goal.
- Gidney, arXiv:1709.06648, Sec. on AND/Grover oracles: apply Z to a computed predicate qubit (sign kickback) is standard practice. Also documents the phase-gradient route for Rz (4n+O(1) T for n rotations).
- Wiebe-Roetteler arXiv:1406.2040 and Paetznick-Svore arXiv:1311.1074: RUS circuits for Rz; different mechanism (measurement + repeat), not LCU+OAA.
**Caveats / what would falsify it:** Absence of evidence in two free-text indexes. Not reachable: Kitaev-Shen-Vyalyi book (does its phase-kickback construction contain a comparator-based variant? unlikely but unchecked), Google Scholar, full-text search of arXiv. Papers dated after the search tool's index may exist; OpenAlex does index 2026 arXiv papers (it returned Vasconcelos, Kim, Kim-Laakkonen), which is mild evidence the index is current. One more risk: the identity E_x[(-1)^{1[x<A]}] = 1-2A/Q turning a threshold into an amplitude is folklore and may be buried in unrelated LCU papers I did not open. Recommended wording: "we observe that the interval LCU of [Vas26] can be replaced by ..., a combination of the comparator/inequality-test trick of [BGBWM18] with Z-kickback on the comparator output".
