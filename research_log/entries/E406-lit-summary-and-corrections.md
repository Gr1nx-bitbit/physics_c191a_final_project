---
id: E406
title: literature check summary, corrections to REPORT.md wording, and limits of the search
status: verified
track: tangent
author: literature-checker
date: 2026-11-21
evidence: E400-E405; track_a/lit/NOTES.md
supersedes: none
---
**Claim:** Of the five items, none can be called new without qualification; two parts are not claimable at all.
**Result (one line each):**
- (a) single-comparator branch-qubit LCU: not found; ingredients standard (E400). Claim as "variant of [Vas26] block encoding".
- (b1) exact OAA error formula: REFUTED as ours; it is eq. (72) of the Vasconcelos paper, and the cubic map 3Z-4ZZ^dag Z is in Berry-Childs-Kothari (E401).
- (b2) error-optimal rounding (2.8, 1.95): not found; empirical constant (E402).
- (c) explicit-constant depth lower bound: Theorem 9 is the source paper's; explicit numeric constants not found; our numbers are conjectured only (E403).
- (d) resource counts: none for Vasconcelos or KSV; explicit for Kim and Kim-Laakkonen (E404). Our tables are new but modelled.
- (e) tradeoff literature is extensive; add Kim-Laakkonen and Gidney phase-gradient baselines (E405).
**Corrections to REPORT.md "New results" wording:** (1) Result A: drop "paper eq. (72) gives the exact operator-norm error" as if it were part of our result; the formula is the paper's. What remains ours: error-optimal rounding and the numerical constants. (2) "Check novelty against the literature before claiming" is now done; B should be described as a variant, not a new method. (3) REPORT Corrections section says the paper cites [Kim26] and [KL25]: confirmed (Kim26 = arXiv:2506.15147, KL25 = arXiv:2512.24982). Also the proposal's "Kim (2025)" refers to the arXiv posting; the journal version is Quantum, 2026-08-13. (4) The source paper's reference list does not cite Ross-Selinger, Gidney's adder paper, or any phase-gradient work, nor Berry-Childs-Kothari 1501.01715 (it cites [BCC+14], [BCC+15]); these are the natural comparison points.
**Search limits (important):** WebSearch tool failed (backend does not support server-side web search), so no Google Scholar-style search. Used arXiv API and OpenAlex via curl plus full-text greps of downloaded PDFs. The arXiv API rate-limits (HTTP 429) after bursts. The KSV book and paywalled journals were not read. Absence results are only as strong as free-text matching over titles/abstracts. Papers dated 2026 (the Vasconcelos paper, Kim, Kim-Laakkonen, Epperly-Kim-Lee, Wu et al., Kalloor et al., Xu-Wang, Issel, Cao) were findable and are cited with their ids; I did not guess at any citation. Not run: queries on "coefficient quantization / dyadic LCU", Yoder-Low-Chuang fixed-point amplification, Gidney-Fowler full text, QAC0 lower-bound papers' counting arguments.
