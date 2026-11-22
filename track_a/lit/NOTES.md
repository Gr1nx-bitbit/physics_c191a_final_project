# Literature check notes (literature-checker, 2026-11-21)

Tools: the WebSearch tool was unavailable in this environment (API error: server-side web search not supported by the
model backend). Google Scholar was not usable. All searching was done with `curl` against:
- arXiv API (`ax.sh "<query>" [n]`; title/abstract search, rate limited with HTTP 429 after bursts; `ab2.sh <id>...` fetches
  the abs page and prints title/authors/abstract),
- OpenAlex (`oa.sh "<query>" [n]`; free-text search over titles/abstracts, also `filter=cites:<id>` for citers),
- full PDFs from arxiv.org/pdf/<id> converted with `gs -sDEVICE=txtwrite` and grepped.
Not reachable: the Kitaev-Shen-Vyalyi book (AMS 2002), journal paywalls, anything not indexed by arXiv/OpenAlex.
Everything is dated at most 2026-11-21; the Vasconcelos paper (arXiv:2609.34659, 2026-09-28) IS indexed, and so are
Kim (2506.15147, published Quantum 2026-08) and Kim-Laakkonen (2512.24982).
Search is free-text, so "not found" means "not found in these indexes with these queries", nothing stronger.

Queries are listed in the ledger entries E400-E405. Papers whose full text was read (relevant sections): Vasconcelos 2609.34659
(Sec. 1, 3.3, 4, refs), Kim 2506.15147, Kim-Laakkonen 2512.24982 (Sec. 1, 5.1, 6), Berry-Childs-Kothari 1501.01715 (Lemma 6),
Gilyen-Su-Low-Wiebe 1806.01838 (Thm 28), Gidney 1709.06648 (rotation/AND paragraphs), Beverland et al. 1904.01124 (Sec. 5),
Harrow-Recht-Chuang quant-ph/0111031 (abstract, Sec. 5 grep), Epperly-Kim-Lee 2610.41142 (Sec. 6).
Only abstracts were read for: Ross-Selinger, KMM, Paetznick-Svore, Bocharov-Roetteler-Svore, Kliuchnikov et al. 2203.10064, Low 2110.13439,
Low-Kliuchnikov-Schaeffer, Sun-Koczor 2508.06236, Wu et al. 2609.36574, Kalloor et al. 2606.05397, Xu-Wang 2606.27358, Wiebe-Roetteler,
Sanders et al. 1807.03206, Issel 2611.15229, Cao 2610.06551, Parham 2504.19966, Fowler 1210.4626.
