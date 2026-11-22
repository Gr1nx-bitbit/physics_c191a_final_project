---
id: E454
title: lit: mixed-unitary / randomized / fallback synthesis (Hastings, Campbell, BRS fallback, Kliuchnikov-Lauter-Minko, Yoshioka et al., Koczor, Bothe et al.) mixes incoherently; none builds a coherent LCU block encoding or uses omega-weighted address superposition
status: verified
track: A
author: literature-checker
date: 2026-11-21
evidence: abstracts via track_a/lit/ab2.sh of 1612.01011, 1612.02689, 1606.01906, 1409.3552 (via search), 2203.10064, 2405.15565, 2605.31544, 2402.15550 (title/search only); full-text grep of 2405.15565 and 2605.31544 for "LCU|linear combination|block encod|amplitude amplif" -> no hits (2405.15565 hits are unrelated 'calculation'). queries in track_a/lit/NOTES_E502.md.
supersedes: none
---
**Claim.** The "mixed unitary / randomized compilation" literature is a different mechanism from E502: it randomly (classically) selects among Clifford+T circuits so that the AVERAGE channel is closer to the target Rz, converting coherent into incoherent error (diamond-norm error roughly squared). It never superposes circuits coherently and never reaches precision by a lattice of weights.
**Per paper.**
- Hastings, Turning gate synthesis errors into incoherent errors, arXiv:1612.01011; Campbell, Shorter gate sequences for quantum computing by mixing unitaries, arXiv:1612.02689: randomize over several nearby unitaries so the mean is closer; error ~ eps -> eps^2 in diamond norm, factor 1/2 in length. Each realised circuit is still an approximation of Rz; the mixture has Pauli-like remnant error. Not an LCU, no address register.
- Campbell-Howard, Unifying gate-synthesis and magic state distillation, arXiv:1606.01906: quadratic error suppression by merging distillation and synthesis; not relevant to weights.
- Bocharov-Roetteler-Svore, Efficient synthesis of probabilistic quantum circuits with fallback, arXiv:1409.3552 (found by search; abstract not re-read here) and Kliuchnikov-Lauter-Minko-Paetznick-Petit, Shorter quantum circuits via single-qubit gate approximation, arXiv:2203.10064 (Quantum 7, 1208): "mixed fallback" probabilistic mixtures of channels, T-count 0.56 log2(1/eps) + 5.3 over Clifford+sqrt(T). Randomized channel mixing again; uses Z[omega]-type rings only for exact synthesis of individual circuits.
- Yoshioka-Akibue-Morisaki-Tsubouchi-Suzuki, Error crafting in mixed quantum gate synthesis, arXiv:2405.15565: remnant error shaped to Pauli/depolarizing; for Pauli rotations T-count log2(1/eps) up to eps = 1e-9. Full-text grep: no LCU / block encoding / amplitude amplification.
- Koczor, Sparse probabilistic synthesis of quantum operations, arXiv:2402.15550 (title/search level): sparse quasi-probability decompositions of channels. Bothe-Sunderhauf-Witham-Campbell-Blunt, arXiv:2605.31544: small-angle Clifford+T synthesis with probabilistic and quasi-probability mixtures of fallback channels; full-text grep shows no LCU/coherent block-encoding content.
**Why they cannot cover E502 even in principle.** A classical mixture of the exact rotations Rz(j pi/4) with probabilities w_j is a channel (a dephasing channel in the z-basis), not a unitary; it cannot approximate Rz(theta) to diamond error below a constant. E502's weights act as amplitudes in a coherent sum, which is why a Z[omega]-lattice of amplitudes (complex-valued, not probabilities) is meaningful and why one OAA step is needed.
**Caveats.** Abstract-level for Koczor, BRS, KLMPP; I did not read how their ring structure is used. Search is title/abstract only.
