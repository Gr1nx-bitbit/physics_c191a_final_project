---
id: E006
title: single comparator block encoding
status: verified
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python single_comparator.py && ../.venv/bin/python verify_single_comparator.py 5
supersedes: none
---
**Claim:** NEW (novelty unchecked): branch qubit beta + threshold M(beta) in {A,B}, SELECT = Z_f S^dag_beta CZ_{beta,sys}; one comparator instead of three; sup E*2^m ~1.95. Dense simulation of the full circuit matches closed form; beta-controlled comparator correct for all x,beta,(A,B), m<=5.
**Method:** Dense sim m=6; sup over 8000 thetas for m=6..14; exhaustive comparator check.
**Caveats / what would falsify it:** Resource claims (209 qubits, 1.5k T at 1e-10) are modelled, not compiled. Threshold=Q handled by a Clifford sign flip, not simulated. Needs +1 Toffoli layer for leaf L_j and Clifford fan-out of beta.
