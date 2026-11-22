---
id: E009
title: exact channel counts d1 d2
status: verified
track: B
author: lead
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python exact_channels.py
supersedes: none
---
**Claim:** Exactly 10 distinct data->out channels at depth 1 and 316 at depth 2 over {H,T,CNOT} (3.3 and 8.3 bits) vs tight count 4.4/11.5 bits and paper count 6.8/25.0 bits.
**Method:** Brute force over all layer configs on 2^d wires, dedupe by Choi matrix.
**Caveats / what would falsify it:** Depth 3 infeasible by this method. Counting is within ~1.4x in the exponent, so tightening counting gains <=~1 layer.
