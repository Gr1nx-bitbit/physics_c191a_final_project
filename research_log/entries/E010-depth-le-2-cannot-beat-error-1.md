---
id: E010
title: depth le 2 cannot beat error 1
status: verified
track: B
author: lead
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python exact_channels.py --approx
supersedes: none
---
**Claim:** Surprising negative: no depth<=2 circuit over {H,T,CNOT} gets Choi-trace error below 1.0 at the worst angle (near pi); dephasing already sits at 1.0.
**Method:** min over all realizable channels of ||rho_E - rho_Rz||_1, 720 thetas.
**Caveats / what would falsify it:** Choi trace norm lower-bounds diamond error. Real minimal depth for small eps is far above the counting bound.
