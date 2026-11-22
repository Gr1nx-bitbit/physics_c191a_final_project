---
id: E007
title: crossover vs gridsynth
status: modelled
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python crossover.py
supersedes: none
---
**Claim:** Optimized construction beats gridsynth in T-depth only below eps~1e-4 (Gidney AND) / 1e-21 (7T Toffoli), in total depth only below ~1e-23 / 1e-34, and never in qubits x T-depth.
**Method:** Sweep eps=1e-2..1e-300 of resource_model.py vs gridsynth fits (E012).
**Caveats / what would falsify it:** Inherits every modelling assumption of E001; Gidney-AND rewrite of the L Toffoli, parallel-merge (CNOT copy of E_hi) and depth-3 measurement uncompute are unverified.
