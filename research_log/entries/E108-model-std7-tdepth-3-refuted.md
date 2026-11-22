---
id: E108
title: resource_model std7 T-depth 3 per Toffoli is not attained by the Nielsen-Chuang circuit the model's depth constants refer to
status: refuted
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python -c "from gates import *; print(schedule(NC), schedule(NC, lambda g: g[0] in ('t','tdg') and 1 or 0))"   (prints 11 4)
supersedes: none
---
**Claim (refuted):** resource_model.TOFFOLI_MODELS['std7'] = dict(td=3, dc=11) pairs "T-depth 3" with "total depth 11" and attributes both to the NC circuit scheduled in toffoli_depth.py. The NC circuit has total depth 11 and 7 T gates but T-depth 4 (the target wire carries Td, T, Td, T in sequence). A T-depth-3 7T Toffoli exists (Amy-Maslov-Mosca-Roetteler) but it is a different circuit whose total depth was never measured here.
**Method:** gates.schedule on the NC gate list; confirmed in the compiled circuits where NC Toffoli layers cost 3.9 T-depth each (E103).
**Result:** std7 T-depth of every REPORT/E001 number computed with td=3 (e.g. T-depth 1368 for the paper as written) is low by a factor up to 4/3 if the NC circuit is used; compiled one_tree/NC T-depth is 262 vs the model's 198 at m = 35.
**Caveats / what would falsify it:** If the AMMR T-depth-3 circuit has total depth near 11 the model figure is fine as a "best Toffoli" bound; I did not build or schedule it.
