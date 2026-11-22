---
id: E202
title: T-depth of the Gidney AND is 1 per layer (not 2) once the T|+> preparation floats; NC Toffoli has T-depth 4, an AMMR T-depth-3 Toffoli has total depth 11
status: verified
track: A
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam && ../../.venv/bin/python test_gadgets.py && ../../.venv/bin/python dbg4.py && ../../.venv/bin/python metrics.py
supersedes: none
---
**Claim:** resource_model.TOFFOLI_MODELS charges gidney td=2 and std7 (td=3, dc=11). Measured on explicit gate lists: (a) the compute-side T-depth of a Gidney AND on the critical path is 1, because the first T acts only on the fresh target and can run before the controls arrive (with that prep forced after the controls it is 2); (b) the Nielsen-Chuang Toffoli scheduled in toffoli_depth.py has T-depth 4, so (td=3, dc=11) is not one circuit; (c) the Amy-Maslov-Mosca-Roetteler style circuit (derived and verified here by phase polynomial {a,b,t},{a^b,b^t,a^b^t},{a^t} with BFS CNOT networks) has T-depth 3 and total depth 11 and 7 T, so the pair (3, 11) is attainable after all.
**Method:** circ.py: nc_toffoli, amm_toffoli (equal to Toffoli up to global phase 1, all 8 basis states), gidney_and; ASAP scheduler with T-only weights. Whole-circuit T-depth of Amp(W) with and without a zero-cost barrier that forbids hoisting the target prep (compile_nohoist).
**Result:** isolated gadgets: NC T-depth 4, depth 11, 7 T; AMM T-depth 3, depth 11, 7 T; Gidney AND T-depth 2 in isolation, 4 T. Whole circuit, m = 35, Gidney: paper-persist T-depth 35 hoisted vs 60 not hoisted (model 60); one-comparator 38 vs 66 (model 66). Std/AMM T-depth 180 and 198 equal the model (3 per layer); with NC it would be 4 per layer. T-depth 35 = 3 W x 7 + 2 R0 x 7 (a sweep of ell levels costs ell + 1 T layers because of the first prep).
**Caveats / what would falsify it:** Hoisting needs the fresh qubits prepared as T|+> ahead of time (a resource/architecture assumption); the no-hoist number is the conservative one. Agrees with circuit-compiler E103/E108 (independent).
