---
id: E601
title: exhaustive distinct-channel counts at depth 4 over {H,T,CX} (235) and {H,S,Sdg,T,Tdg,CX} (793), depth 3 for the 8+2 gate set (189)
status: verified
track: B
author: track-b-researcher
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python enum_channels.py HT 4 14 ; ../.venv/bin/python enum_channels.py HSTdg 4 14 ; ../.venv/bin/python enum_channels.py full 3 14 ; (d<=3: enum_channels.py SET d) ; about 12 s, 54 s, 1 s with 14 processes
supersedes: extends E240/E241 (their d=3,4 numbers for the larger sets were sampled lower estimates)
---
**Claim:** The exact number of distinct data -> out0 channels (ancillas |0>, others traced out) is, over {H,T,CX}: 6, 15, 48, **235** at depth 1..4; over {H,S,Sdg,T,Tdg,CX}: 9, 32, 144, **793**; over {H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ}: 13, 49, **189** at depth 1..3.
This answers task item (1) exactly through depth 4 (HT) instead of a statistical estimate.
**Method:** Exhaustive enumeration of the R1-reduced canonical circuits of E600 (R1 provably loses no channel and was checked against the unreduced enumeration for d<=3, E600).
Generation is pruned so that only R1 circuits are ever built: the first d-1 reverse layers are enumerated plainly, the earliest layer under the constraint "at most one dead wire"
(`enum_channels.py`, `last_layer_constrained`). Every (circuit, data wire) pair is simulated densely with the red team's `chan.run` and deduplicated with its rounded Choi key (7 decimals, -0.0 normalised).
The simulated pair counts equal the DP counts of E600 exactly: HT d=4 2,426,738; HSTdg d=4 10,682,348; full d=3 144,852.
**Result:** distinct channels (log2): HT 6 (2.58), 15 (3.91), 48 (5.58), 235 (7.88); HSTdg 9, 32, 144, 793 (9.63); full 13, 49, 189 (7.56). Compare E241 sampled lower estimates: HT d=4 >=149, HSTdg d=3 >=140, d=4 >=330, full d=3 >=169 (all undersampled).
Increments in log2 per layer for HT: 1.32, 1.68, 2.29, i.e. the exponent is accelerating (x1.27, x1.36 per layer) but is still tiny compared with the counting bounds (E600: log2 R1 count 2.8, 5.9, 11.2, 21.2; old B_d 4.4, 11.5, 27.1, 63.2). So the true count at d=4 is 2^7.9 vs 2^21 (R1 count) vs 2^63 (E008).
Depth 5 exact is out of reach with this method: R1 count 1.7e12 (HT) circuits.
**Caveats / what would falsify it:** relies on the red team's simulator (chan.run) and key; d<=3 HT agrees with their independent exhaustive counts (6, 15, 48), and HSTdg d=2 (32), full d=2 (49) agree with E241 exhaustive. Larger depths have no independent cross-check. A key-rounding artifact (7 decimals) could only merge or split channels at the 1e-7 level; no near-collisions were looked for explicitly.
I did not extrapolate to d >= 5: counts must eventually grow doubly exponentially (the paper's circuits exist) and the observed ratios 2.5, 3.2, 4.9 do not determine the future.
