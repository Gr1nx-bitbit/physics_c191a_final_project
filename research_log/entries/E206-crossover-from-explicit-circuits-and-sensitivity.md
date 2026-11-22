---
id: E206
title: crossover vs gridsynth recomputed from explicit gate lists with sensitivity to every modelling choice
status: modelled
track: A
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam && ../../.venv/bin/python crossover_built.py > crossover_built_out.txt   (builds circuits for m up to ~1000, cache metrics_cache.json; about 10 minutes cold)
supersedes: E007 (numbers), partially E106
---
**Claim:** REPORT headline 3 (optimized construction beats gridsynth in T-depth below 1e-4 / 1e-21 and in total depth below 1e-23 / 1e-34 for Gidney / standard Toffoli; never in qubits x T-depth) is qualitatively robust but the decades move, and the compiler's E106 crossover (1e-10..1e-17) is wrong.
**Method:** crossover_built.py takes metrics (T-depth, total depth, qubits) from ASAP-scheduled explicit circuits (metrics.py, worst-case thresholds, no E_hi copy since E201 shows it does not help, feed-forward dependency enforced) at m = ceil(log2(c/eps)) with the true error constants c = 2.0 (one comparator) and 2*sqrt2 (paper lattice) from E220 (the model uses 2.05/2.85, same m except at a few k), and compares with gridsynth under four baseline modes (E205): E012 fit; depth = 2.0 T (Clifford runs merged); eps requested 2x the target (achieved-error adjusted); both. Reports the eps = 10^-k beyond which the construction stays below gridsynth up to 1e-300.
**Result (k such that construction wins for eps <= 10^-k):**
| construction | T-depth | T-depth, no T-prep hoist | total depth | total depth if measurement = 3 / 10 / 30 layers | qubits x T-depth |
|---|---|---|---|---|---|
| one comparator, Gidney, vs E012 baseline | 3 | 6 | 21 | 24 / 34 / 81 | never |
| paper (fixed), Gidney | 3 | 4 | 20 | 23 / 33 / 69 | never |
| one comparator, std (AMM) | 23 | - | 41 | - | never |
| paper (fixed), std (AMM) | 23 | - | 42 | - | never |
REPORT/E007: Gidney T-depth 4, total depth 23; std T-depth 21, total depth 34. With the merged-Clifford gridsynth depth (2.0 T): Gidney total depth 26, std 52; with achieved-error adjustment alone: 21 and 41 (no change). Crossover numbers for all four baselines are in crossover_built_out.txt. At the E012 baseline the Gidney total-depth crossover is therefore about 1e-21 (model 1e-23), the std one about 1e-41 (model 1e-34), the Gidney T-depth crossover 1e-3 hoisted / 1e-6 not hoisted (model 1e-4). Qubits x T-depth never crosses: built qubits are about 6 m (one comparator) to 13 m (paper) and the hoisted Gidney T-depth is about 5 ceil(log2 m) + 5..8 (35, 40, 50 at m = 35, 100, 334), so qubits x T-depth is about 30 m log2 m against gridsynth's 3.02 m and the ratio grows like log m. T-count never crosses: ratio 12-14.6 (E106 agrees).
**Caveats / what would falsify it:** (1) Total depth depends on the feed-forward latency assumption by more than any other choice: 21 -> 34 -> 81 decades for 1 -> 10 -> 30 layers per measurement (E203); a mid-circuit measurement is typically many gate times. (2) The lower bound and the measurement-free setting: the Gidney circuits are outside the unitary model of the paper (they use measurement and classical control), see E208 on what that does to the "gap to the lower bound". (3) The crossovers are extrapolations to 1e-20..1e-40 where no circuit was simulated; counts are exact for the gate lists but the depth rests on one gadget schedule. (4) Single-rotation, not amortized.
