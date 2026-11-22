---
id: E902
title: Single-fault injection into the compiled gate-level Vasconcelos circuits (m = 2..6): 75-85% of faults change the output, but the mean damage per fault is only 0.08-0.25 (a lone data-qubit Pauli: 0.785); extrapolation to m = 19-35 is an assumption
status: verified
track: A
author: noise-modeler
date: 2026-11-21
evidence: cd track_a/noise && ../../.venv/bin/python faultinj.py one,four 2,3,4 120 2 && ../../.venv/bin/python faultinj.py one,four 5 60 6 && ../../.venv/bin/python faultinj.py one,four 6 50 6 && MSTAR=5 ../../.venv/bin/python analyse_fi.py faultinj_one_four_m2-3-4.json faultinj_one_four_m5.json faultinj_one_four_m6.json   (out_faultinj.txt, kappa.json, figures/fig5_fault_damage_vs_m.png)
supersedes: none
---
**Claim (what was verified):** In the compiled Clifford+T gate lists of the one-comparator (redteam/build.py, worst-case thresholds (Q-1, 0)) and four-type (redteam3/res3.py, thresholds (0, Q-1, Q-1, Q-1)) block-encoding circuits, simulated end to end with the sparse simulator (redteam/circ.py; measurement-based uncompute with random outcomes), a single Pauli fault changes the output system state in 72-88% of locations; averaged over faults, Pauli type and random input states the trace-distance damage is 0.08-0.36, i.e. 10-46% of the 0.785 that the same fault does to a lone data qubit. **Not verified:** these values at m = 19 (four-type) or 35 (one-comparator); extrapolation is an assumption.

**Method:** `faultinj.py`. Fault = one X, Y or Z (uniform) inserted after a gate on one of its qubits (equivalent to an idle fault in the gap that follows), or a Z before a measurement 'mu' (outcome flip). Damage = trace distance between the final reduced system state of the faulty run and the fault-free run (workspace and address traced out), averaged over 3 Haar-random input states and, per input, over 3 measurement trajectories (average state first, so feed-forward correction is accounted for). Fault-free output does not depend on the measurement outcomes (checked: max trace distance 0.0). Sampling: m = 2, 3, 4: 2 x 120 random locations per circuit and m; m = 5: 6 x 60; m = 6: 6 x 50 (four-type m = 5 has 1884 locations, so 8-13% sampled; an exhaustive run for m <= 5 and a 250 x 3 run for m = 6, 7 were started but did not finish in the time available, so no result from them is used). Locations are classed as system qubit, persistent register (address/branch qubits), workspace ancilla, and measurement flip. The two-qubit-gate error is modelled as a single-qubit Pauli on one of its qubits (approximation, A in the module docstring).

**Result (mean damage per fault, standard error 0.005-0.02; fraction of faults with damage > 1e-6 in parentheses):**
| circuit, role | m=2 | m=3 | m=4 | m=5 | m=6 |
|---|---|---|---|---|---|
| one-comparator, workspace | 0.305 (0.78) | 0.180 (0.78) | 0.107 (0.86) | 0.099 (0.76) | 0.083 (0.79) |
| one-comparator, address/branch | 0.362 (0.80) | 0.212 (0.77) | 0.092 (0.75) | 0.092 (0.78) | 0.055 (0.78) |
| four-type, workspace | 0.202 (0.72) | 0.246 (0.77) | 0.206 (0.76) | 0.144 (0.75) | 0.145 (0.77) |
| four-type, address/branch | 0.259 (0.81) | 0.343 (0.88) | 0.266 (0.83) | 0.179 (0.78) | 0.161 (0.75) |
| system qubit (3-15 gates only) | 0.76 / 0.66 | 0.65 | 0.56 / 0.67 | 0.40 / 0.51 | 0.54 |
| measurement flip (all roles) | 0.0-0.30 | 0.18-0.22 | 0.18-0.21 | 0.16-0.17 | 0.15-0.17 |
Gap-weighted (idle) damage is similar to the gate damage (workspace 0.07-0.16 at m = 4-6). The workspace holds 70-75% of the gate locations and 73-78% of the idle layers of the compiled circuits at m = 5. So the optimistic Lambda used in E901/E903 takes kappa = 0.12 (gate, workspace), 0.14 (gate, persistent), 0.46 (system), idle 0.11 / 0.14, meas 0.17 (pooled m = 5, `kappa.json`).

**Trend:** one-comparator damage falls with m (workspace 0.30, 0.18, 0.11, 0.10, 0.083), consistent with faults in less significant comparator leaves flipping the flag on a smaller address fraction, but the decrease slows; four-type is flat within error (0.20, 0.25, 0.21, 0.14, 0.15). Whether either keeps falling toward 1/m or tends to a constant at m = 19-35 is not known from this data. The break-even needed for the Vasconcelos circuits to tie gridsynth in the single-rotation physical model is a damage of 0.0007-0.003 per fault (E901), 30-100x below anything measured here, so the conclusion is not sensitive to the extrapolation unless damage falls by two orders of magnitude.

**Caveats:** (1) Sampled, not exhaustive: standard errors are the sampling errors of the mean over 50-250 locations per class; the m = 6 point has 80-216 samples per class. (2) Single faults only (first order); pairs of faults, correlated faults, leakage and non-Pauli noise are not modelled. (3) Worst-case thresholds fix the gate structure; random thresholds were not injected. (4) Phase-gradient and KL circuits were not injected; E901/E903 apply the Vasconcelos damage classes to them as an assumption. (5) The damage is relative to the fault-free output of the same circuit, whose own synthesis error eps (about 0.05-0.4 at m <= 6) is part of both runs and does not enter the difference. (6) Faults on measured qubits after the measurement (reset errors) are not injected separately; their effect is the same as a fault in the next allocation of that qubit, which is counted as an ordinary location.
