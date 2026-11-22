---
id: E701
title: wall-clock crossover with gridsynth (unlimited magic states and qubits) ranges from 1e-6 to 1e-27 depending on the Clifford cost model; measurement latency matters less than Clifford cost
status: modelled
track: A
author: ft-modeler
date: 2026-11-21
evidence: cd track_a/ftmodel && ../../.venv/bin/python run_e701.py && ../../.venv/bin/python report_e701.py   (e701_cp.json, e701_report.txt; 42 s; figure figures/e701_wallclock_ratio.png)
supersedes: refines E206 (total-depth crossover) for concrete hardware latencies
---
**Claim:** If wall-clock is the only metric (magic states and qubits unlimited), the Vasconcelos circuits beat gridsynth below an eps that depends mostly on how expensive Clifford gates are, and only weakly on the reaction time: about 1e-6 (Pauli-based, Cliffords free) to 1e-27 (lattice surgery, CNOT = 2d). E206's single number 1e-21 (unit latency, 1 layer per measurement) is one point of this range. The arithmetic baselines with a log-depth adder (DKRS phase gradient) cross earlier (1e-5 to 1e-16); ripple-adder phase gradient crosses only in the Clifford-free model.

**Method:** every method rebuilt at k = 2..100 (eps = 10^-k; Vasconcelos m = ceil(log2(c/eps)), c = 2.0 / 2 sqrt 2; phase gradient b from eps/2; gridsynth at requested 2 eps), critical path under 46 latency settings (E700 sets, d = 11/17/25, tau_r = 1/3/10/30/100). Entry = smallest k such that the method is faster for all k' >= k up to 100.

**Result (k; construction faster for eps <= 10^-k; one-comparator vas_one / paper vas_paper / pg_ripple / pg_dkrs; kl = online step with catalyst supplied, faster at all eps):**
| model | vas_one | vas_paper | pg_ripple | pg_dkrs |
|---|---|---|---|---|
| unit, meas = 1 / 3 / 10 / 30 layers | 21 / 23 / 40 / 81 | 20 / 23 / 33 / 78 | never | 9 / 9 / 10 / 20 |
| SC lattice surgery d = 17, tau_r = 1 / 10 / 100 | 27 / 24 / 13 | 27 / 24 / 12 | never | 16 / 15 / 8 |
| neutral-atom transversal, tau_r = 1 / 10 / 100 | 17 / 9 / 7 | 17 / 9 / 6 | never / never / 2 | 11 / 7 / 5 |
| Pauli-based (Cliffords free), any d, tau_r | 6 | 6 | always (k <= 2) | 5 |
(unit row: E206 reported 21/24/34/81 for vas_one; the 40 vs 34 at meas = 10 is the non-monotone noise E206 mentions plus the 13-layer calibration offset of E700.)
Critical-path counts at 1e-10 (T and measurement links with Cliffords free = "beats"): gridsynth 102, one-comparator 66, paper 60, ripple 68, DKRS 58, KL online 2; T-depth alone (E202 hoisted): 102 / 33 / 30 / 34 / 57 / 1. Wall-clock ratio to gridsynth at 1e-10: lattice surgery d = 17, tau_r = 10: vas_one 2.03, pg_ripple 2.65, pg_dkrs 1.29, kl 0.26; Pauli-based: 0.65, 0.67, 0.57, 0.02; neutral atom tau_r = 10: 1.00, 1.17, 0.75, 0.08. At 1e-100 (Pauli-based) vas_one is 0.1x, i.e. the ratio keeps falling like 1/log.
**Mechanism:** the Vasconcelos circuit has total depth about 440 layers at 1e-10 but only about 66 T-plus-measurement links; gridsynth has 102 T gates and about 150 single-qubit Cliffords between them. Whoever charges Cliffords (CNOT = 2d in lattice surgery) pays for the 360 Clifford layers; whoever does not, sees the 66 vs 102 beats. The reaction time tau_r enters both sides roughly in proportion to beats, so it moves the crossover by a few decades (13-27 in lattice surgery), not by tens.
**Caveats / what would falsify it:** (1) Unlimited T-state supply and qubits: E702 shows the price. (2) The Pauli-based row ignores Pauli-product routing conflicts for the 30-60 simultaneous rotations per layer, so it is a lower bound on time; real systems sit between the lattice-surgery and Pauli-based rows. (3) Gridsynth letter-by-letter cost; with maximal Clifford runs merged into one gate gridsynth is 14-15 percent faster in lattice surgery (E704d). (4) KL ignores catalyst preparation (E305: 1e11 qubits at 1e-10 by the Section-5 route; phase-estimation route not costed). (5) Single rotation; n rotations in E703/E704.
