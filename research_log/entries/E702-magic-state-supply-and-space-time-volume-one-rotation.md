---
id: E702
title: one rotation: with factories and qubits counted, no construction beats gridsynth in volume (30-135x worse for Vasconcelos, 8-64x for phase gradient); wall-clock wins cost 14-300x more qubits
status: modelled
track: A
author: ft-modeler
date: 2026-11-21
evidence: cd track_a/ftmodel && ../../.venv/bin/python run_e702.py && ../../.venv/bin/python report_e702.py   (e702.json, e702_report.txt; figure figures/e702_pareto.png)
supersedes: none
---
**Claim:** Including magic-state factories (Litinski 15-to-1, 4620 qubits and 42.6 cycles per state), storage and data patches, gridsynth has the smallest space-time volume at every eps and in every hardware model tried (one rotation, tau_r = 10, self-consistent distance). The constructions can be faster, but only at 14x (ripple phase gradient) to 70x (one-comparator) the physical qubits, and the one catalyst-supplied KL online step is the only near-tie in volume (1.4-1.6x in the Pauli-based model).

**Method:** for each method and eps in {1e-3, 1e-6, 1e-10, 1e-20, 1e-40}, sweep N_f = 1..4096 factories (model.frontier), take the fewest factories within 5 percent of the unlimited-supply critical path ("time-optimal"), the minimum-volume point, and the minimum-qubit point. Three latency models of E700 at tau_r = 10.

**Result at eps = 1e-10 (ratio to gridsynth; time-optimal point: wall-clock t, qubits Q; minimum volume V):**
| model | method | tokens (T) | logical qubits | t/t_gs | Q/Q_gs | V/V_gs |
|---|---|---|---|---|---|---|
| SC-LS | gridsynth | 102 | 1 | 1 (4385 cycles) | 1 (6.3e3) | 1 (2.8e7) |
| | one-comparator | 1444 | 203 | 2.60 | 53 | 136 |
| | paper | 2504 | 436 | 2.99 | 115 | 335 |
| | ripple PG | 136 | 105 | 3.42 | 18.7 | 64 |
| | DKRS PG | 1192 | 132 | 1.66 | 35 | 56 |
| | KL (catalyst free) | 144 | 108 | 0.28 | 34 | 7.5 |
| SC-PBC | gridsynth | 102 | 1 | 1 (2172) | 1 (1.1e4) | 1 (2.4e7) |
| | one-comparator | 1444 | 203 | 0.72 | 71 | 31 |
| | paper | 2504 | 436 | 0.72 | 151 | 70 |
| | ripple PG | 136 | 105 | 0.75 | 14 | 8.3 |
| | DKRS PG | 1192 | 132 | 0.63 | 63 | 22 |
| | KL (catalyst free) | 144 | 108 | 0.02 | 82 | 1.6 |
| NA | one-comparator | | | 1.01 | 50 | 31 |
| | DKRS PG | | | 0.76 | 45 | 21 |
| | KL | | | 0.08 | 57 | 2.4 |
Other eps (Pauli-based): at 1e-40 gridsynth needs 402 T; one-comparator is 0.24x in time at 236x qubits and 42x volume, DKRS 0.23x at 193x and 32x, ripple 0.76x at 42x and 31x, KL 0.004x at 314x and 1.4x. At 1e-3 ripple PG is 0.85x in time at 4.9x qubits and 4.2x volume. Lattice surgery at 1e-40: one-comparator 0.84x in time at 212x qubits, 179x volume; DKRS 0.58x at 131x, 77x.
Magic-state demand: the one-comparator circuit consumes 1444 states in about 1500 cycles (Pauli-based), i.e. needs 128 factories (5.9e5 qubits) to run at its critical path; gridsynth needs 2.
Volume even with free magic states (data patches only, factory cost 0): vas_one 74x (Pauli-based), 354x (SC-LS) the gridsynth data volume at 1e-10; ripple PG 41x / 248x; DKRS 43x / 150x; KL 0.8x (Pauli-based; 0.5x at 1e-40), 16x (SC-LS), 3.3x (NA). So volume does not cross for any non-catalytic construction however cheap the factories are; this is the qubits x time argument of E206 reproduced with concrete tiles, and it is robust to the T-state cost.
**Mechanism:** gridsynth uses one logical qubit; every construction uses 100-1700 (E204/E302/E304) and the 15-to-1 factory is about 5 logical-qubit-times of footprint per state, so T-count and qubit count both lose.
**Caveats / what would falsify it:** (1) Warm-start factories (steady state); a cold start adds t_f = 43-128 cycles to every time. (2) Factory table is for surface code at p = 1e-3 (Litinski Table 1); no cultivation or other newer protocols. (3) The self-consistent d is small (9-17) because the circuits are short. (4) KL excludes catalyst preparation, which by E305 is 2^b scale; any KL volume number here is a floor. (5) Tile layout 2n + sqrt(8n) + 1 per logical qubit is Litinski's block estimate, applied to every circuit alike; it penalises wide circuits by about 2.2x versus a pure patch count, which does not change a 30-300x gap. (6) Time/lower-bound quality: E700 item 4.
