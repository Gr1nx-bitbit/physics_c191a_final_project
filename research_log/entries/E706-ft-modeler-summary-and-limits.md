---
id: E706
title: ft-modeler summary: where depth matters, where volume matters, what was not done
status: modelled
track: A
author: ft-modeler
date: 2026-11-21
evidence: see E700-E705 (track_a/ftmodel/*; verify_ftmodel.py for the machinery checks)
supersedes: none
---
**Headline answers to the three questions in the assignment.**
1. *Runtime with stated costs (E701).* The total-depth crossover of E203/E206 (1e-21 .. 1e-81) was a unit-latency statement. With concrete costs and unlimited magic states and qubits, the one-comparator circuit beats gridsynth in wall-clock below 1e-6 (Cliffords free, Pauli-based), 1e-9 (neutral-atom transversal, tau_r = 10), 1e-24 (lattice surgery, tau_r = 10; range 1e-13 to 1e-27 for tau_r = 100 .. 1). What decides it is Clifford cost, not measurement latency. The DKRS phase gradient crosses earlier than Vasconcelos by 1 decade (Pauli-based), 2 (neutral atom) and 9 (lattice surgery); ripple phase gradient crosses only in the Pauli-based model (and neutral atom at tau_r >= 30). KL (catalyst supplied) is faster at all eps.
2. *Magic-state supply and volume (E702).* A construction that is faster has to be fed its T gates in fewer cycles: 128 factories for the one-comparator circuit (Pauli-based) vs 2 for gridsynth at 1e-10. Space-time volume including factories is 8x (ripple PG, Pauli-based) to 335x (paper circuit, lattice surgery) gridsynth's; with free magic states the data volume alone is 41-1000x. No crossover in volume exists for Vasconcelos or phase gradient at any eps in 1e-3..1e-40 in any model, and the ratio grows with eps -> 0 (T-count ratio 12-15x, qubit ratio growing like m). The only near-tie is the catalyst-supplied KL step: 1.4-1.6x (Pauli-based), below 1 only if factories are 10x cheaper (E705) and catalysts are free.
3. *Amortization (E703, E704).* For n different angles nothing amortizes (shared gradient register: same 4b T per rotation, 69 logical qubits per rotation). For n identical angles, popcount + log2 n rotations cuts T 20-25x and beats n gridsynth rotations in volume by 1.4-2.8x for n = 3..1000 when Cliffords are cheap; it loses in lattice surgery for n >= 30. That regime is gridsynth with classical arithmetic, not any of the constructions under study.

**Robustness.** Verdicts that hold in every model and every sensitivity tried: no non-catalytic construction wins in volume (n = 1: 8-335x; n up to 1e4 with private resources: 8-340x; shared tree: 15-130x); wall-clock wins always cost at least 14x the qubits (ripple PG, Pauli-based) and typically 50-300x. Verdicts that depend on assumptions: the wall-clock crossover eps (Clifford cost, tau_r, merging of Cliffords in the gridsynth word: 3 decades); KL volume (factory cost).

**Corrections to earlier statements.** (a) REPORT's "T-depth crossover 1e-3..1e-6 and total depth 1e-21..1e-81" are unit-latency numbers; for hardware latencies see E701. (b) E206's list of crossovers "never in qubits x T-depth" is confirmed and extended to qubits x time including factories. (c) E302/E306 stated that a ripple phase gradient already matches the Vasconcelos T-depth with 10x fewer T; in wall-clock it is about equal to the one-comparator circuit under Pauli-based accounting (0.67x vs 0.65x of gridsynth at 1e-10, with 5x fewer qubits: 14x vs 71x gridsynth's), and slower under lattice surgery (2.65x vs 2.03x).

**Not done / skipped (honest list).**
- No routing, connectivity or Pauli-product conflict model; Pauli-based rows are lower bounds on time. A congestion model might move the Pauli-based crossover toward the lattice-surgery one.
- Gridsynth baseline is the ancilla-free serial word; parallelized or ancilla-assisted single-qubit synthesis not modelled (would shift crossovers to the right).
- Catalyst preparation for KL and gradient preparation for phase gradient excluded from steady-state numbers (E305: 2^b scale for the Section-5 catalyst; QPE route not costed).
- Sequential single-register phase gradient and a sequential shared KL catalyst were not run.
- The shared-gradient tree for n = 3000, 1e4 is an extrapolation (<1 percent in time at n = 1000, up to 35 percent optimistic in volume).
- Hardware numbers are assumptions (E700); only the factory table is from the literature (Litinski Table 1, read from the PDF). No neutral-atom factory data; no magic-state cultivation, no qLDPC architectures.
- No end-to-end diamond-norm simulation of the popcount layer; the popcount circuit is checked classically.
- Layer error budget: per-rotation precision eps with union bound n eps assumed, not varied in the main runs (the popcount "union" variant is the only place it enters).
- Vasconcelos rows use worst-case thresholds, hoisted T|+> preparation as factory states, no E_hi copy (E201); other Toffoli styles ('std', AMM) were lowered but not used in these results.

**What I would do next.** (1) Add a Pauli-product congestion model to the Pauli-based rows (this is the largest uncertainty in the wall-clock crossover). (2) Build a Wallace-tree popcount with a log-depth final adder and see whether lattice-surgery volume goes below 1. (3) Cost the QPE-based KL catalyst factory and put KL on the same volume table. (4) Include ancilla-parallel gridsynth as a stronger wall-clock baseline. (5) Feed E800-block wide-gate circuits (if built) through this scheduler.
