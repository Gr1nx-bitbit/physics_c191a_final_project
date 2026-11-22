---
id: E703
title: n = 1..1e4 rotations with different angles: sharing a phase-gradient register (carry-save tree) or a catalyst gives no volume or wall-clock win over n independent gridsynth rotations
status: modelled
track: A
author: ft-modeler
date: 2026-11-21
evidence: cd track_a/ftmodel && P_BUDGET=1e9 OUT=e703_L1.json EPSL=1e-10 ../../.venv/bin/python run_e703.py && ../../.venv/bin/python run_e703.py && ../../.venv/bin/python report_e703.py && ../../.venv/bin/python check_extrap.py   (e703_L1.json single-level factory policy; e703.json with the T-state error budget policy for eps 1e-6/1e-10/1e-20; about 2 + 4 min; figure figures/e703_volume_vs_n.png)
supersedes: none
---
**Claim:** For n rotations with n different angles (a layer in an application circuit), no construction I could build beats n gridsynth rotations in space-time volume at any n up to 1e4, and none beats them in wall-clock at equal qubits. Sharing one phase-gradient register between all n rotations does not amortize anything: T-count per rotation stays 4b (about 134 vs gridsynth 102), qubits per rotation about 69, and time is 1.4-2x (Pauli-based) to 5x (lattice surgery) the single-rotation time.

**Method:** per-rotation precision eps = 1e-10 (layer error budget n eps, union bound); n in {1, 3, 10, 30, 100, 300, 1e3, 3e3, 1e4}; models SC-LS, SC-PBC, NA at tau_r = 10.
- Independent copies (gs, vas_one, pg_ripple, pg_dkrs, kl): the single-rotation circuit run in lockstep n times, sharing N_f factories (sched.supply_avail per_copy = n). Private gradient register per rotation (gradient preparation excluded, steady state); one catalyst per rotation supplied free.
- **Shared gradient register (new construction, circuits.build_pg_shared, verified in E700):** G += sum_i q_i c_i mod 2^b for n data qubits: fan-out of q_i into the set bits of c_i, a Wallace tree of full adders (one Gidney AND each) reducing every column to at most 2 bits, G += S then G += C with the verified ripple or DKRS adder, then everything uncomputed by measurement. Explicit gate lists scheduled for n <= 1000; n = 3000 and 1e4 from the fit cp(n) = a + c log2 n (checked: error under 1 percent at n = 1000 from the n <= 300 fit, check_extrap_out.txt) with an analytic factory model that is up to 35 percent optimistic for volume.
- Not built or run: strictly sequential adders into one register (batch = 1; the constructor exists, results were not generated), one shared catalyst used sequentially by KL (would cost n times the 49-layer online step; not run).

**Result (eps = 1e-10, single-level factory for all, ratio to gridsynth x n; V = minimum volume, t = time-optimal wall-clock):**
| model | vas_one V | pg_ripple V (t) | pg_dkrs V (t) | shared DKRS tree V (t) | KL, catalyst free V (t) |
|---|---|---|---|---|---|
| SC-LS, n = 1 / 100 / 1e4 | 136 / 217 / 287 | 64 / 104 / 141 (3.4x) | 56 / 83 / 106 (1.7x) | 56 / 98 / 129 (1.7 / 4.6 / 5.7x) | 7.5 / 12 / 16 (0.28x) |
| SC-PBC, n = 1 / 100 / 1e4 | 31 / 54 / 73 | 8.4 / 13 / 19 (0.75x) | 22 / 29 / 36 (0.63x) | 22 / 20 / 20 (0.63 / 1.5 / 1.7x) | 1.6 / 1.9 / 2.1 (0.02x) |
| NA, n = 1 / 100 / 1e4 | 31 / 41 / 51 | 9.2 / 13 / 17 (1.2x) | 21 / 26 / 29 (0.76x) | 21 / 17 / 16 (0.76 / 2.0 / 2.4x) | 2.4 / 2.9 / 3.4 (0.08x) |
No entry is below 1 in volume. Relative to private DKRS copies the shared tree is about 1.8-1.9x better in volume at n = 1e4 in the Pauli-based and neutral-atom models (it avoids the 1192-T log-depth adder per rotation) and 0.8x (worse) in lattice surgery, and stays 15-130x above gridsynth everywhere. Its critical path at n = 1000 (DKRS, d = 15) is 22.9 k cycles in lattice surgery, 3.7 k Pauli-based, 3.1 k neutral-atom, versus 4.4 k / 2.2 k / 1.4 k for one gridsynth rotation (d = 11); growth is logarithmic in n (fit residual under 1 percent). With the T-state error budget policy (e703.json) the ratios jump when gridsynth x n crosses N_T about 2.2e5 (n about 2200) and has to use the two-level factory; that is a discrete-factory artifact, not an amortization effect (tables in e703_report.txt).
KL: V stays 1.6-2.1x (PBC), 2.4-3.5x (NA), 7.5-18x (SC-LS) above gridsynth for all n, at 0.02-0.3x the time, and only with a free catalyst per rotation (E305: the Section-5 catalyst is 2^b qubits).
**Why nothing amortizes:** the amortizable part of phase gradient is the gradient state (3884 T at 1e-10, E302), a one-time cost that is already excluded here; what remains per rotation is the controlled-constant addition, 4b T gates versus gridsynth's 3.02 log2(1/eps) + 2.7, independent of n. A carry-save tree compresses n operands with n b full adders, the same count as n separate additions.
**Caveats / what would falsify it:** (1) Lockstep copies is an idealization (no stagger benefit, none lost). (2) The shared tree uses b-bit fan-out copies of every data qubit; a cleverer layout that adds the small rotations into fewer columns would lower its qubit count (not tried). (3) Gradient preparation (one-time) and KL catalyst preparation are excluded, so both PG-private and KL numbers are floors; with preparation counted a single use of PG costs 4020 T vs 102. (4) n = 3000, 1e4 for the shared tree are extrapolations (see Method).
