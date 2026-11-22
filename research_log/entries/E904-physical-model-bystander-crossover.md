---
id: E904
title: Physical (non-error-corrected) model: a shallower ancilla circuit beats gridsynth in total failure only for N* ~ 5e2-1e5 idle bystander qubits, below eps ~ 1e-17, and only if p <~ 1e-6
status: modelled
track: A
author: noise-modeler
date: 2026-11-21
evidence: cd track_a/noise && ../../.venv/bin/python run_physical.py   (out_physical.txt sections 4-6; figures/fig2_bystander_Nstar.png)
supersedes: none
---
**Claim:** In the physical model of E901 (rates per gate and per idle qubit-layer, no error correction), a rotation circuit that is shallower than gridsynth saves idle error on N bystander data qubits. Break-even N* = (Lambda_m - Lambda_gs) / (p_idle (D_gs - D_m)) (the same eps for both). N* does not depend on p (all rates scale with p); it scales as 1/(p_idle/p). The crossover exists only where the circuit is shallower than gridsynth and, because N* p_idle D_gs is not small unless p is tiny, only for very small p.

**Method:** `physical.py`/`run_physical.py` (assumptions A1-A6 in the docstring): p_1q = 0.1 p, p_idle = 0.1 p, p_meas = p, every fault fatal (w = 1), unit-layer depths from E900, measurement latency wmeas = 1 (E203 convention) or 10.

**Result:**
- Depth crossover with gridsynth (E900): one-comparator below eps = 1e-17.6, four-type 1e-16.7, paper circuit 1e-17.6 at wmeas = 1; below about 1e-30..1e-34 at wmeas = 10 (the Vasconcelos circuits pay 10x per uncompute level). Log-depth phase gradient: 1e-8.7 (1e-9.5 at wmeas = 10). Kim-Laakkonen (catalyst free): always. Ripple phase gradient: never.
- N* (wmeas = 1, p_idle/p = 0.1): one-comparator 1.3e5 (eps 1e-20), 1.5e3 (1e-30), 1.3e3 (1e-40), 9e2 (1e-60); four-type 5.4e3 / 8.5e2 / 7.5e2 / 5.5e2; log-depth phase gradient 2.7e3 (1e-10), 4.5e2 (1e-20), 3.1e2 (1e-60); KL step 52 (1e-10) to 170 (1e-60). N* grows as the idle error shrinks, roughly 4x per decade of p_idle/p near 0.1-0.01 and about 8x per decade below (eps = 1e-30, one-comparator: 1.1e3, 1.5e3, 5.7e3, 4.7e4 for p_idle/p = 1, 0.1, 0.01, 0.001; four-type 0.6e3, 0.85e3, 3.5e3, 3.0e4; Fig. 2), because the gate-fault term of the extra circuit does not shrink with p_idle.
- Feasibility: the total failure at the break-even point is at least the extra fault count of the ancilla circuit (Lambda_m - Lambda_gs, thousands of p). For that failure to stay below 10% the physical rate must be p <= 9e-7 (one-comparator, 1e-30), 1.6e-6 (four-type), 3.9e-6 (log-depth PG), 1.2e-5 (KL), i.e. below the error rate of any non-error-corrected hardware. At p = 1e-4 the 'crossover' lies at total failure 1 (meaningless).
- At wmeas = 10 the depth crossover moves to 1e-30..1e-34 and N* grows; at p_idle = 0 (perfect idling) nothing ever crosses (single-rotation ratio >= 2.05, E901).

**Interpretation:** the Vasconcelos advantage in the physical model is an idle-error argument, and a non-fault-tolerant machine cannot be run in the regime where it matters. In the fault-tolerant model the same idea reappears with logical idle errors and the break-even lands at N* ~ 1e2-1e4 (E903).

**Caveats / what would falsify it:** every fault weighted 1 (pessimistic); with the measured damage weights (E902) all Lambda shrink by a similar factor for the ancilla circuits and for the bystanders, which moves N* only through the ratio of damage weights (see E902 for the numbers); the bystander weight w_by = 1 (a fault on a bystander always matters). p_idle is the free parameter and is usually the least known (E901 section 3 varies it over 0-1 p).
