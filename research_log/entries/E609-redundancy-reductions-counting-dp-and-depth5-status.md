---
id: E609
title: more redundancy rules (HH, CXCX, H-then-CX-target, ASAP layering) cut the d=4 circuit count 9.3x and push forced depth up at 1e-3 and 1e-6, but not at 1e-10; exhaustive depth 5 not done
status: verified
track: B
author: track-b-researcher
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python count_dp2.py 1 5 ; ../.venv/bin/python verify_dp2.py HT 3 ; for d in 1 2 3; do ../.venv/bin/python verify_dp3.py HT $d chk; done ; ../.venv/bin/python count4_rules.py chan (6 s, 12 procs; log track_b/out/count4_rules.log) ; ../.venv/bin/python forced_new.py
supersedes: refines E600 (R1-only counts); E601 channel counts unchanged
---
**Claim:** (Task b.) Rules, all of which delete a gate or move one gate one layer earlier, so a minimal circuit (fewest gates, then smallest sum of layer indices) of any channel obeys all of them at once (cone-trim and relabel afterwards): R1 (E600); HH (two H consecutive on a wire, idles skipped, cancel); CXCX (identical CX consecutive on both wires cancel); Hx (a non-data wire whose first gate is H and second is a CX TARGET: |+> is an X eigenstate so that CX is the identity, new rule, analogue of R1); ASAP (every gate at time layer t >= 2 has a wire acted on in layer t-1, else shift it earlier: this removes idle-slot placement redundancy). Counts (circuits x data choices, HT) and distinct channels they produce:
| d | R1 | +HH | +HH,Hx,CXCX | +ASAP | all five | channels from all-five circuits | true channels (E601) |
|---|---|---|---|---|---|---|---|
| 1 | 7 | 7 | 7 | 7 | 7 | 6 | 6 |
| 2 | 58 | 56 | 42 | 53 | 37 | 15 | 15 |
| 3 | 2383 | 2112 | 1008 | 1965 | 814 | 48 | 48 |
| 4 | 2,426,738 | 1,804,481 | 379,601 | 1,654,725 | **261,717** (2^18.00) | **235** | 235 |
(d<=3 all rule sets lose no channel; d=4 only the all-five set was simulated: 235 = E601, so nothing was lost.) HH alone is also a DP: `count_dp2.py` (state (W, #dead, #H-class)) gives 7, 56, 2112, 1,804,481 (equals the explicit counts; verify_dp2.py) and **934,620,800,776 = 2^39.77 at d=5** (R1 only: 2^40.65), so it is a valid superset count at d=5. The other three rules do not have a DP; they are explicit enumeration only (d<=4).
**Forced depth (needs log2 count >= log2(pi/arcsin(2 eps)); exact explicit counts d<=4):** all-five counts give forced depth 4 at 1e-3 (R1: 3; sde E603: 3) and **5 at 1e-6** (R1: 4; sde: 5), for every eps < 1.9e-3 resp. < 6.0e-6. At 1e-10 the bits needed are 33.87 and the d=5 count must drop to < 2^33.87: from the HH-DP value 2^39.77 that is a factor 59.5. The all-rules/HH ratios at d=2,3,4 are 1.5, 2.6, 6.9; extrapolating the growth of this ratio (x1.7, x2.7) suggests about 20-40x at d=5, i.e. just short of 59.5, so I expect forced depth at 1e-10 to stay 5 with these rules (modelled extrapolation, not computed). Equivalent statement: forced depth 6 at 1e-10 by counting would need either all rules at d=5 plus ~2x more redundancy, or an exact d=5 channel count.
**Exhaustive depth 5 over {H,T,CX}: NOT done (inconclusive).** The all-five count at d=5 is estimated at 1e10-1e11 circuit/data pairs (R1: 1.7e12 / ~30-60), far beyond a Python dense-simulation enumerator in this session; meet-in-the-middle (dedupe the 2-layer prefix states) was not implemented. A sampling estimate of the d=5 reduction factor was considered but a single d=5 prefix with 16 wires already costs minutes, so no sample was taken. The true channel count at d=5 is therefore still only bounded below by the sampler of E605 (>= 666) and above by 2^39.77.
**Caveats:** rule soundness is an argument (each rule keeps the channel and shrinks the lexicographic potential) plus the exhaustive agreement of channel sets at d<=4; it is not a formal proof for the data-wire corner cases (the data wire is exempt from the R1/Hx deletions, as coded in verify_dp2.classify). CZ/X/Y variants (full gate set) and S, Sdg, Tdg sets were not re-reduced (their gate relations are richer: S^2=Z etc.), only HT. T^8=I and commutations of T with a CX control were not used: T^8 needs d>=8; commuting a T through a CX control changes which layer slots are free and would need a layered rewrite.
