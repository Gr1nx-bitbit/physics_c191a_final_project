---
id: E109
title: Circuit-compiler scope, what was not done, and pitfalls hit
status: inconclusive
track: A
author: circuit-compiler
date: 2026-11-21
evidence: track_a/compile/ (all scripts), out_*.txt there
supersedes: none
---
**Claim:** Summary of limits so nobody over-reads E100-E108.
**Done:** explicit gate lists for (a) the one-comparator circuit (b) the paper's 3-comparator circuit (3 schedules) at any m; end-to-end sparse simulation with workspace for m <= 16 (one comparator) and m <= 10 (paper, qubit limit 124); resource counts for m = 4..40 and 256 for the one comparator.
**Not done / limits:** (1) m = 35 circuits are not simulated (support 2^37 amplitudes is out of reach for this approach); correctness at m = 35 relies on the generator being the same code as at m <= 16, and on gate/depth counts that are structural. (2) Measurement outcomes and classical feed-forward are simulated but their latency is not counted. (3) Only two Toffoli implementations (NC 7T, Gidney 4T/0T); no T-depth-1 or AMMR Toffoli, no ancilla-parallel variants, no Clifford+T optimiser (gate cancellation, T-par). (4) No hardware routing/connectivity; ASAP scheduling in program order with unlimited parallelism. (5) Paper at m = 38 is costed but only m <= 10 is simulated. (6) The circuit with R0 on the m+1 register (beta included) and the global sign fixed by Amp is simulated, but the (XZ)^2 = -I sign correction is not appended (not needed for the error measure which includes the sign). (7) Rounding constants (1.95, 2.8) were not re-derived here; best_AB is used as given.
**Pitfalls hit (fixed, listed so they are not repeated):** int64 basis keys silently overflow above 63 qubits (paper_parallel at m >= 5 has > 63 qubits) giving amplitude garbage of order 1e46; fixed with two-word keys and an assert at 124 qubits. Measurement renormalised with 1 - p instead of the measured norm drifted and amplified numerical noise when the forced outcome is 0; fixed by renormalising with the actual selected norm. Amplitude pruning threshold lowered to 1e-15.
**Next steps I would do:** (a) build the AMMR T-depth-3 and T-depth-1 Toffolis and re-measure E103; (b) hoisting question: formulate the T-state prep as a resource and count the extra cost; (c) a stabiliser-tableau / ZX check of the Clifford skeleton at m = 35 to get a correctness check beyond m = 16; (d) the many-rotations amortisation (Track B's volume question), now that the per-rotation compiled counts exist.
