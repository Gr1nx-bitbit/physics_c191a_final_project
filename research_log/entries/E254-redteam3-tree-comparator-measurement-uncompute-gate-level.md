---
id: E254
title: Lemma-3 tree comparator with beta-dependent threshold bits and measurement-based AND uncompute simulated at gate level (m=2,3,4): equals the ideal OAA block, workspace clean, all outcomes
status: verified
track: A
author: red-team-verifier (wave 3, second instance)
date: 2026-11-21
evidence: cd track_a/redteam3 && ../../.venv/bin/python verify_res3.py 3 4 && ../../.venv/bin/python verify_res3_m4.py (verify_res3_out.txt: m=2..4 first run, verify_res3_pools_out.txt: m=2,3 with 4 pools, verify_res3_m4_out.txt)
supersedes: none (closes the caveat of E250: ripple chain instead of the compiled tree, no measurement-based uncompute)
---
**Claim tested (target 3):** the circuit actually counted in E252 (balanced tree comparator, leaf threshold bits as ANF Boolean functions of (b0,b1,g=b1b0) via CNOT fan-out copies, Gidney AND with H/measure/classically controlled CZ uncompute, in-place E leaves, scratch qubit reuse, R0 on m+2 qubits, T^dag/CS/S^dag/CZ branch phases) implements Amp(W) = W R0 W^dag R0 W of the four-type SELECT exactly.
**Method:** res3.py builds the gate list; circ.compile_circ(...,'gidney') expands every AND to the Gidney T-gadget (4 T) and every uncompute to H, mid-circuit measurement and a CZ applied only on outcome 1; circ.simulate (sparse state vector, random measurement outcomes, asserts that every AND target is fresh) is run on EVERY computational basis input of (sys, beta, x) and compared with an independent dense ideal Amp(W) built from the definition (H^(m+2), phase (-1)^[x<M_beta] diag(omega^-j, omega^j), R0). Workspace must return to |0> on every branch. Threshold sets: (Q,0,Q,0), (0,0,0,1), (Q,Q,Q,Q-1), equal (3,3,3,3), (0,Q,0,Q), (Q-1,0,0,0), (1,1,2,2), random in [0,Q] (the degenerate set with all four M_j = Q is skipped: the comparator is then constant 1). fan-out copies 1 and m; pools lifo, none (m<=3: also fifo, phase; m = 4: fifo, phase with fan 1, 4 on 6 sets). Negative control: the same circuit against an ideal with M_2 changed by 1 differs by 0.18.
**Result:** max |simulated - ideal| over all basis columns: 1.8e-15 (m=2), 2.3e-15 (m=3), 3.1e-15 (m=4; 3.2e-15 for fifo/phase pools); workspace leakage exactly zero (asserted); includes thresholds 0 and Q, equal thresholds. Measurement outcomes are random, so both outcome branches of the feed-forward CZ were exercised (the simulator's 'mu' samples the outcome; fixed-seed per run, many measurements per circuit, each of the ~50 ANDs per W).
**Verdict:** SURVIVES. The tree comparator with beta-dependent thresholds and the measurement-based uncompute are correct at m <= 4; the resource count of E252 is the count of this verified generator at m = 19.
**Caveats:** m <= 4 only (sparse simulator, 96 allocated qubit ids at m = 4 with no reuse); the schedule-level claim (depths) is not a simulation; for m >= 5 the tree shape differs only by size; the R0 construction for odd and non-power-of-two widths is exercised by m = 2..4 (m+2 = 4, 5, 6).
