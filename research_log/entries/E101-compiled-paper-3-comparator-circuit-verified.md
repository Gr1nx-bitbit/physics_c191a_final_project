---
id: E101
title: The paper's original 3-comparator circuit (Thm 8) compiled and simulated end to end, three scheduling variants
status: verified
track: A
author: circuit-compiler
date: 2026-11-21
evidence: cd track_a/compile && ../../.venv/bin/python check_paper.py 4 7 3 && ../../.venv/bin/python check_configs.py 4 8 3 && ../../.venv/bin/python check_big.py paper 10 2   (out_paper.txt, out_configs.txt, out_big.txt)
supersedes: none
---
**Claim:** W = H_A L^dag SELECT L H_A with three threshold comparators M0 = n0, M1 = n0+n1, M2 = n0+n1+n2, one-hot interval bits e0..e3 (e0 = t0, e1 = t0^t1, e2 = t1^t2, e3 = 1^t2) and SELECT = Z_e1 Sdg_e2 CZ_{e2,s} S_e3 CZ_{e3,s} is compiled (track_a/compile/build_paper.py) in three comparator schedules: `seq` (three clean comparators on one shared workspace, as in the paper text), `par` (three disjoint workspaces, roots copied to t_j) and `persist` (trees stay alive across SELECT, interval bits built from the roots). All reproduce the closed form E = sqrt(2 - 2 alpha(|z|) cos(arg z - theta/2)) with workspace clean.
**Method:** same simulator and comparison as E100; z = ((n0-n1) + i(n2-n3))/2^m with both the paper's largest-remainder rounding and the lattice rounding of verify_block.tight_ns; thetas random plus 0, pi, 2pi, 3pi (constant thresholds M = 0 or Q are folded into X gates / omitted comparators).
**Result:** check_paper.py (m=4..7, 7 angles, 2 roundings, 3 variants, std7 unitary / gidney unitary / gidney measurement uncompute): 504 runs, max |sim - closed| = 4.8e-14, leakage 0. Also covered by the 1125 runs of check_configs.py (m <= 8, all configurations incl. fast-merge and spine-pruned) and check_big.py paper m = 8, 9, 10 (qubits up to 104), agreement <= 2e-13.
**Caveats / what would falsify it:** Constant folding of the zero padding of the tree to a power of two is always applied (the compiled paper circuit is the "pruned" one; a literal padded tree would have extra gates). Simulator limit 124 qubits, so paper variants at m >= 12 are compiled and costed but not simulated.
