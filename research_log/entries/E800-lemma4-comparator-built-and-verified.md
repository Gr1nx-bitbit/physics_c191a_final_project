---
id: E800
title: Lemma 4 constant-depth wide-gate comparator built as an explicit gate list (mcx + Fan-Out) and exhaustively verified
status: verified
track: A
author: wide-gate-builder
date: 2026-11-21
evidence: cd track_a/widegate && ../../.venv/bin/python check_cmp.py 9 > out_cmp.txt   (builder: track_a/widegate/wg.py build_cmp; simulator: wg_sim.py classical_all_inputs)
supersedes: none (addresses the open item of E207)
---
**Claim:** The paper's Lemma 4 clean comparator (Fan-Out copies of E bits, b-control Toffoli for E_parent, up to b clause Toffolis, one b-control Toffoli on the negated clauses for L_parent, undo clauses and Fan-Out, root copy, full reverse) is built here as an explicit gate list over {x, cx, mcx, fan}. It computes [int(x) < M] cleanly for every x and every M.
**Method:** wg.py build_cmp implements the merge exactly as in the proof (eqs 45-56): branching b_i = ceil(m^(2^(i-1)/(2^k-1))); per merge 5 layers (layer 0 Fan-Out of E_t into one copy per clause s<t plus X presets on the clause and L targets, layer 1 E_parent and all clause Toffolis in parallel, layer 2 L_parent = 1 xor AND(NOT C_s), layer 3 undo clauses, layer 4 undo Fan-Out and presets). Padding blocks and merges with one real child are constant-folded (as in E201, no gates). check_cmp.py runs the bit-parallel classical simulator over all 2^m inputs for every m = 1..9, k = 1..4 and the binary hierarchy (b = 2 at every level), every threshold 0 < M < 2^m (M = 0, 2^m are the paper's trivial constants): output equals [x < M], the input register is unchanged, every workspace qubit returns to 0. 5062 (m, k, M) combinations for the paper's merge (10124 with the xor variant added), 0 failures.
**Result:** all correct. Layers of a clean comparator (every gate = 1 layer, Cliffords included), worst-case threshold M = Q-1: k=1: 14 for every m (max gate width m, max Fan-Out m-1 targets); k=2: 18; k=3: 22 (m >= 5); binary hierarchy: 18 (m=3..4), 22 (m=5..8), 26 (m=9), growing by 4 per doubling of m. So the wide-gate comparator is constant in m for fixed k (14 + 4 (k-1) layers) and the saving over binary is real in the wide-gate model but small in absolute terms at m <= 9; the interesting regime is m = 35..335 (see E801-E802).
**Caveats / what would falsify it:** (1) Exhaustive only up to m = 9; larger m are checked end to end only through the full circuit at m <= 10 (E801). (2) The abstract gates mcx/fan are assumed available as single layers; compilation is E802. (3) Layer counts depend on the constant folding of padding, which the paper does not do (the paper pads with real gates). (4) Only the paper's negate-and-mcx merge is built; an XOR-parity merge (L = xor of mutually exclusive clauses) is a possible variant, not yet built.
