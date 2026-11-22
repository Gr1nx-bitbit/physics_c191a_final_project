---
id: E201
title: the "2 layers per merge level" and the 8x-from-obvious-optimizations story are wrong; pipelining plus keeping trees alive give nearly all of it, the CNOT copy of E_hi gains at most one layer per sweep
status: verified
track: A
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam && ../../.venv/bin/python ablation.py 38 && ../../.venv/bin/python dbg2.py | head -10   (ASAP-scheduled explicit gate lists, m = 38)
supersedes: none
---
**Claim (what I tested, from resource_model.py / REPORT headline 2):** a comparator tree costs 2 Toffoli layers per merge level (E and L Toffoli share the control E_hi), "parallel merge" via a CNOT copy of E_hi halves that, and the four optimizations together cut as-written depth about 8x (456 -> 60 Toffoli layers).
**Method:** ablation.py builds the full Amp(W) gate list at m = 38 (all-ones thresholds, worst case for gate count) for as-written (three comparators sequentially on a shared workspace, enforced by zero-cost barriers), persist-only (trees alive across SELECT, no E_hi copy) and persist + copy, with and without the "skip unused E" pruning, in both Toffoli styles, and ASAP-schedules the compiled gate lists.
**Result (m = 38, Toffoli layers / T-depth / total depth):**
- as written (sequential comparators): 276-240 layers (model 456), Gidney total depth 1662-1785, amm-Toffoli 3246 (model 3228 for Gidney, 5052 for std7). The model's 2 ell per tree is wrong: the E chain pipelines and the L chain lags it by one layer, so a clean sweep costs ell + 1 layers (E003/E002's 4*ceil(log2 m) layers per clean comparator only holds for the non-ASAP layer count used in verify_comparator.py). So as written is 276 layers, not 456, with no copy at all.
- persist, no copy: 66 layers (std) / 60 (Gidney, skip-E), total depth 816 (amm) / 450 (Gidney).
- persist + CNOT copy of E_hi ("parallel merge"): 60 layers, total depth 768 (amm) / 462 (Gidney).
So the copy saves 6 of 66 layers (3 W calls x 2 sweeps x 1) and in Gidney total depth it costs 12 extra layers (462 vs 450): the E_hi copy is an extra Clifford layer on the critical path. The 8x headline decomposes as persist/parallel trees (about 4.6x: 276 -> 60-66) plus a 1-layer-per-sweep pipelining effect; the model's factor-2 from "fast_merge" does not exist.
**Caveats / what would falsify it:** (1) The end state (about 60 layers, T-depth 180 std) agrees with the model, so the optimized numbers survive; what fails is the attribution and the as-written baseline. (2) The literal paper, padded to a power of two with real gates on constant leaves, would have more Toffolis; my as-written build constant-folds the padding (4684 -> about 2600 Toffolis at m = 38, see E204). (3) Same result as the circuit-compiler's E103 (ell + 1 per tree), derived independently.
