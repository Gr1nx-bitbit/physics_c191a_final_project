# Consolidated findings, ranked by impact

Purpose: one place to see what we learned, what improved, what failed, and what to pursue, ordered by how much each item
matters to the project's conclusion. For full detail see `REPORT.md`; to rerun anything see `RUNBOOK.md`; every claim here
cites a ledger entry (`E###` in `research_log/entries/`) that holds the method, caveats and exact command.

**Intended audience:** readers comfortable with qubits, gates, circuit diagrams, linear algebra and amplitude amplification, and
familiar with the construction itself (dyadic averaging, block encoding, workspace, oblivious amplitude amplification). The
lower-bound argument and the fault-tolerance models are explained in more detail than the rest. Teams, categories and the verification structure are laid out in `TEAMS.md`.

**How "impact" is defined here:** (1) how much the item changes the project's bottom line, (2) how robust it is, (3) how new it is.
Each item carries a trust label:

| label | meaning |
|---|---|
| **Solid** | a script checks the thing itself, and an independent team rebuilt or confirmed it |
| **Probably right** | verified by a script, independently rechecked for most but not all of the claim |
| **Model-dependent** | follows from hand-built counts or hardware assumptions; conclusions can move |
| **Unconfirmed** | single-source, or an argument that is not fully checked |

## 0. Quick glossary

- **ε (eps)**: how close the synthesized gate must be to the target rotation. ε = 1e-10 is a typical high-precision target.
- **Depth**: number of sequential time steps. **T-count**: number of T gates (the expensive gate in error-corrected hardware). **T-depth**: T-gate layers in sequence.
  **Total depth** counts every gate layer, cheap ones too.
- **Ancilla**: an extra qubit used as scratch space. Here: the **address register** (m qubits that hold the "which of the four unitaries" choice) and the **workspace** (qubits the comparator uses and cleans up).
- **m**: number of address qubits, about log₂(1/ε) for the paper's construction. More m means finer weights and smaller error.
- **Comparator**: the circuit that decides "is address x below threshold M?"; it is where the depth comes from (a tree of depth about log m).
- **Block encoding / OAA**: the circuit contains the desired gate (times ½) as a block; one step of oblivious amplitude amplification removes the ½.
- **gridsynth**: the standard ancilla-free synthesis method (one qubit, about 3·log₂(1/ε) T gates in series). Our main baseline.
- **Space-time volume**: qubits × time, a proxy for total cost and for how many things can go wrong.
- **Measurement-free (unitary) circuit**: no mid-circuit measurements. Our smallest-depth circuits use measurements to clean up ancillas, and the lower bound does not cover those.

## 1. The story in six sentences

1. The paper (Vasconcelos 2026) shows a single-qubit rotation can be built in depth about log log(1/ε), and proves nothing can do better with bounded-size gates. It gives no concrete constants.
2. We built the circuits explicitly, checked them by simulation, and counted qubits, T gates and depth at real precisions.
3. At practical precision the construction costs far more qubits and T gates than gridsynth, and is not even shallower until ε is astronomically small (around 1e-21 or beyond, depending on assumptions).
4. We found cheaper encodings of the same idea (the four-type version reaches the same accuracy with 19 address qubits instead of 35), but they do not change the verdict.
5. For the lower bound we computed explicit constants (depth ≥ 5 at ε = 1e-10), found the paper's counting argument is far from tight, and found a second independent argument that gives the same number.
6. Red-team and literature checks corrected 11 claims along the way, five of them from the initial analysis, so the ledger tracks what is verified and what is only modelled.

## 2. Findings, highest impact first

### 1. The practicality verdict: the construction does not beat standard synthesis in cost — **Model-dependent in size, Solid in direction**
- **Plain terms:** the depth savings are real in principle but are bought with so many extra qubits and gates that, at realistic precision, it is worse on almost every measure.
- **Numbers at ε = 1e-10 (one rotation):**
  - gridsynth: 1 qubit, 103 T gates, total depth about 265.
  - four-type circuit (our best): about 149 qubits, 806 T gates, T-depth 36, total depth about 431 (E252).
  - T-count about 8× gridsynth (14× for the single-comparator version); fault locations 43–960× (E900); space-time volume with magic-state factories 31–340× worse (E702).
- **When does depth win?** Total depth beats gridsynth only below about ε = 1e-21 (assuming 1 layer per measurement); 1e-24 / 1e-34 / 1e-81 if a measurement takes 3 / 10 / 30 layers; about 1e-41 for circuits without measurement (E206). T-depth alone: about 1e-3 to 1e-6. In wall-clock time it ranges from about 1e-6 (if Clifford gates are free) to 1e-27 (lattice surgery) (E701).
- **Never** wins on T-count or on volume at any ε tried (E206, E702, E901, E903).
- **What could overturn it:** hardware where Clifford gates are free and measurement is fast (the Pauli-based model), or a regime where rotations dominate a huge circuit (see item 6).
- **Tag:** the main conclusion of the project; mostly a negative result.

### 2. The four-type encoding: same accuracy with far fewer address qubits — **Probably right** (best improvement)
- **Plain terms:** the paper averages four simple rotations (by 0, π, 2π, −π) with weights that are multiples of 1/2^m. We instead average rotations by multiples of π/2 using two extra branch qubits. The reachable averages then fill a denser grid (a rank-4 lattice, Z[ω] with ω = e^{iπ/4}), so error shrinks like 4^−m instead of 2^−m. Each address qubit buys two bits of accuracy instead of one.
- **Numbers:** ε = 1e-10 needs m = 19 address qubits instead of 35. At m = 19: 806 T gates, 149 qubits, depth 431. Compared with the single-comparator circuit (1444 T, 231 qubits) and the paper's circuit (about 2744 T, 568 qubits): 1.8× and 3.4× fewer T gates, 1.55× and 3.8× fewer qubits, same depth (E252).
- **Evidence:** the prover derived and checked it (E502); an independent red-team rebuild matched at gate level for m ≤ 5, exactly searched all weight vectors for m = 3..17 (worst-case constant 2.4–8.9, no growth, so 4^−m holds), and recounted resources and checked the tree comparator (E250–E255).
- **Novelty:** no prior use found, but the rank-4 density of Z[ω] is a known lattice fact behind gridsynth; our contribution is using it in this block encoding (E450–E456, searched only via arXiv and OpenAlex).
- **Limits:** the constant is only checked to m = 17 exactly (≥ 8.68 at m = 19); no all-m proof; it does not improve depth, and it does not change item 1.
- **Tag:** improved cost; not new asymptotics.

### 3. Lower bound with real constants: depth ≥ 5 at ε = 1e-10 — **Probably right** (new technique: Solid for d ≤ 3)
- **Plain terms:** the paper proves some depth is unavoidable but hides the constants. We made them concrete. The argument counts how many different channels (input-to-output maps on the target qubit) a depth-d circuit can produce, then notes that approximating every rotation to precision ε requires about 1/ε different channels. That forces depth to grow like log log(1/ε).
- **Numbers:** forced depth 5 at 1e-10, 8–9 at 1e-100 (E600, E603). Two independent arguments reach 5: exact circuit counting with a reduction for ancillas that start in |0⟩ (E600), and a separate bound on how many distinct values an entry of the circuit's channel can take (E603).
- **How tight is it?** The paper's counting bound is far above the truth. True numbers of distinct channels over {H, T, CNOT} are 6, 15, 48, 235 at depths 1–4, versus counting bounds of 2^4.4, 2^11.5, 2^27.1, 2^63 (E240, E601). Room remains for a better argument.
- **Gap to the circuits:** about 150–160× for measurement-free circuits (768–797 layers vs 5); about 86× against our four-type circuit (431 vs 5), but that circuit uses measurement, which the bound does not cover (E208, E611).
- **What could change it:** extending the bound to circuits with measurement and classical feed-forward. We showed it survives if every operation has bounded fan-in, and fails if classical processing is free and unbounded (E608).
- **Tag:** the main improvement on Track B.

### 4. Constant depth with wide gates does not survive compilation — **Solid**
- **Plain terms:** the paper also shows constant depth is possible if gates are allowed acting on about log(1/ε) qubits at once. We built that circuit (E800, E801) and verified it. But when each wide gate is broken into ordinary two-qubit gates and T gates, the constant-depth advantage disappears.
- **Numbers:** compiled, it costs 1.7–2.9× the T gates, 1.2–2× the T-depth and 2–5× the qubits of the ordinary log-depth circuit, and the gap grows with m (E802). The reason: the pipelined log-depth circuit already reaches the minimum number of AND layers, so wide gates only add overhead.
- **Where it could help:** with hardware that has native multi-qubit gates and native fan-out; a model gives 2.2× shallower at m = 335, arity 8 (E803, model only).
- **Tag:** a partial answer to the paper's Open Question 3.

### 5. Proved error constants: the paper's accuracy bound is loose — **Solid**
- **Plain terms:** the paper chooses m so that the proved error is at most ε, but its proof is loose. Choosing the integer weights to minimize the exact error, the worst-case error is c/2^m with **c = 2** (our single-comparator lattice) or **c = 2√2** (the paper's lattice), not 14.1.
- **Evidence:** proved with a covering-radius argument (E500), certified by interval arithmetic for m ≤ 22 (E501), confirmed independently (E220–E222).
- **Effect:** about 3 fewer address qubits at ε = 1e-10 for the same guarantee.
- **Note:** the exact error formula itself is the paper's own (E401); we corrected our early "new result" claim.
- **Limit:** for m ≥ 23 only c ≤ 2.003 is proved.

### 6. Does the extra hardware cost more error than the depth saves? Mostly yes — **Model-dependent**
- **Plain terms:** the question is whether the added qubits and gates cost more physical error than the depth reduction saves. A noise model was built with per-gate and per-idle-qubit errors, plus a version with error-corrected hardware.
- **Numbers:** without error correction gridsynth has the lowest total error by 12–620× at every error rate tried (E901). 72–88% of single faults on an ancilla change the output (small m, sampled; E902).
- **Where depth could still pay:** a rotation on the critical path of a large circuit, where the saved time also saves idle error on the other qubits. Break-even needs about 500–5,000 idle bystander qubits on Pauli-based hardware, and never happens on lattice surgery above ε ≈ 1e-27 (E904).
- **Tag:** supports item 1; the bystander regime is the one place the construction could win.

### 7. The one-comparator encoding — **Solid, but a variant of known work**
- **Plain terms:** instead of three comparators, use one branch qubit that selects between two thresholds, applying the rotation by a sign phase. Cuts qubits and T gates at equal depth.
- **Numbers:** 1.73× fewer T (1444 vs 2492) and 2× fewer qubits (207 vs 410) than the paper's circuit with the same optimizations (E105, E200).
- **Novelty:** the closest prior work is Hindlycke–Larsson (arXiv:2404.05618), which gives a comparator-plus-S-kickback rotation without amplification; ours adds the deterministic amplification and the branch qubit (E450).
- **Tag:** a modest improvement, and the stepping stone to item 2.

### 8. Other methods to compare against — **Solid (built and simulated)**
- Phase gradient, ripple adder: 105 qubits, 136 T, T-depth 68, depth 655. Log-depth adder: 132 qubits, 1192 T, T-depth 60, depth 257 (E302). The ripple version already matches our construction's T-depth at 1e-10 with a tenth of the T gates.
- Kim–Laakkonen: T-depth 2 if the catalyst state is supplied free; preparing it the paper's way needs about 1/ε qubits (1.4e11 at 1e-10) (E304, E305). The phase-estimation route is not costed.
- Neither beats gridsynth in T-count or volume.

### 9. Many rotations at once — **Model-dependent**
- Different angles: no amortization from sharing a phase-gradient register (T-count per rotation about 134 vs 102) (E703).
- Identical angles: a popcount trick cuts T-count 20–25× and reaches 0.36–0.73× of gridsynth's volume, but only with cheap Clifford gates; loses on lattice surgery for n ≥ 30 (E704). Unchecked against literature.

### 10. Where the depth actually comes from — **Solid**
- Our first-pass model said "obvious optimizations give 8× depth"; the real figure is about 4.6× in Toffoli layers (276 → 60–66) and about 4.1× in total depth (2,894 → 710 at m = 38; `LINEAGE.md`), almost all from keeping the comparison trees alive across the rotation and running three in parallel (E201).
- The paper circuit as written has 276 Toffoli layers, not 456, because tree levels pipeline.
- Total depth must include the delay between a measurement and the gate it triggers; leaving it out made depths 1.4–1.8× too low (E203).

### 11. Exact small-depth floors — **Solid**
- With S and T available, no circuit of depth ≤ 4, on any number of ancillas, beats just rounding the angle to a multiple of π/4 (worst-case error 0.390). With only H, T, CNOT it is 1.0 through depth 3 and 0.73 at depth 4 (E602, E010).
- Meaning: small circuits are useless as rotation approximants; the real action begins at larger depth.

### 12. Loopholes in the lower bound — **Probably right**
- Classical randomness costs the bound only about one layer, and improves error quadratically (E604). A fixed catalyst costs about 2 layers (E605). The "worst angle only" assumption is not a loophole: 99.93% of angles at 1e-10 also need depth ≥ 5 (E605).

### 13. Smaller or negative items
- Overlapping the three Rz of a general gate saves at most 14–17% of depth (E906).
- Better amplification or normalization gains almost nothing: longer chains ≤ 0.1 bit, angle shifts 0.2–0.27 bit; no exact flat-polynomial sequence found (E503).
- The depth-saving "parallel merge" trick gains at most 6 of 66 layers (E201).

## 3. Dead ends and what they taught us

| dead end | what happened | lesson |
|---|---|---|
| Amplification tweaks (E503) | at most about 0.1–1.5 bits | the single ½ step is already near-optimal |
| Joint (cos, sin) lattice bound (E610) | changes the constant, not the exponent | no doubling of the sde bound |
| Annealing for lower-bound structure (E606) | found nothing | random search is not the right tool |
| Random sampling of channel counts (E606) | undercounts 26% at depth 4 even with Good-Turing coverage 1.0 | sampling coverage statistics can be badly wrong |
| Exact depth-5 channel count (E600) | 1.7e12 circuits | brute force stops at depth 4 |
| Kim–Laakkonen with the paper's catalyst (E305) | about 1/ε qubits | catalyst preparation can eat the whole advantage |
| Compiled wide gates (E802) | worse than the binary circuit | asymptotic depth hides log factors in compilation |
| Shared gradient across angles (E703) | no gain | the saving needs identical angles |
| Overlapping three Rz (E906) | ≤ 17% | the system qubit is busy 80–99% of the circuit |

## 4. Corrections: what was wrong, and who caught it

| claim | found by | fixed in |
|---|---|---|
| lattice rounding alone saves 1.5 bits (initial analysis) | simulation check | E004 |
| exact error formula is a new result (initial analysis) | literature check | E401 (it is the paper's) |
| one-comparator is a new method (initial analysis) | literature check | E400, E450 |
| channel counts 10 and 316; "counting nearly tight" (initial analysis; two enumerator bugs) | red team; independently reproduced | E240 (true: 6, 15, 48) |
| error constants 1.95 and 2.8 (initial analysis) | red team, prover | E220 (true: 2.0 and 2√2) |
| compiled depths ignored measurement feed-forward | red team | E203 |
| four-type depth 266 | red team | E252 (431) |
| gap 120× | red team, Track B | E208, E611 |
| Toffoli T-depth 3; Gidney T-depth 60–66 | compiler, red team | E108, E202 |
| wide-gate comparison used an inflated baseline | red team, wide-gate builder | E207, E802 |
| lower-bound packing missed the diamond-norm factor 2 | red team | E243 |

## 5. Open leads, ranked by expected value

1. **Prove the four-type constant for all m and run the exact m = 19 worst case** (several CPU-hours). Turns "probably right" into "solid". (E251, E253)
2. **A lower bound that covers circuits with measurement** — the part of the story where our best circuits live. Not done. (E608)
3. **The critical-path regime**: a rotation on the critical path of a large circuit. This is the one place the construction might win, and the noise model only partly explored it. (E904)
4. **The Z[ω] trick elsewhere**: does it help the phase-gradient or catalytic baselines? Not tried. (E456)
5. **Cost the phase-estimation catalyst route** for Kim–Laakkonen, which avoids the 1/ε qubits. (E305)
6. **Hand-schedule the gadget levels**; likely 10–20% depth. (E208)
7. **Rest of the literature pass**: dyadic LCU, fixed-point amplification, a manual Scholar check. (E406)
8. **Depth-5 exact channel count** with a smarter method (meet-in-the-middle). (E600)

## 6. What would change the headline

The conclusion in item 1 is most sensitive to: (a) the cost of a measurement plus the gate it controls, (b) the cost of Clifford gates on the hardware, (c) whether any real workload makes rotations the critical path, and (d) whether the lower bound can be extended to measurement circuits. Items 2 and 3 in the open-leads list probe (c) and (d).

## 7. Finding index (impact order → entries)

| rank | finding | key entries |
|---|---|---|
| 1 | practicality verdict | E206, E252, E701, E702, E900–E904 |
| 2 | four-type encoding | E502, E250–E255 |
| 3 | lower bound with constants | E600–E603, E240, E601, E608, E611 |
| 4 | wide gates compile badly | E800–E804, E207 |
| 5 | proved error constants | E500, E501, E220–E223 |
| 6 | noise and critical path | E900–E907 |
| 7 | one-comparator encoding | E006, E105, E200, E450 |
| 8 | baselines | E300–E306 |
| 9 | many rotations | E703, E704 |
| 10 | where depth comes from | E201, E203 |
| 11 | small-depth floors | E602, E010, E244 |
| 12 | lower-bound loopholes | E604, E605 |
| 13 | small / negative | E906, E503 |

## 8. How to navigate and verify

### 8.1 First check: the self-test
`.venv/bin/python selftest.py` runs 17 fast checks plus a ledger-integrity check (about 40 seconds). It covers circuit correctness,
the error constants, the four-type resources at m = 19, the adders, the wide-gate comparator, the runtime model, the exact channel
counts, the lower-bound table and the circuit-count DP. Each check names the ledger entry it reproduces. Output is `PASS` or
`FAIL` per check, with the failing assertion and the last lines of output; the exit code is 0 only if all pass.
Options: `--list` (show every command), `--only <text>` (filter by name or entry), `-v` (show output).
The test is read-only. As a control, expecting the refuted channel count (10) or the refuted error constant (1.95) makes it fail.

### 8.2 Where things live
1. **Documents:** `CONSOLIDATION.md` (ranked findings), `REPORT.md` (full results), `TEAMS.md` (teams, categories, verification),
   `RUNBOOK.md` (setup, replication, generated entry index).
2. **Ledger:** `research_log/entries/E###-*.md`. Each entry has `status`, `track`, the claim, the method, caveats, and an `evidence:`
   line holding the exact command. `INDEX.md` lists the entry-number blocks.
3. **Code:** `track_a/` (upper bound, one folder per team) and `track_b/` (lower bound); the two must stay together.

### 8.3 Verifying a specific finding
1. Find its entry (ranked findings above give the entry numbers, or search `RUNBOOK.md` section 10).
2. Read `status` and the caveats first. `verified` means a script checks it; `modelled` means a hand count; `refuted` means retained as a record.
3. Copy the command from `evidence:`, `cd` into the directory it names, and run it with `.venv/bin/python` (or its absolute path).
4. Compare the printed numbers with the entry's **Result** section.

### 8.4 Reading script output
Terms in outputs: `m` address qubits, `k` wide-gate level, `d` depth, `eps` target error; `E*2^m` and `E*4^m` are worst-case error times
2^m (or 4^m); gate sets `HT`, `HSTdg`, `full` in `track_b`. Outputs are printed tables or lines (many also written to `out_*.txt` or `*.log`),
JSON caches read by later scripts in the same folder, and figures under `figures/`.

| script (run in its folder) | prints | pass condition / what to read |
|---|---|---|
| `track_a/verify_comparator.py 8` | `failures=0 toffoli_layers=...` per m | every line `failures=0` |
| `track_a/verify_block.py` | block-error table, then `violations=0` rows | every row `violations=0` |
| `track_a/explore_rounding.py` | closed form vs dense simulation; sup `E*2^m` | columns agree to 6 digits; 3.33 vs 2.78 vs proof bound 14.14 |
| `track_a/single_comparator.py`, `verify_single_comparator.py 5` | dense vs closed form; `failures=0` | columns match; failures 0 |
| `track_a/toffoli_depth.py` | gadget correctness, depth, T-count | Toffoli depth 11 / 7 T; AND depth 11 / 4 T |
| `track_a/redteam3/gatesim.py 4` | block error, simulation vs closed form, `workspace leak` | errors about 1e-15, leak 0 |
| `track_a/redteam3/res3_phase.py 19` | `T=806 Tdepth=36 depth(FF)=431 qubits=149` | four-type resources at m = 19 |
| `track_a/proofs/resources_zeta8.py 19 35` | one-comparator and four-type resources (`max`, `worst`) | `worst` = pessimistic threshold choice |
| `track_a/proofs/check_zeta8.py 3 5 2` | `max |sim - closed form|` | about 1e-13 or smaller |
| `track_a/redteam3/sup_exhaustive2.py 3 14 16` (long; not in the self-test) | `E*4^m` per m | stays between about 2.4 and 9 |
| `track_b/exact_channels.py` | `d=1 ... 6`, `d=2 ... 15` | distinct channel counts |
| `track_b/count_dp.py` | counts in bits and forced depth per eps | `>6` means beyond the table |
| `track_b/lower_bound.py` | `B_d` bits, forced depth per eps | eps is the diamond error |
| `track_a/baselines/compare.py` | `comparison_table.txt`, `comparison.json`, figure | rows = methods at fixed eps |
| `track_a/ftmodel/run_e701.py`, then `report_e701.py` | `e701_cp.json`, then report | run the first script first |
| `track_a/noise/gatelists.py`, then `run_physical.py`, `run_ft.py` | `gatelists.json`, then `out_*.txt`, figures | follow the order in the entry |
| `track_a/widegate/check_cmp.py 6` | `total (m,k,M) combinations checked: 1194` | no `ok: False` lines |

Parsing tips:
- Pass/fail scripts: `./script | grep -E "failures=[1-9]|violations=[1-9]"` should print nothing.
- Save output with `> out.txt` and `diff` against an earlier run; inspect JSON with `python -c "import json; print(json.load(open('f.json')).keys())"`.
- Table scripts print pipe-separated rows, which paste into a spreadsheet or split with `awk -F'|'`.
- Long jobs are listed under Tier 2 in `RUNBOOK.md`. The first-pass `resource_model.py` and `crossover.py` still run, but their numbers are superseded; current resource counts come from `compile/`, `redteam/` and `redteam3/`.

### 8.5 Continuing the work
- To add a result: write a new entry using the template in `research_log/README.md`, using the team's number block; corrections are new entries that name the entry they supersede.
- After adding entries, regenerate the index: `.venv/bin/python research_log/index_entries.py`.
- To extend verification: add a check to `CHECKS` in `selftest.py` (directory, command, assertions on printed numbers, entry id).
- Where to pick up: the open-leads list in section 5; the first three are the exact m = 19 worst case, a lower bound covering measurement circuits, and the critical-path regime.
