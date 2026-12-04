# Concrete constants for depth-optimal single-qubit synthesis (Vasconcelos 2026): status write-up

Written at a pause point, 2026-11-21. Two agents were still running at the last update (see section 9), so some
entries are interim. Every claim cites a ledger entry `research_log/entries/E###` (method, exact command, caveats are in the
entry). Ledger at time of writing: 69 entries (48 verified, 11 modelled, 5 refuted, 4 inconclusive, 1 conjectured).
Trust levels: **verified** = a script checks the thing itself; **modelled** = hand or analytic count not checked against a
built circuit; **independently confirmed** = an independent team rebuilt it.

## 1. Summary

We took the proposal's two tracks (Track A: concrete upper-bound constants for the Vasconcelos log log(1/eps) synthesis;
Track B: concrete lower-bound constants) and ran them with a team of agents (builders, a red team, a literature checker, a prover).

1. **Practicality verdict (Track A, solid).** At eps = 1e-10 the construction needs about 1.4k-2.5k T gates and 200-400 qubits
   versus 103 T gates and 1 qubit for gridsynth. It never wins in T-count or in space-time volume (including magic-state
   factories) at any eps tried, in any hardware model tried (E206, E702). It can win in wall-clock depth, but only at extreme
   precision and with 14-300x more qubits (E701, E702). The paper's constant-depth wide-gate result is worse than the binary
   circuit once compiled to Clifford+T (E802).
2. **New constructions (partly verified).** (a) A one-comparator block encoding that halves qubits and cuts T gates 1.7x versus the
   paper's circuit at equal depth: built, simulated, independently rebuilt by the red team (E105, E200). (b) A four-type variant using the
   rank-4 lattice Z[omega] that would cut the address register from 35 to 19 bits at 1e-10: **verified by the team that derived it, then independently re-simulated at gate level (m <= 5) and its error scaling confirmed exactly to m = 17 by the red team (E250, E251); the red team's independent resource recount, high-precision check and tree-comparator check have since passed (section 10b). Not proved for all m.**
3. **Constants proved/certified (solid).** The worst-case approximation constant for error-optimal rounding is exactly 2 (single-comparator
   lattice) and 2 sqrt 2 (paper's lattice), against 14.14 certified by the paper's proof (E500, E501, E220-E222).
4. **Lower bound (Track B).** Explicit constants over {H,T,CNOT}-type gate sets force depth 4-5 at 1e-10 and 6-8 at 1e-100
   (E243, E600). The best upper-bound circuits are about 450-800 layers, so the gap is 100-200x, and the bound does not cover the
   measurement-based circuits that reach the smallest depths. The exact channel counts (6, 15, 48, 235 at depth 1-4) show the counting
   bound is far from tight, so there is room for a better argument (E240, E601).
5. **Process.** The red team and other agents corrected 11 claims, 5 from the initial analysis (section 5). Treat anything not marked independently
   confirmed as provisional.

## 2. Results at eps = 1e-10 (one rotation, operator-norm error)

| method | qubits | T-count | T-depth | total depth | source |
|---|---|---|---|---|---|
| gridsynth (ancilla-free) | 1 | 103 | 103 | 265 (about 206 with Cliffords merged) | E012, E205 |
| paper circuit as written | ~300 | ~5.2k | 276 Toffoli layers | | E201, E204 |
| paper circuit, optimized | ~410 | ~2.5k | 31-38 | ~462 | E105, E202, E203 |
| one-comparator variant | ~207 | ~1.4k | 31-58 | ~457 | E105, E203 |
| four-type variant (m=19; red-team recount) | ~149 | ~806 | 36 | ~431 | E252 (prover's 784 / 26 / 266 omitted feed-forward: E502) |
| phase gradient, ripple adder | 105 | 136 | 68 | 655 | E302 |
| phase gradient, log-depth adder | 132 | 1192 | 60 | 257 | E302 |
| Kim-Laakkonen online step (catalyst free) | 108 | 144 | 2 | 49 | E304 |
| Kim-Laakkonen incl. Section-5 catalyst | 1.4e11 | 5.5e11 | 215 | 6.5e3 | E305 |

Depths use Gidney AND with measurement-based uncompute and the measurement feed-forward dependency (E203) except where noted.

## 3. What worked

**Track A**
- Verified circuit correctness at gate level: comparator (E002), and one-comparator and paper circuits compiled to Clifford+T and
  sparse-simulated end to end for m <= 16 / 10, matching the closed-form error to 1e-13 with clean workspace (E100, E101); independently rebuilt by the
  red team incl. parallel merge, Gidney-AND rewrite, measurement uncompute and thresholds equal to Q (E200).
- One-comparator block encoding: branch qubit beta, threshold M(beta), Clifford-only SELECT. At equal optimizations 1.73x fewer T (1444 vs 2492), 2x fewer
  qubits (207 vs 410), about equal depth (E105, E203). A variant of the paper's encoding. **Closest prior art (missed in E400, found in E450): Hindlycke-Larsson arXiv:2404.05618, a comparator + S-kickback Rz with integer weights, one bit per qubit, repeat-until-success, no oblivious amplitude amplification and no branch qubit.** What remains specific to this work is the deterministic OAA version with the branch qubit; also Naito-Suzuki-Tokunaga (IEEE QCE 2025, abstract only) write Rz as an integer combination of I and iZ (E451).
- Error-optimal rounding using the paper's exact error formula (E(z)^2 = 2 - 2 alpha(|z|) cos(arg z - theta/2), the paper's eq. 72): sup constant
  2.0 and 2 sqrt 2, proved via a covering-radius lemma and certified by interval arithmetic for m <= 22 (E500, E501). About 3 fewer address bits at 1e-10.
  The all-m statement c(m) <= 2.0 for m >= 23 is not proved (only <= 2.003).
- Baselines built and simulated: Gidney ripple adder (T = 4(n-1)), DKRS carry-lookahead adder, phase-gradient rotation, Kim-Laakkonen online step (E300-E305).
- Paper's Lemma 4 comparator and Corollary 1 circuit built and verified (10,124 comparator configs; full circuit to 2.4e-13); constant depth confirmed in
  the wide-gate model (64-130 layers, flat in m) (E800, E801).
- Hardware-aware runtime and volume models: wall-clock crossover with gridsynth is between about 1e-6 (Pauli-based, Cliffords free) and 1e-27 (lattice surgery,
  CNOT = 2d), driven mostly by Clifford cost, not reaction time (E701). Including magic-state factories, gridsynth has the smallest volume at every eps: Vasconcelos 31-340x worse, phase gradient 8-64x worse; a faster circuit needs 14-300x more qubits (E702). Many rotations: n different angles do not amortize (shared gradient register: T-count per rotation stays ~134 vs 102); n identical angles via popcount + log2(n) gridsynth rotations cut T-count 20-25x and reach 0.36-0.73x of gridsynth's volume for n = 3-1000 only if Cliffords are cheap (loses in lattice surgery for n >= 30) (E703, E704, E706). All modelled: hardware latencies are our assumptions (E705).

**Track B**
- Exact distinct data-to-output channel counts over {H,T,CNOT}: 6, 15, 48, 235 at depth 1-4; 9, 32, 144, 793 for {H,S,Sdg,T,Tdg,CNOT} (E601).
- The counting argument held under audit (E242) and survives the operator/diamond factor of 2 (E243).
- New reduction (wires start in |0>, so a diagonal gate or a CNOT controlled on a fresh wire acting first is redundant): cuts the count of canonical circuits at depth 6 from 2^137 to 2^80
  (the old closed-form bound gave 2^344) and raises the forced depth at 1e-10 from 4 to 5 (E600; interim, checked for d <= 3 by explicit enumeration).
- Depth <= 2 over {H,T,CNOT} cannot beat Choi-trace error 1.0 at the worst angle (E010, rechecked E244).

**Literature** (E400-E406, E450-E456; WebSearch unavailable, arXiv/OpenAlex only; missing Hindlycke-Larsson shows these searches can miss papers): no prior explicit numeric depth lower bounds; no resource counts for Vasconcelos or KSV;
Kim (2506.15147) and Kim-Laakkonen (2512.24982) give explicit counts (T-depth 3 and 1, <= 37 Toffolis at 1e-10, catalyst preparation excluded). **Four-type Z[omega] encoding (E502): no source found that uses Z[omega] weights in an LCU or claims error 4^-m with m address qubits (E452-E456); the closest work is all rank 2 (1 bit per qubit). The rank-4 density of Z[omega] is the known lattice fact behind gridsynth, so the rate 4^-m is what a lattice argument predicts and should be presented as an application of that fact (E455). Evidence is moderate, not strong.** Mixed-unitary / fallback synthesis mixes circuits incoherently and does not overlap (E454).

## 4. What failed or was negative

- **Constant depth does not survive compilation.** Wide-gate circuits compiled to Clifford+T cost 1.7-2.9x the T-count, 1.2-2x the T-depth and 2-5x the qubits of the binary
  circuit, and the gap grows with m, because the pipelined binary circuit already meets the log2 m AND-layer floor (E802). It only helps with native
  high-arity gates plus native Fan-Out: model says 2.2x shallower at m=335, arity 8 (E803; assumes equal gate times, no connectivity cost).
- **No construction beats gridsynth in T-count or volume** at any eps (E206, E702).
- **Parallel-merge optimization (CNOT copy of E_hi)** gains at most 6 of 66 layers and hurts in the Gidney variant (E201).
- **Amplification tweaks gain little:** longer Grover-type chains <= 0.10 bit; S or T angle shifts 0.2-0.27 bit; flat polynomials <= 1-1.5 bits and no Clifford+T-exact sequence found (E503).
- **Kim-Laakkonen with the paper's Section-5 catalyst** needs about 1/eps qubits (1.4e11 at 1e-10) (E305). The phase-estimation preparation route is not costed.
- **Depth <= 2 channels:** no circuit gets below error 1.0 at the worst angle, so small-depth circuits are useless as rotation approximants.
- WebSearch tool failed; literature search is limited to arXiv/OpenAlex titles/abstracts and PDF greps.

## 5. Retractions and corrections (including the initial analysis)

| # | wrong claim | found by | corrected in |
|---|---|---|---|
| 1 | lattice rounding alone saves 1.5 bits (initial analysis) | simulation check | E004 |
| 2 | exact error formula is new (initial analysis) | literature check | E401 (it is the paper's eq. 72) |
| 3 | one-comparator is a new method (initial analysis) | literature check | E400 (variant) |
| 4 | exact channel counts 10, 316; "counting nearly tight, <= 1 more layer" (initial analysis; two enumerator bugs: signed-zero keys, invalid layers) | red team; independently reproduced | E240 (true: 6, 15, 48) |
| 5 | error constants 1.95 and 2.8 (initial analysis) | red team, prover | E220-E222 (true 2.0, 2 sqrt 2) |
| 6 | compiled total depths ignored measurement feed-forward (compiler) | red team | E203 (1.4-1.8x higher) |
| 7 | gap to lower bound 120x | red team | E208 (190-200x like-for-like; bound excludes measurement circuits) |
| 8 | Toffoli T-depth 3 (Nielsen-Chuang has 4); Gidney T-depth 60-66 (really 31-38); 456 as-written layers (really 276, tree levels pipeline); 8x from optimizations (really 4.6x in Toffoli layers, about 4.1x in total depth) | compiler, red team | E108, E202, E201 |
| 9 | wide-gate "48 vs 48" equality used an inflated baseline; binary T-depth measured with false qubit-reuse dependencies (35 vs 31) | red team, wide-gate builder | E207, E802 |
| 10 | lower-bound packing missing operator-to-diamond factor 2 | red team | E243 (fixed in code) |
| 11 | the proposal's "Vasconcelos further improved to log log" | us | KSV (via Kim) already had O(log log); the paper's contributions: simpler route, matching lower bound, constant depth with wide gates |

## 6. Trust levels of the headline claims

- Solid (independently confirmed or proved): circuit correctness; error constants 2.0 / 2 sqrt 2 (for m <= 22 certified); never wins T-count or volume; wide gates lose when compiled.
- Modelled / assumption-sensitive: all crossovers (feed-forward latency, Clifford cost, gadget schedule; see E701 for 46 hardware settings); Lemma 4 native-arity tradeoff; T-state factory costs.
- Unconfirmed: four-type encoding (E502); the R1 lower-bound reduction beyond depth 3 (E600).
- Modelled: amortized / many-rotation results (E703-E706); Pauli-based rows ignore routing conflicts, so they are lower bounds on time.

## 7. Open questions and suggested next steps (priority order)

1. **Finish verifying the four-type encoding (E502).** Red-team rebuild and literature check are running. If it survives: simulate the Clifford skeleton at m=19, rerun crossovers with the feed-forward model, check whether the same Z[omega] trick helps the other baselines (e.g. phase-gradient rotation angle register), and see how far the idea generalizes (non-power-of-two angle grids). If it fails, record why.
2. **Many-rotation follow-ups** (E706): the identical-angle popcount trick is not checked against the literature and has no log-depth popcount built; add a Pauli-product congestion model, an ancilla-parallel gridsynth baseline, and sequential shared-catalyst runs.
3. **Track B:** finish proving the R1 reduction in general; depth-5 exact counts are out of reach by brute force (1.7e12 circuits), so look for a structural argument; consider whether a lower bound can be proven for measurement-assisted circuits (currently none exists).
4. **Tighten the upper bound further:** hand-optimize the AND-gadget schedule (10-20% depth), compress Clifford layers, recompute crossovers with the qubit-reuse fix (E802), cost the phase-estimation catalyst preparation for Kim-Laakkonen.
5. **Prove c(m) <= 2 for all m >= 23** (currently <= 2.003) and the four-type constant for all m.
6. **Remaining literature queries:** dyadic-LCU / coefficient quantization, Yoder-Low-Chuang fixed-point amplification, Sun-Koczor 2508.06236 full read, mixed-unitary synthesis of rotations.
7. **Decide the narrative for the course project.** Candidate: "concrete costs of depth-optimal synthesis: where constant factors matter (negative practical verdict), a one-comparator encoding, tight error constants, explicit lower-bound constants and exact channel counts."
8. **Overlapping the three Rz of a general single-qubit gate (future work, idea only, not studied).** U = Rz H Rz H Rz is synthesized as three Rz in sequence, costing 3x one Rz plus 2. The comparator work depends only on the (classical) angle, not on the system qubit, so the comparison trees for rotations 2 and 3 could in principle be computed while rotation 1 is still acting on the system, using extra ancillas. Unknown how much depth this saves (the OAA structure W R W^dag R W interleaves comparator and SELECT); no number in this report assumes it.
9. **Explicit physical-noise model (queued, E900+).** Everything so far uses depth, T-count and space-time volume as proxies. Build a model with per-gate and per-idle-qubit error rates, ancilla-error propagation, and a rotation on the critical path of an N-data-qubit circuit, and find where total failure probability crosses over.

## 8. Process notes

- Agents wrote to separate directories and a shared append-only ledger; the coordinating role merged results. The red team found errors in every other agent's output, including the initial analysis; the red-team step is retained.
- Stale artifacts: `track_a/resource_model.py`, `track_a/crossover.py` and `track_a/figures/` predate the red-team corrections and are superseded by `track_a/redteam/crossover_built.py`, `track_a/baselines/`, `track_a/ftmodel/` and `track_a/widegate/`. Don't cite their numbers.
- Reproduce any entry with the command in its `evidence:` field, using `.venv/bin/python`.

## 9. Agent status (superseded by section 10)

- **track-b-researcher** (E600-E601 interim): depth-5+ lower-bound techniques.
- **red-team-verifier, wave 3** (E250+): independent rebuild of E502.
Their entries may change items in sections 1, 2 and 6.

## Files

`track_a/` (`compile/`, `redteam/`, `redteam3/`, `baselines/`, `proofs/`, `widegate/`, `ftmodel/`, `lit/`, model scripts), `track_b/`, `research_log/` (README, INDEX, entries),
Source documents (PDFs) are in this directory.

## 10. Update after the interruption (agents stopped, work saved)

The track-b-researcher and the wave-3 red-team were stopped mid-run; everything they had written to disk is saved. Track B finished its
summary (E607); the red team completed 2 of its 5 targets (E250, E251), the rest were not done.

**Four-type encoding (E502): partly independently confirmed.** The red team, writing from the description before reading the prover's code:
- simulated the full circuit at gate level with all registers (m <= 5, 21 qubits) and dense for m = 3..7; block and operator-norm error match the closed form to 3e-15 and the exhaustive optimum to 3e-16; adversarial angles included; workspace leakage exactly 0 (E250);
- computed the exact worst-angle error over all weight vectors for m = 3..17: sup E * 4^m = 2.4 to 8.9, bounded, no growth trend; a 2^-m law is ruled out (it would grow by about 1000x by m = 17); agrees with the prover's numbers (E251). Worst angles sit near multiples of pi/2, not at exact Clifford angles.
Still NOT done: independent resource recount at m = 19 with feed-forward; high-precision (mpmath) check for m = 18, 19; the Lemma-3 tree comparator inside this circuit (checked only with a ripple chain here); measurement-based uncompute; an all-m proof. Literature: no prior use found (E456), but evidence is moderate.

**Track B results (E600-E607).**
- Forced depth at eps = 1e-10 is now **5** (was 4) from exact circuit counting plus a |0>-input reduction (E600) and, independently, from a second argument that is not counting: the denominator-exponent (sde) bound over Z[sqrt2]/2^(h+1) (E603). At 1e-100 it is 8 (counting) to 9 (sde). The sde argument also gives an arity-vs-depth tradeoff: depth 2 needs gate width about (1/2)log2(1/eps), so O(log 1/eps)-width gates are necessary at depth 2 for Clifford+T-type gates.
- Gap to upper bounds at 1e-10: about 150-160x like-for-like (unitary, standard Toffoli, 768-797 layers) and about 90x against the measurement-based circuits, which the bound does not cover.
- Exact SDP certificates (E602): with S and T available, no circuit of depth <= 4 on any number of ancillas beats rounding the angle to a multiple of pi/4 (worst-angle diamond error 0.390 = 2 sin(pi/16)); {H,T,CNOT} alone is stuck at 1.0 through depth 3 and 0.73 at depth 4. The counting-implied floors are 2-55x lower than these truths. Ancilla-free words only beat 0.390 at length 10.
- Loopholes (E604, E605): classical randomness (mixtures) breaks the finite-set packing but costs only about one layer in the bound, and gives quadratic error gains (0.390 -> 0.076 at depth 2); a fixed catalyst costs about 2 layers; the worst-angle assumption is not a loophole (>= 99.93% of angles at 1e-10 need depth >= 5).
- Dead ends (E606): annealing found nothing; random sampling undercounts channels by 26% at depth 4 even with Good-Turing coverage 1.0; exact depth-5 enumeration needs about 1.7e12 circuits.
- Corrections: earlier REPORT lines saying forced depth 4 / 6 and gap 120-190x should read 5 / 8-9 and about 150-160x. Some E241 channel counts were undercounts.

**Open next steps recorded by the agents.** Track B: depth-5 exact count by meet-in-the-middle; further redundancy reductions (HH, CNOT CNOT, T^8); a rigorous joint (cos, sin) lattice bound to double the sde exponent; a lower bound that allows measurement with bounded classical fan-out. Red team: remaining E502 targets above.

### 10b. Red-team completion on the four-type encoding (E252-E255)

All four remaining targets were run; **nothing broke**.
- **Resources at m = 19, eps = 1e-10 (E252, independent generator, feed-forward enforced):** 806 T gates, T-depth 36, total depth 431, 149 qubits (depth/qubit trade-off from 494 at 116 qubits to 1577 at 95). Versus the single comparator at m = 35 (1444 T, depth 457, 231 qubits) and the paper circuit at m = 38 (2744 T, depth 462, 568 qubits): **1.8x / 3.4x fewer T, 1.55x / 3.8x fewer qubits, depth only about 6% lower, T-depth no better.** The prover's 784 T and 135-162 qubits agree; its depth 266 / T-depth 26 were missing the feed-forward factor (about 1.6x).
- **High precision (E253, 50 digits, m = 12..19):** double precision finds the true optimum except one near-tie at m = 18; the naive closed form is unusable in double beyond m = 12 (relative error up to 4700 at m = 19), so use the stable form. Sup E*4^m at m = 19 is at least 8.681 (sampling plus exact windows); nothing exceeded 9. **The exact m = 19 sup was not run (inconclusive).**
- **Gate level (E254):** tree comparator with beta-dependent thresholds and measurement-based uncompute match the ideal block to 3e-15 for m = 2..4 (thresholds 0, Q, equal; random measurement outcomes; negative control differs by 0.18).
- **Break attempts (E255):** special angles (multiples of pi/4): E*4^m between 0.18 and 4.3; optimal vectors never use thresholds 0 or Q for m >= 12; m = 20-22 shows no growth but double precision is rough there.
- Not done: exact m = 19 sup (several CPU-hours), audit of the prover's three-gap upper bound, hand-scheduling the AND levels.

**Net for the four-type encoding:** it saves about 2x T gates and 1.5-4x qubits versus the best alternatives at the same depth, not depth. It does not change the practicality verdict of section 1 (still about 8x gridsynth in T-count at 1e-10: 806 vs 103).

### 10c. Track B completion (E608-E612)

- **Measurement-aware bound (E608, modelled).** If every operation (including classically controlled ones) has at most r inputs counting classical bits, fan-out of a classical bit does not enter the backward cone, and the sde and counting bounds hold with arity r: forced depth at 1e-10 is 5 for r = 2, 4 for r = 3, 3 for r = 4..8 (at 1e-100: 9, 6, 5, 5, 4 for r = 2, 3, 4, 5, 8). It **fails for free classical processing of unbounded fan-in**: a teleportation chain runs at quantum depth 5 for any length (checked exactly for n <= 4). Bounding adaptive rounds in that model is open. The sde step rests on a proof sketch plus checks, not a simulated feed-forward circuit.
- **Counting reductions (E609, verified).** Rules HH = I, CNOT CNOT = I, H-then-CNOT-target and ASAP layering cut the depth-4 count from 2^21.2 to 2^18.0 and still give exactly 235 channels. Forced depth rises 3 -> 4 at 1e-3 and 4 -> 5 at 1e-6; at 1e-10 depth 5 would need a 59.5x reduction at depth 5 (extrapolated 20-40x), so the 1e-10 bound probably stays 5. No exact depth-5 count (inconclusive).
- **Joint (cos, sin) lattice bound (E610, modelled).** Changes the constant (about 2.3-2.6 / 4^(h+1) vs about 1 / 4^(h+1)), **not the exponent**: no doubling. Numerics only to h <= 6.
- **Gaps at 1e-10 (E611, modelled).** Paper unitary circuit 768-797 layers vs bound 5: 154-159x; single comparator 285 vs 4: 71x; four-type 266 vs 4: 66x. **The 285 and 266 omit the feed-forward penalty (E203, 1.4-1.8x); with the red team's recount the four-type depth is 431, so its gap is about 108x (86x against depth 5).** Native-arity and wide-gate circuits are 32-39x but are not built circuits for the four-type case.

### 10d. Explicit noise model (E900-E907; all modelled except E900 and E902, which are counts and sampled fault injection)

Question: do the extra ancillas and gates cost more physical error than the depth reduction saves? Answer at eps = 1e-10, p = 1e-3:
- **Fault locations (E900):** the Vasconcelos-type circuits have 43-960x gridsynth's fault weight (one-comparator 460x, four-type 300x, paper 960x).
- **Single rotation, no error correction (E901):** gridsynth has the lowest total error at every p, by 12-620x. Measured fault damage shrinks the gap about 2x. No Vasconcelos variant wins anywhere in the 5x3x3x4x2x2 sensitivity grid; the closest is 3.3x worse.
- **Fault injection (E902, m <= 6, sampled):** 72-88% of single faults change the output (mean damage 0.08-0.36 vs 0.785 for a Pauli on a lone data qubit). Extrapolating to m = 19-35 is an assumption.
- **Surface-code volume (E903):** gridsynth wins qubits x time by 29-142x (lattice surgery) and 3.9-59x (Pauli-based).
- **Bystander scenario (E904):** a rotation on the critical path of a circuit with N idle data qubits. A Vasconcelos circuit wins only if it is also faster. Pauli-based hardware: break-even N* about 5e2-5e3 bystanders (one-comparator 1.8e3, four-type 5.6e2). Lattice surgery: never, above delta about 1e-27. Physical (non-FT) model: N* about 5e2-1e5, only below eps about 1e-17 and p <= 1e-6.
- **n rotations in a layer (E905):** volume ratio moves 10-25%. **Overlapping the three Rz (E906):** saves at most 14-17% of depth, because the system qubit is touched across 80-99% of the circuit.
- **What flips:** ripple phase gradient (0.81x) and the Kim-Laakkonen step (0.87x) beat gridsynth only in a corner (equal one-qubit and two-qubit error, no idle error, Vasconcelos fault damage assumed for them). Lattice surgery vs Pauli-based hardware decides whether a bystander break-even exists at all.
- **Caveats:** two unused fault-injection jobs may still be running and write extra json into track_a/noise/; factory table extrapolated below delta 1e-17; damage scaling at m = 19-35, fault injection of the phase-gradient and KL circuits, and a real lattice-surgery routing model are not done.

**Net:** the noise model backs the practicality verdict. The depth saving matters only for rotations on the critical path of large circuits, on hardware with cheap Cliffords, at very high precision.
