# Depth-Optimal Quantum Compilation: Explicit Constants

C191A final project, Fall 2026. An extension of F. Vasconcelos,
*Depth-Optimal Quantum Compilation* ([arXiv:2609.34659](https://arxiv.org/abs/2609.34659)).

The paper shows that any single-qubit gate can be approximated to error ε in
depth Θ(log log 1/ε), but gives no constants. We rebuilt its R_z(θ) circuit
gate by gate, checked it by simulation, measured its exact depth, and then cut
that depth and its T-count with a series of circuit changes.

![T-depth and T-count against precision](figures/depth_vs_eps.png)

## Summary

As written, one R_z(θ) has depth **76ℓ + 126** (Clifford + Toffoli gates),
where ℓ = ⌈log₂ m⌉ ≈ log₂ log₂(1/ε) and m is the number of address qubits.

- **The paper's circuit as written is slow in practice.** At ε = 10⁻¹⁰ its
  T-depth is 828, against 103 for gridsynth, the standard sequential
  method. It only wins below ε ≈ 10⁻¹¹⁸.
- **Rearranging the same circuit cuts T-depth to exactly 10ℓ** (60 at 10⁻¹⁰),
  which beats gridsynth below ε ≈ 10⁻⁵.
- **Undoing ANDs by measurement halves it again to 5ℓ** (30 at 10⁻¹⁰, 3.4×
  below gridsynth). This wins at every ε below 10⁻², but it steps outside
  the paper's model.
- **A four-type encoding halves the address register** (Result 5, an idea from
  a companion project). Its error falls as 4⁻ᵐ instead of 2⁻ᵐ, so 10⁻¹⁰ needs
  20 address qubits instead of 37. In our layout that gives **T-depth 28,
  822 T gates and 236 qubits at 10⁻¹⁰**, against 30, 1,716 and 373 before.
- **Repeat-until-success replaces amplification** (Result 6, suggested by
  F. Vasconcelos). One block encoding, then measure. Every outcome is a
  known exact z-rotation, so failures are corrected by retargeting the next
  attempt. At 10⁻¹⁰: **expected T-depth 15, 307 T gates, 145 qubits**,
  against 28, 822 and 236 with amplification. The cost is random: the 99th
  percentile T-depth is 62.
- **8 branches plus mixing improve it again** (Result 7). At 10⁻¹⁰:
  **expected T-depth 8.7 (99th percentile 24), 110 T gates, 144 qubits.**
  Mixing meets ε only on average over random circuit choices.
- **It still beats gridsynth without mid-circuit measurement,** inside the
  paper's model: T-depth 58 and 2,666 T gates at 10⁻¹⁰, against 828 and
  32,788 for the paper's circuit and 103 T-depth for gridsynth. Most of that
  gain comes from the layout changes, which alone give 60.
- **The price is still total T gates.** 822 is 8× gridsynth, down from 5,222
  (51×) before the T-count fixes.
- **Wide gates confirm the paper's trade-off.** With unbounded-width gates plus
  Fan-Out the depth is essentially constant (97), but that is only 25–40%
  shallower than the binary circuit at realistic precision.
- **The bounds are far apart.** The lower bound's leading constant is about
  0.63, against upper-bound slopes of 16–76 per ℓ.

Every circuit was checked by simulation. gridsynth is measured with
`pygridsynth` (12 random angles per precision).

## Background: the paper's circuit

Her circuit for R_z(θ) has four steps.

1. **Approximate one number.** Write ½e^{iθ/2} with four integer weights
   n₀…n₃ that sum to 2ᵐ, using m ≈ log₂(1/ε) + 3.8 address qubits (Lemma 2).
2. **Block encoding W.** Put the m address qubits in uniform superposition,
   find which of four intervals the address falls in, apply I, −I, −iZ or iZ,
   then undo. The top-left block of W is about ½ R_z(θ).
3. **Amplify once.** One round of oblivious amplitude amplification,
   W · R₀ · W† · R₀ · W, turns ½ R_z(θ) into −R_z(θ).
4. **Any gate.** An arbitrary single-qubit gate is three R_z's and two
   Hadamards (Euler angles).

```mermaid
flowchart LR
  subgraph W["Block encoding W"]
    H1["H on m qubits"] --> C["Comparators<br/>depth ℓ"] --> S[SELECT] --> U["Undo comparators<br/>depth ℓ"] --> H2["H on m qubits"]
  end
  subgraph A["One round of amplification"]
    W1[W] --> R1["Reflection R₀<br/>depth ℓ"] --> Wd["W†"] --> R2["Reflection R₀<br/>depth ℓ"] --> W2[W] --> Out["≈ −R_z(θ)"]
  end
```

Only the comparators and the reflection grow with precision: each is a binary
Toffoli tree of depth ℓ = ⌈log₂ m⌉. That is where the log log comes from. The
matching lower bound (Theorem 9) counts how many different circuits fit in a
light cone, giving depth of at least about log_r log(1/ε) for gates on at most
r qubits.

## What we set out to do

1. **Find the actual constants** a and b in depth = a·ℓ + b, and check whether
   the log log circuit beats gridsynth at any precision people use.
2. **See how the constants change with other gate sets.**

Swapping the single-qubit gates changes nothing here, because every
single-qubit gate in the circuit is a Clifford gate. All the depth that grows
with precision comes from the multi-qubit gate that builds the comparator and
reflection trees. So we varied that gate: standard Toffoli, Toffoli with
T-depth 1, Gidney's AND, and native k-controlled gates with and without
Fan-Out.

## How we did it

A small Python toolkit (numpy only, no Qiskit) in [`src/`](src/) builds every
gate of the circuit, simulates it, and counts its depth exactly.

- **Circuit builder.** For a given angle θ and number of address qubits m, it
  produces the full gate list, following the proof of Theorem 8 step by step.
  Each variant is a switch on the same builder.
- **Simulator.** A sparse state-vector simulator checks that each circuit
  equals −R_z(θ), and that its error matches the paper's exact formula
  (eq. 72), leakage included. For circuits with mid-circuit measurements, each
  measurement is forced to 0 and to 1, and both must give the same state as the
  fully coherent circuit.
- **Clifford+T expansion.** Toffolis expand with T-depth 3 (no ancillas) or
  T-depth 1 (4 ancillas); ANDs expand as Gidney's 4-T AND. Each expansion is
  checked on every input, phases included.
- **Depth counting.** Gates are scheduled as early as possible, giving total
  depth, Toffoli-depth, T-depth (counting only T layers) and T-count.
- **Sweeps and fits.** m runs from 2 to 512, worst case over 4–6 angles, and we
  fit depth = a·ℓ + b. The fits are exact: zero residual for every T-depth
  formula.
- **Precision.** m comes from the paper's guaranteed choice,
  m = ⌈log₂(5 · 2√2 / ε)⌉, which gives m = 38 at ε = 10⁻¹⁰ (later versions
  use the guarantee for their own encoding, see Results 3 and 5).
- **Baseline.** gridsynth is run with `pygridsynth` on 12 random angles per
  precision from 10⁻² to 10⁻⁶⁰. Its T-count fits 3.02·log₂(1/ε) + 3.0 (103 at
  10⁻¹⁰). It is a single-qubit sequence, so its T-depth equals its T-count.
  Its total depth, with each run of Clifford gates merged into one layer, is
  about 2× its T-count (207 at 10⁻¹⁰).

Several hundred simulated circuits across all versions matched their predicted
error.

## Result 1: the constants of the paper's circuit

As written, one R_z(θ) has depth 76ℓ + 126, and T-depth 120ℓ + 108 with
standard Toffolis. Two simple rearrangements, with the same math, shrink the
constants by 3–4×.

| Version | What changes | Clifford + Toffoli depth | T-depth, T-depth-3 Toffoli | T-depth, T-depth-1 Toffoli |
| --- | --- | --- | --- | --- |
| As written | 3 comparators one after another, each cleaned up before the next | 76ℓ + 126 | 120ℓ + 108 | 40ℓ + 36 |
| Parallel | 3 comparators side by side | 28ℓ + 90 | 48ℓ + 36 | 16ℓ + 12 |
| Parallel + lazy uncompute | comparator trees undone once, at the end of the block encoding | 16ℓ + 69 | 30ℓ + 18 | 10ℓ + 6 |

All formulas are exact for ℓ ≥ 3 (ε ≤ about 10⁻²), worst case over the angle.
For an arbitrary single-qubit gate, multiply by 3 and add 2.

At ε = 10⁻¹⁰ (m = 38, ℓ = 6) the paper's circuit has T-depth 828 against
gridsynth's 103. It only has lower T-depth than gridsynth below ε ≈ 10⁻¹¹⁸.

**Error.** The worst-case error we measured is 4.88 · 2⁻ᵐ, where the paper
guarantees 14.1 · 2⁻ᵐ. Rounding n₀…n₃ to minimise the error after
amplification gives 2.82 · 2⁻ᵐ. That saves about 2 address qubits but rarely
changes ℓ, so depth barely moves.

## Result 2: cutting T-depth

Rearranging the circuit, without changing its math, cut T-depth at
ε = 10⁻¹⁰ from 828 to 30, below gridsynth's 103. The four-type encoding of
Result 5 then takes it to 28.

| Step (each added to the one above) | T-depth at 10⁻¹⁰ | Beats gridsynth below ε |
| --- | --- | --- |
| As written (T-depth-3 Toffoli) | 828 | 10⁻¹¹⁸ |
| Parallel + lazy uncompute | 198 | 10⁻²²·⁵ |
| + T-depth-1 Toffoli | 66 | 10⁻⁵·⁵ |
| + lean layout | 60 | 10⁻⁴·⁷ |
| + measured uncompute | 30 | 10⁻² or above |
| Four-type encoding (Result 5) | **28** | **10⁻² or above** |

Crossovers are against measured gridsynth; the chart starts at 10⁻².

1. **Parallel + lazy uncompute** (Result 1): the three comparators run side by
   side and their trees are undone once.
2. **T-depth-1 Toffoli:** 4 extra ancillas per Toffoli let all 7 of its T gates
   run in one layer.
3. **Lean layout:** each tree level takes one Toffoli layer, because every node
   keeps spare copies of its "equal so far" bit. Address bits are copied out
   first so comparators don't wait on each other, and constant bits are
   skipped. T-depth becomes exactly 10ℓ.
4. **Measured uncompute:** every AND is undone by a Hadamard, a measurement,
   and a CZ if the result is 1 (Gidney 2018). That uses no T gates, so T-depth
   becomes exactly 5ℓ. It steps outside the paper's model, which allows no
   mid-circuit measurements.

5ℓ is the floor for this construction. Amplification needs 3 calls to the
block encoding and 2 reflections, which makes 10 tree passes of depth ℓ, and
measured uncompute makes the 5 undo passes free. Going lower needs fewer calls
to the block encoding, or fewer address bits per call (Result 5). Result 6
replaces amplification with one call per attempt.

## Result 3: cutting the total T-count

The measured version needs many more T gates in total than gridsynth. Four
changes cut that by 70% without touching the T-depth, 5,222 down to 1,588 at
ε = 10⁻¹⁰, and the four-type encoding (Result 5) halves it again.

| Step (each added to the one above) | T-count at 10⁻¹⁰ | Times gridsynth |
| --- | --- | --- |
| Measured uncompute, 7-T Toffoli | 5,222 | 51× |
| + Gidney 4-T AND | 2,984 | 29× |
| + CNOT copies | 2,084 | 20× |
| + two comparators | 1,716 | 17× |
| + optimized rounding, proved constant | 1,588 | 15× |
| Four-type encoding (Result 5) | **822** | **8×** |

- **Gidney's 4-T AND.** An AND onto a fresh qubit needs only 4 T gates instead
  of a Toffoli's 7. One extra ancilla keeps all four in a single layer. This
  cuts the T-count by exactly 43%.
- **CNOT copies.** Each tree node computes its "equal so far" bit once and
  copies it with a CNOT, which needs no T gates. The number of ANDs now grows
  like m instead of m·log m.
- **Two comparators instead of three.** The top address bit splits the
  superposition into a real half (+I or −I) and an imaginary half (−iZ or +iZ),
  each needing one threshold on m − 1 bits. The guaranteed rounding error
  halves, which saves one address qubit.
- **Optimized rounding with a proved constant.** This encoding at m bits is
  the companion project's single-comparator lattice at m − 1 bits, whose
  worst-case error after optimal rounding is proved to be at most
  2.003 · 2⁻⁽ᵐ⁻¹⁾ (their ledger E500, E501). Our sampled constant, 3.97 · 2⁻ᵐ,
  agrees. That saves one more address qubit (m = 36 at 10⁻¹⁰).

The two-comparator version at several precisions (the four-type version is in
Result 5):

| ε | T-depth (gridsynth) | T-count (gridsynth) | Clifford+T depth | Measurements | Qubits |
| --- | --- | --- | --- | --- | --- |
| 10⁻³ | 20 (33) | 448 (33) | 263 | 112 | 108 |
| 10⁻⁶ | 25 (63) | 900 (63) | 319 | 225 | 208 |
| 10⁻¹⁰ | 30 (103) | 1,588 (103) | 375 | 397 | 355 |
| 10⁻¹⁵ | 30 (153) | 2,316 (153) | 375 | 579 | 516 |
| 10⁻³⁰ | 35 (304) | 4,876 (304) | 431 | 1,219 | 1,050 |

Qubits are the circuit's own; each Gidney AND briefly adds one more. This
trades total T gates for speed. It only pays off when T latency is the
bottleneck and magic states are plentiful.

## Result 5: the four-type encoding (2 bits of precision per address qubit)

A companion C191A project ([Gr1nx-bitbit/physics_c191a_final_project](https://github.com/Gr1nx-bitbit/physics_c191a_final_project),
ledger entries E502 and E250–E255) proposed using **four** branch types
instead of two. We rebuilt it in our own layout (lean tree, CNOT copies,
measured uncompute, Gidney ANDs) in [`src/four_type.py`](src/four_type.py).

- **Encoding.** Two branch qubits β = (b₀, b₁) pick a type j = b₀ + 2b₁.
  SELECT applies +U_j if the address x is below a threshold M_j, and −U_j
  otherwise, with U_j = R_z(jπ/2). The block is diag(z̄, z) with
  z = Σⱼ nⱼ ωʲ / 2ᵐ⁺¹, ω = e^{iπ/4}. These z's form the rank-4 lattice Z[ω], so
  the best rounding has error about C / 4ᵐ instead of C / 2ᵐ.
- **One comparator.** Bit i of the threshold M_β is a Boolean function of β,
  c ⊕ a₀b₀ ⊕ a₁b₁ ⊕ a_g·g with g = b₀ ∧ b₁ (one AND per block encoding). So
  every leaf "equal" bit is a CNOT parity (no T gates), and each leaf
  "less-than" bit costs one AND. The controlled U_j costs 2 T gates and runs
  in parallel with the comparator.
- **Even-sum weights save a T layer.** If n₀ + n₁ + n₂ + n₃ is even, the
  lowest threshold bit never depends on g, and the comparator's deepest path
  (through that bit) gets one T layer shorter. T-depth is then exactly
  **3(ℓ + 1) + 2⌈log₂(m + 2)⌉** at every precision we ran.
- **Precision.** With unconstrained weights the companion project proved
  sup E · 4ᵐ ≤ 19.74 (for m = 8–40, 48, 64, 80, 100, 128). We sampled 3,000
  angles per m for m = 6–16: the worst case was 7.5, and 10.5 with even-sum
  weights. For even-sum weights we choose m with C = 4 · 19.74 = 79, which is
  also proved: doubling the best unconstrained weights at m − 1 bits gives
  even-sum weights at m bits with the same z, so the even-sum error at m bits
  is at most 19.74 / 4ᵐ⁻¹. Even-sum weights therefore always use one more bit
  than unconstrained ones. That gives m = 20 at 10⁻¹⁰.

Checks: our weight search equals the exhaustive optimum for m = 2–4. 105
circuits simulated for m = 2–6 (both weight types, edge cases with thresholds
at 0 and 2ᵐ) match the exact error. The measured + Gidney versions match the
coherent circuit for both measurement outcomes (m ≤ 4). Every built circuit up
to 10⁻¹⁵ meets its target error at all six angles.

| ε | m | T-depth (gridsynth) | T-count (gridsynth) | Clifford+T depth (gridsynth) | Measurements | Qubits |
| --- | --- | --- | --- | --- | --- | --- |
| 10⁻³ | 9 | 23 (33) | 350 (33) | 309 (66) | 86 | 106 |
| 10⁻⁶ | 14 | 23 (63) | 570 (63) | 341 (128) | 141 | 162 |
| 10⁻¹⁰ | 20 | **28** (103) | **822** (103) | 365 (207) | 204 | **236** |
| 10⁻¹⁵ | 29 | 28 (153) | 1,194 (153) | 409 (308) | 297 | 341 |
| 10⁻³⁰ | 53 | 33 (304) | 2,214 (304) | 457 (609) | 552 | 642 |

Compared with the two-comparator version (Result 3):
- **T-count about halved** (822 vs 1,588 at 10⁻¹⁰; 8× gridsynth instead of 15×).
- **Qubits about a third fewer** (236 vs 355 at 10⁻¹⁰).
- **T-depth 2–3 lower** at 10⁻⁶ and below (28 vs 30 at 10⁻¹⁰), but 3 higher
  at 10⁻³ (23 vs 20).
- **Total depth about the same** (365 vs 375 at 10⁻¹⁰). It is still above
  gridsynth's merged depth at 10⁻¹⁵ (409 vs 308), but below it at 10⁻³⁰ (457 vs
  609).

Without the parity constraint, m = 19 at 10⁻¹⁰ and the circuit has 766 T
gates and 222 qubits, but T-depth 31. At 10⁻³ the unconstrained version is
the better choice: same T-depth (23), 318 T gates, 95 qubits.

### Without mid-circuit measurement

Measured uncompute and Gidney's AND both need mid-circuit measurement, which
the paper's model does not allow. Dropping them gives a circuit inside her
model. Every AND becomes a Toffoli, and each Toffoli is undone by running it
again. Run `python four_type.py --coherent`. It takes the worst case over the
same six angles and writes `results_four_coherent.json`.

| ε | m | T-depth (gridsynth) | T-count (gridsynth) | Clifford+T depth (gridsynth) | Qubits | T-depth-3 Toffolis: T-depth / qubits |
| --- | --- | --- | --- | --- | --- | --- |
| 10⁻³ | 8 | 42 (33) | 1,098 (33) | 401 (66) | 712 | 126 / 88 |
| 10⁻⁶ | 13 | 52 (63) | 1,784 (63) | 515 (128) | 1,159 | 156 / 143 |
| 10⁻¹⁰ | 19 | **58** (103) | **2,666** (103) | 575 (207) | 1,724 | 174 / 204 |
| 10⁻¹⁵ | 28 | 58 (153) | 4,010 (153) | 581 (308) | 2,578 | 174 / 303 |
| 10⁻³⁰ | 52 | 68 (304) | 7,622 (304) | 653 (609) | 4,921 | 204 / 569 |

- **Against the paper's circuit at 10⁻¹⁰:** T-depth 58 vs 828 (14× lower),
  T-count 2,666 vs 32,788 (12× lower).
- **Against gridsynth:** lower T-depth from 10⁻⁶ down (58 vs 103 at 10⁻¹⁰),
  but higher at 10⁻³ (42 vs 33). T-count is 26× gridsynth at 10⁻¹⁰.
- **Against the measured four-type circuit:** about twice the T-depth (58 vs
  28) and 3.2× the T gates (2,666 vs 822). Without measurement each undo
  costs as many T gates as the compute.
- **Most of the T-depth gain is the layout.** The two-type lean layout of
  Result 2 already reaches 60 at 10⁻¹⁰ without measurement. Here, the
  four-type encoding mainly cuts the address register (19 qubits instead of
  37), and with it the T-count.
- **Even-sum weights don't help here.** They save a T layer only when the
  undo is free. Without measurement they give the same or a higher T-depth
  and more T gates, so this table uses plain weights.
- **Qubits are high as built.** Each T-depth-1 Toffoli gets 4 fresh ancillas
  that are never reused, giving 1,724 qubits at 10⁻¹⁰. With T-depth-3
  Toffolis (no ancillas) it needs 204 qubits, at T-depth 174. Reusing
  ancillas would land somewhere in between; we have not built that.

## Result 6: repeat-until-success instead of amplification

F. Vasconcelos suggested replacing the amplitude amplification step with
mid-circuit measurement. We run the four-type block encoding W once, then
measure its m + 2 register qubits (address and branch). Code and checks are
in [`src/rus.py`](src/rus.py).

- **Every outcome is a known rotation.** Each branch of W applies
  diag(c̄, c) to the target, with c = ±ωʲ. So outcome y leaves the target in
  exactly R_z(2 arg S_y)ψ, where S_y is the Walsh–Hadamard coefficient of the
  branch values at y. Its probability |S_y|²/4ᵐ⁺² does not depend on ψ.
  y = 0 gives S₀ = z, the block-encoded value. We simulated 56 block
  encodings (m = 2–5) and every outcome matched to 6 · 10⁻¹⁶.
- **The protocol.** Target θ. Run W with weights for θ and measure. If y = 0,
  the target got R_z(2 arg z), and we stop. Otherwise it got a known
  R_z(φ_y), so the next attempt targets θ − φ_y with new weights. Each
  attempt succeeds with probability p = |z|².
- **Only the angle of z matters.** Amplification needs |z| = ½ exactly.
  Here the error is |arg z − θ/2|, and the weights should make |z| as large
  as possible. The four-type values fill an octagon with |z| ≤ 0.65 and
  inradius 0.60, so p can reach about 0.36–0.43. That gives about 2.6
  attempts on average, against 4 at |z| = ½.
- **Fewer address qubits.** One real condition instead of two means many
  more usable weight vectors. We found m = 5, 8, 12, 16 and 30 suffice at
  10⁻³, 10⁻⁶, 10⁻¹⁰, 10⁻¹⁵ and 10⁻³⁰, roughly log₂(1/ε)/3. With
  amplification it is 9, 14, 20, 29 and 53. The heuristic count of lattice
  points suggests log₂(1/ε)/4 is possible, so the search may not be optimal.
- **Weight search.** For each angle, LLL reduction of a rank-4 lattice,
  then Babai's nearest-plane step and a local search around 16 target radii,
  all in 60-digit arithmetic (mpmath). It matches exhaustive search in all
  360 cases checked (m = 4–6).

Monte Carlo over 120 runs per row, each from a random starting angle. Every
attempt uses its own weights, and its resources come from building that
circuit (measured uncompute, Gidney ANDs). For m ≤ 18, failures are drawn
from the exact outcome distribution. Above that, the next angle is drawn
uniformly, which gave the same attempt counts where we compared both (2.67
vs 2.65 at 10⁻³).

| ε | m | Attempts: mean (p99) | T-depth: mean (p99) | T-count: mean (p99) | Clifford+T depth, mean | Qubits | With amplification: T-depth / T-count / qubits | gridsynth: T-depth / depth |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10⁻³ | 5 | 2.8 (10) | 12.5 (45) | 123 (453) | 191 | 69 | 23 / 350 / 106 | 33 / 66 |
| 10⁻⁶ | 8 | 3.0 (14) | 13.9 (64) | 221 (988) | 220 | 105 | 23 / 570 / 162 | 63 / 128 |
| 10⁻¹⁰ | 12 | 2.7 (11) | **15.2** (62) | **307** (1,307) | 237 | **145** | 28 / 822 / 236 | 103 / 207 |
| 10⁻¹⁵ | 16 | 2.9 (10) | 15.9 (53) | 455 (1,566) | 255 | 190 | 28 / 1,194 / 341 | 153 / 308 |
| 10⁻³⁰ | 30 | 2.7 (11) | 17.1 (68) | 839 (3,386) | 277 | 347 | 33 / 2,214 / 642 | 304 / 609 |

Each m is the smallest at which the search met ε at 100 sampled angles and
at every angle the protocol produced. At 10⁻¹⁰, m = 11 failed once in 120
runs, so we use 12. One attempt costs T-depth 5–7. With 120 runs, the means
are good to about ±10%.

Against amplification (Result 5):
- **Expected T-depth about halved** (15 vs 28 at 10⁻¹⁰, 17 vs 33 at 10⁻³⁰).
- **T-count 2.6–2.8× lower** (307 vs 822 at 10⁻¹⁰). That is 3× gridsynth,
  down from 8×.
- **Total depth 35–40% lower**, and now close to gridsynth's at 10⁻¹⁰ (237
  vs 207). It is below gridsynth's from 10⁻¹⁵ down.
- **Qubits 35–45% fewer** (145 vs 236 at 10⁻¹⁰).

The costs:
- **The cost is random.** Attempts are geometric. The 99th-percentile
  T-depth (45–68) is 3–5× the mean and 2–3× amplification's fixed
  T-depth. It is below gridsynth's from 10⁻¹⁰ down (62 vs 103), level at
  10⁻⁶ (64 vs 63), and above it at 10⁻³ (45 vs 33). This matters most
  for rotations on the critical path, where the worst case sets the
  schedule.
- **Classical work between attempts.** After a failure, the controller
  computes S_y and the new target angle, finds new weights, and loads them
  as classically controlled gates before the next attempt can start. S_y is
  an exact sum in Z[ω], computable in O(m) steps, and the weight search is
  an LLL step in dimension 4. That should take microseconds in optimized
  code, but it adds a reaction-time step to every attempt, which our depth
  counts do not include.
- **No proved error constant yet.** m comes from sampled angles, not a
  bound like the companion project's 19.74/4ᵐ. An angle the search cannot
  serve at the chosen m would need one more address bit.
- **Mid-circuit measurement is required**, as for the measured-uncompute
  versions.

## Result 7: two improvements to repeat-until-success

Two changes to Result 6, tried separately and together (`src/tricks.py`, 80
random angles per precision):

- **8 branches.** A third branch qubit gives 8 branches, assigned unevenly
  to the four types (3+3+1+1, 4+2+1+1, 2+4+1+1 or 5+1+1+1, picked per
  angle). The type with more branches gets a wider weight range, so z can be
  longer in the target's direction. |z| goes from about 0.6 to about 0.8, so
  success per attempt goes from about 0.35 to about 0.6. The type and
  threshold bits are parities of AND products of the 3 branch qubits. All 72
  random patterns we simulated give the intended rotation on every outcome
  (max deviation 10⁻¹⁵). As far as we know this is our own construction.
- **Mixing** (Campbell 2017, Hastings 2017). Instead of one weight vector
  with angle error ≤ ε, pick at random between one that overshoots by s_a and
  one that undershoots by s_b. The average channel's error is about s_a·s_b,
  so each needs only about √ε. That cuts m by about 40%.

We also count **reaction depth**: T layers plus measurement-feedback layers
plus one classical step per attempt. On hardware with slow measurement this
sets the time.

At 10⁻¹⁰:

| Method | m | Attempts | T-depth mean (p99) | T-count | Clifford+T depth | Reaction depth mean (p99) | Qubits |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Amplification (Result 5) | 20 | 1 | 28 | 822 | 365 | 56 | 236 |
| RUS (Result 6) | 11 | 3.31 | 18.1 (57) | 342 | 282 | 39.4 (125) | 132 |
| RUS + mixing | 7 | 4.06 | 18.2 (63) | 258 | 287 | 40.5 (139) | 89 |
| RUS + 8 branches | 10 | 1.94 | 12.6 (32) | 206 | 197 | 27.1 (70) | 217 |
| **RUS + 8 branches + mixing** | **6** | **1.57** | **8.7 (24)** | **110** | **134** | **19.0 (53)** | **144** |
| gridsynth | – | 1 | 103 | 103 | 207 | – | 1 |
| BRS repeat-until-success (formula) | – | – | ≈ 38 | ≈ 38 | – | – | 2 |
| Kim, catalytic (formula) | – | 1 | 3 | ≈ 9,100 | – | – | ≈ 1,190 (incl. catalyst) |

T-depth, mean (p99), at every precision:

| ε | Amplification | RUS | + mixing | + 8 branches | + 8 branches + mixing | gridsynth | BRS | Kim |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10⁻³ | 23 | 14.5 (45) | 10.1 (35) | 7.6 (17) | **6.7 (17)** | 33 | 11.5 | 3 |
| 10⁻⁶ | 23 | 13.9 (52) | 12.5 (41) | 9.0 (27) | **8.8 (24)** | 63 | 22.9 | 3 |
| 10⁻¹⁰ | 28 | 18.1 (57) | 18.2 (63) | 12.6 (32) | **8.7 (24)** | 103 | 38.2 | 3 |
| 10⁻¹⁵ | 28 | 18.2 (58) | 15.0 (53) | 11.0 (38) | **8.7 (25)** | 153 | 57.3 | 3 |
| 10⁻³⁰ | 33 | 18.7 (62) | 14.2 (35) | **11.1 (27)** | 12.3 (34) | 304 | 114.6 | 3 |

T-count / qubits:

| ε | Amplification | RUS | + mixing | + 8 branches | + 8 branches + mixing | Kim |
| --- | --- | --- | --- | --- | --- | --- |
| 10⁻³ | 350 / 106 | 143 / 68 | 72 / 45 | 69 / 117 | **51 / 95** | 1,176 / 132 |
| 10⁻⁶ | 570 / 162 | 218 / 103 | 121 / 73 | 112 / 146 | **82 / 110** | 3,696 / 462 |
| 10⁻¹⁰ | 822 / 236 | 342 / 132 | 258 / 89 | 206 / 217 | **110 / 144** | 9,065 / 1,190 |
| 10⁻¹⁵ | 1,194 / 341 | 502 / 176 | 248 / 125 | 255 / 293 | **136 / 181** | 19,656 / 2,652 |
| 10⁻³⁰ | 2,214 / 642 | 877 / 345 | 417 / 184 | 473 / 532 | **285 / 293** | 74,256 / 10,302 |

- **8 branches matter most for depth.** Attempts drop from about 3 to about
  1.6, which roughly halves both the mean and the 99th-percentile T-depth.
- **Mixing matters most for size.** It barely moves T-depth on its own, but
  it about halves T-count and qubits.
- **Together: expected T-depth about 9 and 110 T gates at 10⁻¹⁰.** That is
  3× less T-depth and 7× fewer T gates than amplification, and 12× less
  T-depth than gridsynth at about the same T-count. The 99th percentile (24)
  is now below amplification's fixed 28.
- **Kim's catalytic rotation has T-depth 3,** which we do not match. It needs
  a catalyst state of about 1,000 qubits and about 80× our T-count at 10⁻¹⁰,
  and preparing the catalyst is a separate cost.

**Update (2026-12-06): choosing m to minimize T-depth.** The tables above use
the smallest m that meets ε. `tricks.py` now tries m_min, m_min + 1 and
m_min + 2 on 40 angles, keeps the m with the lowest mean T-depth, and reports
a fresh 80-angle sample at that m (`results_tricks.json`). At 10⁻¹⁰ this gives
RUS 14.7 (p99 40), 277 T, 130 qubits at m = 11; + 8 branches 10.4 (36), 188 T,
226 qubits at m = 11; + 8 branches + mixing 8.7 (25), 127 T, 179 qubits at
m = 7. These are the numbers in the course report. `figure5.py` draws the
report's two figures (`figures/tcount_vs_precision.png`,
`figures/tdepth_vs_precision.png`) from `results_rus_sweep.json`, which is
still the minimal-m sweep, cut off at 10⁻⁷⁰ for the mixing variant. Below about
10⁻⁴⁵ the weight search needs more than 60 digits; `best_m` now raises
mpmath's precision with ε.

Caveats:
- **Mixing changes the guarantee.** It meets ε for the average channel (in
  diamond norm), not for each circuit. Plain RUS and 8 branches without
  mixing meet ε for every circuit.
- **Small samples.** Two cells are out of line: RUS + mixing at 10⁻¹⁰
  (4.06 attempts) and the combined variant at 10⁻³⁰. At the smallest m that
  meets ε there are few weight choices, so |z| comes out smaller. Allowing
  m + 1 when it buys a longer z would likely smooth these out.
- **Above m = 14, attempt counts use a model** for the failure outcomes
  (the failure angle is assumed uniform), not exact simulation.
- **The literature rows are formulas,** not our simulation: BRS is its
  expected T-count of 1.15 log₂(1/ε), and Kim's counts follow his circuit
  sizes, with 7 T gates per Toffoli.

## Result 4: other multi-qubit gate sets

With unbounded-width gates plus Fan-Out the depth is essentially constant, as
the paper predicts, but at realistic precision that is only 25–40% shallower
than the binary circuit. Here the trees branch k ways using native
k-controlled gates (like the multi-controlled Z on neutral-atom hardware), and
each native gate counts as one time step. 120 circuits were checked by
simulation.

| Gate set | Depth at 10⁻³ | Depth at 10⁻¹⁰ | Depth at 10⁻³⁰ | Lower-bound constant |
| --- | --- | --- | --- | --- |
| Toffoli (parallel + lazy) | 133 | 165 | 181 | 0.63 |
| 8 controls + Fan-Out | 125 | 125 | 159 | 0.32 |
| Any number of controls, no Fan-Out | 115 | 127 | 139 | – |
| Any number of controls + Fan-Out | **97** | **97** | **103** | – |

- **Fan-Out is needed for true constant depth.** Without it, copying shared
  bits takes a log-depth CNOT tree, so depth still creeps up.
- **Most of the depth is fixed overhead,** not the log log term: 3 calls to the
  block encoding and 2 reflections, plus Hadamard layers and SELECT. That
  finding led to the layout changes in Result 2.
- **The lower bound loosens too.** Its leading constant is 1/log₂(k + 1), from
  0.63 for Toffolis down to 0.25 for 16 controls.

The lower bound itself (Theorem 9) is a counting argument. Evaluating its
count exactly for our gate set gives only depth ≥ 1–4 over this range, far
below our upper bounds. The companion project tightened it with exact circuit
counts plus a second, denominator-based argument: depth ≥ 5 at 10⁻¹⁰ and 8–9
at 10⁻¹⁰⁰ for {H, T, CNOT}-type gates (their E600, E603). That is still far
below our circuits, and it does not cover circuits with mid-circuit
measurements like our best ones (their E608 covers a restricted case).

## Caveats and corrections

Our circuits win on T-depth. Total T gates are still 7–8× gridsynth at every
precision. Total depth is worse than gridsynth's down to at least 10⁻¹⁵, and
better only by 10⁻³⁰.

- **gridsynth gets slightly more than it needs.** Its achieved error is
  0.47–0.50 of the requested ε, so at equal achieved error it would need about
  3 fewer T gates. We compare at requested ε, the same convention the
  companion project used.
- **Total depth.** Our best Clifford+T depth is 365 at 10⁻¹⁰, against 207 for
  gridsynth with Cliffords merged (265 counting every letter).
- **Volume and noise.** The companion project costs magic-state factories and
  a noise model for the same family of circuits. Gridsynth has the smallest
  space-time volume at every ε they tried, and the lowest total error without
  error correction (their E702, E901). A T-depth win matters only for
  rotations on the critical path of a large circuit.
- **The four-type error constants are proved only at the m values the
  companion project checked** (8–40, 48, 64, 80, 100, 128). Both are far
  above the worst case we sampled (19.74 vs 7.5, and 79 vs 10.5), so they
  cost up to one extra bit of m.
- **Above m = 22 the four-type thresholds are random**, because the exact
  weight search no longer fits in memory. Resource counts depend only on the
  thresholds' bit patterns, and we take the worst of six draws. Simulation
  covers m ≤ 6.
- **Correction to the high-precision T-counts.** The thresholds were computed
  in double precision, so for m above about 53 their low bits came out as
  zeros. Constant folding then skipped those bits, which made T-counts at
  10⁻³⁰ too low (two comparators: 4,920, not 3,984). They are now computed
  exactly (mpmath) for m > 40, which leaves every m ≤ 40 result unchanged. The
  same bug caused the lab notebook's claim that the two-comparator T-depth drops
  to 37 and 39 at 10⁻⁵⁰ and 10⁻¹⁰⁰. It is 45 at 10⁻¹⁰⁰, like the other versions.
  The m = 2^ℓ tables in sections 8–10 of the lab notebook (already marked as
  overstated) also used float thresholds for m ≥ 64 and were not rerun.
- **Measured uncompute is outside the paper's model,** which allows no
  mid-circuit measurements. Each one also needs a fast classical decision,
  which we count as one layer. The version inside the model has T-depth 58
  at 10⁻¹⁰ (Result 5, "Without mid-circuit measurement").
- **Depths are upper bounds for each construction.** Gates are scheduled in a
  fixed order; a scheduler that reorders commuting gates could do somewhat
  better.
- **Wide gates are idealised.** A k-controlled gate costs one step for every k.
  Real hardware gets slower and noisier as k grows.
- **Correction to earlier T-counts.** Our first T-count tables used the largest
  m for each ℓ (m = 64 at ℓ = 6) instead of the m each ε needs (m = 38 at
  10⁻¹⁰). That overstated T-counts by about 2×. All numbers here are counted
  at the true m. T-depth only depends on ℓ and was never affected.
- **Correction to the hand example.** For m = 3, θ = π/3 the total error is
  0.217, not 0.063. Leakage out of the block (√0.043 ≈ 0.21) is most of it. It
  is still within the paper's bound of 0.335.

## Repository layout

```
README.md            this write-up
docs/RESULTS.md      full lab notebook: every table, section by section
figures/             depth_vs_eps.png (T-depth and T-count against precision)
src/                 code and the JSON results it produces
```

| Script (in `src/`) | What it does | Writes |
| --- | --- | --- |
| `synth.py` | Circuit builder, simulator, Clifford+T expansion, depth counter | – |
| `verify.py` | Checks the paper's circuit by simulation | – |
| `analyze.py` | Sweeps the three basic versions; fits constants, error constant, lower bound | `results.json` |
| `tdepth1.py` | T-depth-1 Toffoli | `results_tdepth1.json` |
| `widegates.py` | k-controlled gates, with and without Fan-Out | `results_wide.json` |
| `lean.py` | Lean layout; also holds the CNOT-copy and two-comparator builders | `results_lean.json` |
| `measure_uncompute.py` | Measurement-based uncompute | `results_meas.json` |
| `gidney.py` | Gidney's 4-T AND | `results_gidney.json` |
| `frugal.py` | One AND per equality bit (CNOT copies) | `results_frugal.json` |
| `two_comparators.py` | Two comparators instead of three | `results_two.json` |
| `four_type.py` | Four-type encoding: weight search, simulation checks, error constants, resources; `--coherent` for the version without measurement | `results_four.json`, `results_four_coherent.json` |
| `gridsynth_baseline.py` | Measured gridsynth baseline (needs `pygridsynth`) | `results_gridsynth.json` |
| `rus.py` | Repeat-until-success: outcome check, lattice weight search, protocol simulation | `results_rus.json` |
| `tricks.py` | RUS with 8 branches and/or mixing, reaction depth, 8-branch simulation check | `results_tricks.json` |
| `rus_sweep.py` | RUS curves against precision (10⁻² to 10⁻⁸⁰) for the figures | `results_rus_sweep.json`, `.csv` |
| `figure5.py` | The report's T-count and T-depth figures; counts the paper's and rearranged circuits at every precision | `results_fig5.json`, `figures/t*_vs_precision.png` |
| `recount.py` | T-counts at the true m for each ε, with the achieved error checked | `results_recount.json` |
| `chart_data.py` | Curves for the chart, every precision 10⁻² to 10⁻¹⁰⁰ | `results_chart.json` |
| `plot.py` | Draws the two-panel chart | `figures/depth_vs_eps.png` |

## Running it

Requires Python 3.10+ with numpy and mpmath (matplotlib for the chart,
`pygridsynth` for the gridsynth baseline).

```bash
pip install -r requirements.txt
cd src
python verify.py
```

Each script is self-contained and runs from `src/`. The results JSON files are
already included, so `python plot.py` redraws the chart straight away. To
recompute everything, run in this order (the larger sweeps take a few minutes
each):

```bash
cd src
python analyze.py
python tdepth1.py
python widegates.py
python lean.py
python measure_uncompute.py
python gidney.py
python frugal.py
python two_comparators.py
python four_type.py
python four_type.py --coherent
python gridsynth_baseline.py
python rus.py
python tricks.py
python recount.py
python chart_data.py
python plot.py
```

## Next steps

- [x] Run `pygridsynth` for T-count and total depth, and redo the crossovers
- [ ] Prove the even-sum four-type error constant, or bound it with interval
      arithmetic the way the companion project did for unconstrained weights
- [ ] Remove the g = b₀ ∧ b₁ layer from the four-type comparator, which would
      bring its T-depth to 3ℓ + 2⌈log₂(m + 2)⌉ (25 at 10⁻¹⁰)
- [ ] Rerun the scripts and reproduce Result 1 independently, one person per
      version
- [x] Try a construction with fewer than 3 calls to the block encoding
      (Result 6, repeat-until-success)
- [x] Repeat-until-success: raise the success probability above ~0.38
      (Result 7: 8 branches reach about 0.6)
- [ ] Repeat-until-success: prove an error constant for its weights, and
      time the classical feed-forward between attempts
- [ ] Tighten the Theorem 9 lower bound toward the upper bounds
- [ ] Give k-controlled gates a cost that grows with k, and redo Result 4
- [ ] Report results for an arbitrary single-qubit gate (3 R_z's), not just
      one R_z. The companion project estimates that overlapping the three
      saves at most 14–17% (their E906).

## References

- F. Vasconcelos, *Depth-Optimal Quantum Compilation*,
  [arXiv:2609.34659](https://arxiv.org/abs/2609.34659) (2026).
- D. W. Berry, A. M. Childs, R. Cleve, R. Kothari, R. D. Somma, *Exponential
  improvement in precision for simulating sparse Hamiltonians*, STOC 2014
  (oblivious amplitude amplification).
- C. Gidney, *Halving the cost of quantum addition*, Quantum 2, 74 (2018)
  (temporary logical-AND and measurement-based uncompute).
- P. Selinger, *Quantum circuits of T-depth one*, Phys. Rev. A 87, 042302
  (2013).
- N. J. Ross, P. Selinger, *Optimal ancilla-free Clifford+T approximation of
  z-rotations*, Quantum Inf. Comput. 16 (2016) (gridsynth).
- Companion C191A project, *Concrete constants for depth-optimal
  single-qubit synthesis*,
  [Gr1nx-bitbit/physics_c191a_final_project](https://github.com/Gr1nx-bitbit/physics_c191a_final_project)
  (four-type encoding, proved error constants, lower bounds, noise model).
- Hindlycke and Larsson, arXiv:2404.05618 (2024): a comparator-based R_z with
  integer weights, the closest prior art to our comparator encodings.
