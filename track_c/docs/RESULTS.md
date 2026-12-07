# Explicit constants for Vasconcelos' O(log log 1/ε) R_z synthesis

> Lab notebook kept while the project ran, section by section. Scripts named here live in `src/` and run from that folder. The README has the cleaned-up summary.

All numbers come from building the actual circuit of Theorem 8 gate by gate
(`synth.py`), checking it by simulation (`verify.py`), and counting depth
exactly (`analyze.py`). To rebuild the chart run `analyze.py`, `tdepth1.py`, `measure_uncompute.py`, `recount.py` and `chart_data.py`, then `plot.py`.

**Notation.** ℓ = ⌈log₂ m⌉, where m = number of address qubits. The paper's choice
is m = ⌈log₂(1/ε) + 3.82⌉, so **ℓ ≈ log₂ log₂(1/ε)**.

## 1. Depth of one R_z(θ), exact (valid for ℓ ≥ 3, i.e. ε ≤ ~10⁻²)

| Variant | Clifford+Toffoli depth | Toffoli-depth | Clifford+T depth | T-depth |
|---|---|---|---|---|
| As written in the paper | **76ℓ + 126** | 40ℓ + 36 | 556ℓ + 516 | **120ℓ + 108** |
| Comparators in parallel | **28ℓ + 90** | 16ℓ + 12 | 220ℓ + 210 | **48ℓ + 36** |
| Parallel + lazy uncompute | **16ℓ + 69** | 10ℓ + 6 | 136ℓ + 129 | **30ℓ + 18** |

- *As written*: the three threshold comparators run one after another, each computed cleanly.
- *Parallel*: the three comparators run side by side (more ancillas).
- *Lazy*: the comparator trees stay computed until L† undoes them, instead of
  being uncomputed inside L. This halves the Toffoli count.
- Clifford+T uses an ancilla-free Toffoli with T-depth 3 (checked on all 8 inputs).
- **Arbitrary single-qubit U** (Euler decomposition): 3 × (R_z depth) + 2.

The depth is exactly linear in ℓ: the fit residual on Toffoli-depth and T-depth
is 0 for ℓ = 1…9. Worst case over angles θ.

## 2. Precision vs number of address qubits

Exact worst-case error (over θ) of the full circuit, including leakage, is
≈ C · 2⁻ᵐ:

| Rounding of n₀…n₃ | C |
|---|---|
| Paper's guarantee (Lemma 2 + Lemma 5) | ≤ 14.14 |
| Paper's rounding, measured | **4.88** |
| Optimized rounding (minimize post-amplification error) | **2.82** |

So the paper's m is about 1.5–2.3 qubits more than needed. This **rarely changes ℓ**,
so it barely affects depth. The depth is set by the tree structure, not the rounding.

## 3. By precision (one R_z, T-depth)

| ε | m | ℓ | As written | Parallel | Lazy | gridsynth T ≈ 3log₂(1/ε) | Thm 9 depth LB |
|---|---|---|---|---|---|---|---|
| 10⁻³ | 14 | 4 | 588 | 228 | 138 | 30 | 1 |
| 10⁻⁶ | 24 | 5 | 708 | 276 | 168 | 60 | 2 |
| 10⁻¹⁰ | 38 | 6 | 828 | 324 | 198 | 100 | 2 |
| 10⁻²⁰ | 71 | 7 | 948 | 372 | 228 | 199 | 3 |
| 10⁻³⁰ | 104 | 7 | 948 | 372 | 228 | 299 | 3 |
| 10⁻¹⁰⁰ | 337 | 9 | 1188 | 468 | 288 | 997 | 4 |

**Crossover with gridsynth (T-depth):** as written ε ≈ 10⁻¹²⁰; parallel ε ≈ 10⁻⁴³;
lazy ε ≈ **10⁻²³**. At precisions people actually use (10⁻³ to 10⁻¹⁵), sequential
gridsynth has lower T-depth.

## 4. Lower bound constant

Theorem 9's counting gives d ≥ (1/log₂ r)·log₂log₂(1/ε) − lower-order terms, so
the leading constant is **1/log₂ 3 ≈ 0.63** for Toffoli-width gates. Evaluating
the proof's count exactly (g = 8 gate types, r = 3) gives only d ≥ 1–4 over this
range. Compare with the upper bound slope of 16–76 per ℓ: **a gap of roughly 25–120× in the leading constant**.

## Caveats

- Depth is ASAP scheduling of a fixed gate order. It does not reorder gates that
  commute, so a smarter scheduler could do somewhat better. These are upper bounds
  for this construction.
- gridsynth is the formula 3·log₂(1/ε), not a measured run (`pip install pygridsynth`
  to measure it). Its T-depth equals its T-count, since it is a single-qubit sequence.
- Ancilla cost is large: the lazy variant uses ~900 qubits at m = 64.

## 5. With a T-depth-1 Toffoli (`python tdepth1.py`)

Each Toffoli is expanded with 4 extra ancillas so all 7 of its T gates fit in one
layer (depth 9, T-depth 1, checked on all 8 inputs). The full R_z circuits were
re-simulated with this expansion and give the same operator.

| Variant | T-depth | Clifford+T depth |
|---|---|---|
| As written | **40ℓ + 36** | 392ℓ + 270 |
| Parallel | **16ℓ + 12** | 154ℓ + 120 |
| Lazy | **10ℓ + 6** | 93ℓ + 84 |

T-depth now equals Toffoli-depth exactly.

| ε | ℓ | As written | Parallel | Lazy | gridsynth T ≈ 3log₂(1/ε) |
|---|---|---|---|---|---|
| 10⁻³ | 4 | 196 | 76 | 46 | 30 |
| 10⁻⁶ | 5 | 236 | 92 | **56** | 60 |
| 10⁻¹⁰ | 6 | 276 | 108 | **66** | 100 |
| 10⁻¹⁵ | 6 | 276 | 108 | **66** | 149 |
| 10⁻³⁰ | 7 | 316 | 124 | **76** | 299 |

**New T-depth crossover with gridsynth:** lazy ε ≈ **10⁻⁵·⁷ (≈ 2×10⁻⁶)**,
parallel ε ≈ 10⁻¹⁰·⁹, as written ε ≈ 10⁻³¹·⁸. The lazy circuit now has lower
T-depth than gridsynth across the whole practical range, e.g. 66 vs 100 at 10⁻¹⁰
and 66 vs 149 at 10⁻¹⁵.

**Costs and caveats for this section:**
- **Extra ancillas:** at most 61 Toffolis share one layer (lazy, m = 64), so
  about 244 more qubits (~894 + 244 in total). For counting depth I gave every
  Toffoli its own fresh ancillas. Reusing a bank of 244 should not change depth,
  but I did not build that version.
- **Total depth is still worse.** Lazy Clifford+T depth is 645 at ε = 10⁻¹⁰.
  gridsynth's total depth is roughly 1–3 × its T-count (~100–300), so gridsynth
  is still shallower overall. The win is only in T-depth. T-depth is the
  measure that matters when magic-state T gates dominate the runtime, which is
  the paper's argument in Open Question 3.

## 6. Different multi-qubit gate sets (`python widegates.py`)

Changing the single-qubit gates does nothing here: the circuit's single-qubit
part is all Clifford, and all precision-dependent depth comes from the
multi-qubit gate in the comparator and reflection trees. So this section varies
that gate instead: **native k-controlled gates** (MCX/C^kZ, as on neutral-atom
hardware), with and without **native Fan-Out**. Trees branch k ways. Every
native gate counts as one layer. 120 circuits (m = 2–6, k = 2, 3, 4, 8) were
simulated and all are correct.

Total depth of one R_z(θ), worst case over the angle:

| Max controls k | Fan-Out | 10⁻³ | 10⁻⁶ | 10⁻¹⁰ | 10⁻¹⁵ | 10⁻³⁰ | LB constant 1/log₂(k+1) |
|---|---|---|---|---|---|---|---|
| 2 (Toffoli), section 1 lazy | – | 133 | 149 | 165 | 165 | 181 | 0.63 |
| 2 (k-ary merge) | no | 181 | 203 | 237 | 237 | 265 | 0.63 |
| 4 | no | 131 | 159 | 159 | 159 | 193 | 0.43 |
| 4 | yes | 125 | 153 | 153 | 153 | 187 | 0.43 |
| 8 | yes | 125 | 125 | 125 | 125 | 159 | 0.32 |
| 16 | yes | 97 | 125 | 125 | 125 | 131 | 0.25 |
| unbounded (k = m) | no | 115 | 121 | 127 | 127 | 139 | – |
| unbounded (k = m) | yes | **97** | **97** | **97** | **97** | 103 | – |

**What this shows**
- **The paper's width–depth trade-off holds.** With unbounded-width gates and
  Fan-Out the depth is essentially constant (97–103) from 10⁻³ to 10⁻³⁰. Without
  Fan-Out it still creeps up (115 → 139), because copying the shared bits takes
  a log-depth CNOT tree. Fan-Out is needed for true constant depth.
- **The savings at realistic precision are modest:** best binary 165 vs 125
  (k = 8 + Fan-Out) vs 97 (unbounded) at 10⁻¹⁰, i.e. 25–40% less depth. Most
  of the depth is the fixed overhead (the 3 calls to W and 2 reflections from
  amplification, Hadamard layers, leaves, SELECT), not the log log term. **To
  cut depth further, attack the constant b, not the slope a.**
- **The lower bound constant drops as 1/log₂(k+1)** (0.63 → 0.25 for k = 16),
  so wider gates loosen both bounds together.
- The generic k-ary merge at k = 2 (237) is worse than the hand-tuned binary
  merge of section 1 (165). Each k-ary level spends ~5 layers on copies and the
  OR step. A tuned k-ary merge would shift all the k ≥ 3 rows down.

**Caveats**
- Counting a k-controlled gate as one layer is a modelling choice. On real
  hardware, fidelity and gate time get worse as k grows. A weighted cost per k
  would be the natural next step.
- On physical (non-error-corrected) hardware an arbitrary R_z is usually
  native anyway. These results matter where multi-controlled gates are
  available at the *logical* level.
- Qubit counts (4,000–17,000) are inflated by padding the tree to a full
  power of k. Padding leaves are constants and could be folded away.

## 7. Cutting the fixed overhead (`python lean.py`)

Profile of the best previous circuit (lazy, m = 64): depth 165 = 3 × W (45) +
2 × R₀ (15). Inside W, the comparators spent 2 layers per tree level, and the
three comparators queued up to read the same address bits.

Changes in the "lean" circuit (same block encoding, same amplification):
1. **One layer per tree level.** Each tree node keeps as many copies of its
   equality bit as its ancestors need, so all Toffolis of a level run at once.
   The less-than bit is updated in place (L_hi ^= E_hi ∧ L_lo).
2. **No queueing on address bits.** Each address bit is fanned out by a
   doubling CNOT tree to every copy the three comparators need. Negated copies
   are pre-flipped in the first layer, alongside the Hadamards.
3. **Constant folding.** Padding leaves and always-zero bits create no gates.

36 circuits simulated (m = 2–7), all correct, including after Clifford+T expansion.

| Metric (one R_z) | Lazy (before) | Lean (now) |
|---|---|---|
| Clifford+Toffoli depth | 16ℓ + 69 | **11ℓ + 54** |
| Toffoli-depth | 10ℓ + 6 | **10ℓ** |
| T-depth, T-depth-1 Toffoli | 10ℓ + 6 | **10ℓ** |
| T-depth, T-depth-3 Toffoli | 30ℓ + 18 | **30ℓ** |
| Clifford+T depth, T-depth-1 Toffoli | 93ℓ + 84 | **~78ℓ + 81** (645 → 579 at ℓ = 6) |

| ε | ℓ | Depth before → after | T-depth (T-depth-1) before → after | gridsynth T |
|---|---|---|---|---|
| 10⁻³ | 4 | 133 → 97 | 46 → 40 | 30 |
| 10⁻⁶ | 5 | 149 → 113 | 56 → 50 | 60 |
| 10⁻¹⁰ | 6 | 165 → **123** | 66 → **60** | 100 |
| 10⁻¹⁵ | 6 | 165 → 123 | 66 → 60 | 149 |
| 10⁻³⁰ | 7 | 181 → 133 | 76 → 70 | 299 |

**T-depth crossover with gridsynth:** now ε ≈ **10⁻⁵·¹** (was 10⁻⁵·⁷).

**What's left.** The T-depth is now exactly 10ℓ with no constant. The 10 comes
from the structure: amplification needs 3 calls to W, each with a compute and
an uncompute pass through the comparator tree (6ℓ), plus 2 reflections, each
computing and uncomputing an AND tree (4ℓ). Plain rescheduling can't go lower.

**Cost:** more qubits. Holding the copies takes O(m log m) ancillas: about
1,200 at m = 64 (lazy used ~900) and about 13,000 at m = 512.

**Next idea (not built):** half of those 10 passes are *uncompute* passes. In
fault-tolerant practice an AND can be uncomputed with a measurement and a
Clifford fix-up, using no T gates (Gidney 2018). That would cut T-depth to
about 5ℓ, and the crossover would move to roughly ε ≈ 10⁻³. It steps outside the
paper's model, which forbids intermediate measurements, so report it separately.

## 8. Measurement-based uncompute (`python measure_uncompute.py`)

Every Toffoli in the lean circuit is now an AND onto a fresh ancilla. The
in-place less-than update became AND + CNOT. Every *uncompute* of an AND is
done by measurement (Gidney 2018): Hadamard the ancilla, measure it, and if
the result is 1 apply a CZ between the two controls. **No T gates on any
uncompute pass.** Note this steps outside the paper's model, which forbids
intermediate measurements; it is standard fault-tolerant practice.

Checked: 25 circuits × 3 inputs (including a superposition) × both forced
measurement outcomes give exactly the coherent circuit's final state, also
after full Clifford+T expansion.

| Metric (one R_z) | Lean | Lean + measured uncompute |
|---|---|---|
| T-depth (T-depth-1 AND) | 10ℓ | **5ℓ** |
| Clifford+T depth (measure + feed-forward = 2 layers) | ~78ℓ + 81 | **~57ℓ + 57** |
| Clifford+Toffoli depth | 11ℓ + 54 | 23ℓ + 54 (each uncompute is now 3 steps instead of 1) |

> **Correction:** the measurement and T-count columns in sections 8–10 were
> counted at m = 2^ℓ (the largest m with that ℓ, e.g. m = 64 for ℓ = 6),
> not at the m each ε actually needs (m = 38 at 10⁻¹⁰). T-depth only depends on
> ℓ, so the T-depth columns are right, but the T-counts are overstated by about
> 1.5–2.5×. **Section 11 has the corrected counts.** The relative improvements
> still hold.

| ε | ℓ | T-depth | gridsynth T ≈ 3log₂(1/ε) | Clifford+T depth | measurements | T-count (overstated, see §11) |
|---|---|---|---|---|---|---|
| 10⁻³ | 4 | **20** | 30 | 295 | 249 | 1,743 |
| 10⁻⁶ | 5 | **25** | 60 | 350 | 653 | 4,571 |
| 10⁻¹⁰ | 6 | **30** | 100 | 411 | 1,698 | 11,886 |
| 10⁻¹⁵ | 6 | **30** | 149 | 411 | 1,698 | 11,886 |
| 10⁻³⁰ | 7 | **35** | 299 | 466 | 3,581 | 25,067 |

**T-depth crossover with gridsynth: ε ≈ 10⁻²·¹.** The circuit has lower
T-depth than gridsynth at every precision anyone uses: 3.3× lower at 10⁻¹⁰,
5× at 10⁻¹⁵.

**The cost: far more T gates in total.** At the true m for 10⁻¹⁰ (m = 38) the
T-count is ~5,200 versus ~100 for gridsynth, about 52× (section 11). Every one of
those T gates needs a magic state, so this trades a lot of space (magic-state
factories, ~640 qubits plus the T-depth-1 ancillas) for time. It pays off only if T *latency* is the bottleneck
and magic states are plentiful. Using Gidney's 4-T AND instead of the 7-T,
T-depth-1 Toffoli would cut T-count by ~40% at T-depth 2 per AND.

Other caveats: each measured uncompute needs classical feed-forward (counted
here as one layer); about 5ℓ of them sit on the critical path. Total
Clifford+T depth (411 at 10⁻¹⁰) is still above gridsynth's likely 100–300.

## Summary of the improvements (ε = 10⁻¹⁰, one R_z)

| Version | T-depth | Beats gridsynth (T-depth) below |
|---|---|---|
| Paper as written, T-depth-3 Toffoli | 828 | 10⁻¹²⁰ |
| Parallel + lazy, T-depth-3 | 198 | 10⁻²³ |
| Parallel + lazy, T-depth-1 | 66 | 10⁻⁵·⁷ |
| Lean, T-depth-1 | 60 | 10⁻⁵·¹ |
| Lean + measured uncompute | **30** | **10⁻²·¹** |

## 9. Gidney's 4-T AND (`python gidney.py`)

Every AND in the measured-uncompute circuit now uses Gidney's temporary
logical-AND: 4 T gates instead of 7. It uses the identity
CCZ = CS(a,b) · [T on t, a⊕t, b⊕t, a⊕b⊕t with signs +,−,−,+], applied with t in
|+⟩. A Hadamard and an S on the target then remove the leftover CS. One extra
ancilla holds the 4th parity, so all 4 T gates fit in **one layer** (Gidney's
ancilla-free form has T-depth 2). The gate is checked on all inputs, including
relative phases. 16 full circuits × 3 inputs × both measurement outcomes match
the coherent circuit.

| ε | T-depth | T-count, 7-T → 4-T | gridsynth T-count | Clifford+T depth, 7-T → 4-T |
|---|---|---|---|---|
| 10⁻³ | 20 | 1,743 → **996** | ~30 | 295 → 275 |
| 10⁻⁶ | 25 | 4,571 → **2,612** | ~60 | 350 → 325 |
| 10⁻¹⁰ | 30 | 11,886 → **6,792** | ~100 | 411 → 381 |
| 10⁻¹⁵ | 30 | 11,886 → **6,792** | ~149 | 411 → 381 |
| 10⁻³⁰ | 35 | 25,067 → **14,324** | ~299 | 466 → 431 |

- **T-count down 43%**, exactly 4/7. At the true m for 10⁻¹⁰ the gap to
  gridsynth shrinks from ~52× to **~30×** (section 11). The table above is at
  m = 2^ℓ and overstates the T-counts.
- **T-depth unchanged at 5ℓ**, so the crossover stays at ε ≈ 10⁻²·¹.
- **Clifford+T depth down ~7%** (411 → 381 at 10⁻¹⁰).
- **Fewer extra ancillas:** 1 per AND instead of 4.

**What's left in the T-count.** Total T-count = 4 × (number of ANDs), and the
lean layout has about 1,700 ANDs at m = 64. Most of them are the extra
equality-bit copies that buy one layer per tree level, which grow like m·log m.
That's a T-depth vs T-count trade-off inside the comparator. The lazy layout
(2 layers per level, no extra copies) has about 1,260 compute-side Toffolis at
m = 64, roughly 25% fewer, but twice the T-depth per level (not built with
measured uncompute).

## 10. Fewer equality-bit copies (`python frugal.py`)

The lean comparator made extra copies of each equality bit E by computing the
same AND several times, about (levels − r)/2 ANDs per node. The "frugal"
comparator computes each E **once** and makes the one extra copy it ever needs
with a **CNOT, which costs no T gates**. Nodes whose E is never read get no AND
at all. Each tree level still has one T layer. The CNOT copy adds a Clifford
layer between levels, which mostly hides in the existing schedule.

30 circuits checked: coherent version against −R_z(θ), and the measured +
Gidney version against its coherent twin for both measurement outcomes.

All numbers below use measured uncompute + Gidney's 4-T AND:

| ℓ | ε example | T-depth | T-count lean → frugal | ANDs | Clifford+T depth | qubits |
|---|---|---|---|---|---|---|
| 4 | 10⁻³ | 20 | 996 → **780** (−22%) | 249 → 195 | 275 → 275 | 226 → 190 |
| 5 | 10⁻⁶ | 25 | 2,612 → **1,784** (−32%) | 653 → 446 | 325 → 325 | 543 → 405 |
| 6 | 10⁻¹⁰, 10⁻¹⁵ | 30 | 6,792 → **4,200** (−38%) | 1,698 → 1,050 | 381 → 381 | 1,345 → 913 |
| 7 | 10⁻³⁰ | 35 | 14,324 → **7,088** (−51%) | 3,581 → 1,772 | 431 → 437 | 2,826 → 1,620 |
| 9 | 10⁻¹⁰⁰ | 45 | 70,460 → **23,984** (−66%) | 17,615 → 5,996 | 525 → 549 | 13,584 → 5,838 |

- **T-depth unchanged (5ℓ)**, so the crossover with gridsynth stays at ε ≈ 10⁻²·¹.
- **T-count down 38% at 10⁻¹⁰**, and more at higher precision, because the
  saving grows with ℓ: ANDs now grow like m, not m·log m.
- **Total depth essentially unchanged**, and about 30% fewer qubits.
- The table above is at m = 2^ℓ (worst m per ℓ). At the true m per ε, the
  frugal circuit's T-count is about 21× gridsynth at 10⁻¹⁰ (section 11).

**Next idea (not built):** the three interval comparators could become two.
Split the address by its top bit into a "real" half and an "imaginary" half,
each needing one threshold on m − 1 bits. That removes about a third of the
comparator ANDs. It also improves the rounding error from 2√2/2ᵐ to √2/2ᵐ,
which saves one address qubit.

## 11. Two comparators instead of three, and corrected T-counts

### Two-comparator encoding (`python two_comparators.py`)

The top address bit splits the superposition into a "real" half and an
"imaginary" half. With x the low m − 1 bits:

- top = 0: apply +I if x < a, else −I
- top = 1: apply −iZ if x < b, else +iZ

The block is again diag(z̄, z) with z = ((2a − 2ᵐ⁻¹) + i(2b − 2ᵐ⁻¹)) / 2ᵐ. Only
**two** comparators are needed, each on m − 1 bits, and the four-way one-hot
indicator logic is gone. SELECT becomes a few CZs on the top bit.
Nearest-integer rounding gives a block error of at most √2/2ᵐ (vs 2√2/2ᵐ),
so the paper-style guarantee needs **one fewer address qubit**. The measured
worst case is the same as before (4.88 · 2⁻ᵐ). Optimized rounding gives
3.97 · 2⁻ᵐ, a bit worse than the three-comparator 2.82, so the qubit saving
comes from the guarantee, not the actual error.

84 circuits checked: every angle and m = 2–7, both roundings, plus measured +
Gidney versions against the coherent circuit for both measurement outcomes.

### Corrected T-counts at the m each ε actually needs (`python recount.py`)

All rows: lean layout, measured uncompute, T-depth-1 ANDs. m is the
paper-style guaranteed value (38 for 10⁻¹⁰ with 3 comparators, 37 with 2).

| ε | T-depth | 7-T Toffoli | + Gidney 4-T AND | + CNOT copies | + two comparators | gridsynth |
|---|---|---|---|---|---|---|
| 10⁻³ | 20 | 1,358 | 776 | 668 | **492** | ~30 |
| 10⁻⁶ | 25 | 2,905 | 1,660 | 1,264 | **1,028** | ~60 |
| 10⁻¹⁰ | 30 | 5,222 | 2,984 | 2,084 | **1,716** | ~100 |
| 10⁻¹⁵ | 30 | 8,302 | 4,744 | 3,052 | **2,456** | ~149 |
| 10⁻³⁰ | 35 | 18,872 | 10,784 | 5,996 | **3,984** | ~299 |

| ε | Final version: T-count vs gridsynth | Clifford+T depth | measurements | qubits |
|---|---|---|---|---|
| 10⁻³ | 16× | 263 | 123 | 115 |
| 10⁻⁶ | 17× | 319 | 257 | 225 |
| 10⁻¹⁰ | **17×** | 375 | 429 | 373 |
| 10⁻¹⁵ | 16× | 375 | 614 | 531 |
| 10⁻³⁰ | 13× | 425 | 996 | 925 |

(qubits = the circuit's own qubits; each Gidney AND adds one short-lived ancilla
on top of that.)

**What the two-comparator step did** (vs CNOT copies, three comparators):
- **T-count down 18–34%** (2,084 → 1,716 at 10⁻¹⁰).
- **About 20–30% fewer qubits and measurements.**
- **T-depth never worse.** *(Corrected in section 12: an earlier claim that it
  drops to 37 and 39 at 10⁻⁵⁰ and 10⁻¹⁰⁰ came from float-precision thresholds.
  With exact thresholds it is 45 at 10⁻¹⁰⁰, the same as three comparators.)*
- Total Clifford+T depth slightly lower (381 → 375 at 10⁻¹⁰).

**Overall at ε = 10⁻¹⁰:** T-count 5,222 → **1,716** (−67%) with T-depth
fixed at 30. The gap to gridsynth's total T gates went from ~52× to **~17×**,
while T-depth is 3.3× *lower* than gridsynth's.

### Chart

`figures/depth_vs_eps.png` now has two panels. **Top:** T-depth of every version. The
two-comparator line (dotted) sits on the measured-uncompute line and dips
slightly below it at very high precision. **Bottom:** total T-count (log
scale) of the four measured-uncompute versions against gridsynth, computed at
every precision from 10⁻² to 10⁻¹⁰⁰ by `chart_data.py`. With measured
uncompute, T-count is just (T per AND) × (number of ANDs), and this shortcut
matches the full Clifford+T count exactly at 10⁻¹⁰ and 10⁻³⁰.

## 12. Changes after comparing with the companion project

We read the companion C191A project (Gr1nx-bitbit/physics_c191a_final_project),
which attacked the same paper with a different emphasis (proved error
constants, lower bounds, a noise model). What we took from it and what it
changed:

### Things we checked that did not need changing

- **Measurement feed-forward.** Their red team found that their scheduler let
  the classically controlled CZ of a measured uncompute run before its
  measurement, which made their depths 1.4–1.8× too low (their E203). Ours
  does not: `MFIX` is one 2-layer gate on all three qubits (`synth.depth`), so
  the CZ waits for the measurement. Our total depths stand.

### Measured gridsynth (`python gridsynth_baseline.py`)

12 random angles per ε, `pygridsynth`, achieved error checked in mpmath.

| ε | T-count mean (max) | word length | depth, Cliffords merged | achieved / requested ε |
|---|---|---|---|---|
| 10⁻³ | 32.7 (36) | 86 | 66 | ≤ 0.48 |
| 10⁻⁶ | 63.3 (66) | 161 | 128 | ≤ 0.50 |
| 10⁻¹⁰ | 103.3 (106) | 265 | 207 | ≤ 0.48 |
| 10⁻¹⁵ | 153.3 (156) | 385 | 308 | ≤ 0.48 |
| 10⁻³⁰ | 304.0 (306) | 764 | 609 | ≤ 0.50 |
| 10⁻⁶⁰ | 603.5 (606) | 1513 | 1208 | ≤ 0.50 |

Fits: T = 3.017·log₂(1/ε) + 3.00, merged depth = 6.03·log₂(1/ε) + 6.8. This
matches the companion project's run (their E012, E205). Recomputed T-depth
crossovers: as written 10⁻¹¹⁸, parallel 10⁻⁴¹·⁸, lazy 10⁻²²·⁵, lazy + T-depth-1
10⁻⁵·⁵, lean 10⁻⁴·⁷, measured uncompute and four-type at 10⁻² or above (the
chart starts at 10⁻²).

### Optimized rounding with a proved constant

Our two-comparator lattice at m bits is their single-comparator lattice at
m − 1 bits. They proved its optimal-rounding constant: c ≤ 2.0 for m − 1 ≤ 22
(interval arithmetic) and c ≤ 2.003 beyond (their E500, E501). So
E ≤ 4.006 · 2⁻ᵐ, matching our sampled 3.97. `m_two_opt` uses this: m = 36 at
10⁻¹⁰ instead of 37, with T-count 1,716 → 1,588. The optimizer now uses the
stable cubic form of the error, E² = 4X² + 12Y² + 8Y(X² + Y²) with
z = e^{it}(½ + Y + iX). The closed form 2 − 2α cos(·) loses all its digits to
cancellation at m ≈ 36.

### Four-type encoding (`python four_type.py`)

See README Result 5 for the construction. Implementation notes:
- Leaf literals are parities of copies of x_i, b₀, b₁ and g. The copies come
  from the same doubling CNOT trees as the address bits, and the XORs are
  applied after the trees finish, so no tree ever reads a modified copy.
- **Scheduling fix.** The first version computed g = b₀ ∧ b₁ on b₀ and b₁
  directly. Every copy of b₀ then waited for that AND's T layer, which pushed
  every β-dependent leaf back by one layer. g is now computed from its own
  copies of b₀ and b₁, made first, so only g-dependent literals wait.
- **Even-sum weights.** With n₀ + n₁ + n₂ + n₃ even, the lowest threshold bit
  has no g term. That bit's leaf sits at the bottom of the "less-than" chain
  (ℓ ANDs to the root), so this removes one T layer per block encoding: T-depth
  31 → 28 at 10⁻¹⁰.
- **Proved constant for even-sum weights.** Doubling the best plain weights at
  m − 1 bits gives even-sum weights at m bits with the same z. So the even-sum
  error at m bits is at most 19.74 / 4ᵐ⁻¹ = 79 / 4ᵐ, and m is chosen with that
  constant (one bit more than plain). An earlier version used 19.74 · √2,
  which was not proved; switching changes nothing at 10⁻¹⁰ or 10⁻³⁰ and adds
  one bit elsewhere. At 10⁻³ plain weights are then as shallow and cheaper.

Sampled worst case of E · 4ᵐ (3,000 random angles per m, a lower bound on the
supremum):

| m | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| plain | 6.37 | 6.29 | 7.03 | 7.46 | 7.34 | 6.95 | 6.43 | 6.56 | 7.28 | 7.37 | 6.81 |
| even-sum | 8.45 | 9.08 | 8.16 | 8.79 | 10.52 | 9.74 | 8.84 | 8.54 | 8.81 | 10.00 | 8.98 |

| ε | variant | m | T-depth | T-count | Clifford+T depth | qubits | measurements |
|---|---|---|---|---|---|---|---|
| 10⁻³ | plain / even | 8 / 9 | 23 / 23 | 318 / 350 | 289 / 309 | 95 / 106 | 78 / 86 |
| 10⁻⁶ | plain / even | 13 / 14 | 26 / 23 | 514 / 570 | 361 / 341 | 155 / 162 | 127 / 141 |
| 10⁻¹⁰ | plain / even | 19 / 20 | 31 / 28 | 766 / 822 | 407 / 365 | 222 / 236 | 190 / 204 |
| 10⁻¹⁵ | plain / even | 28 / 29 | 31 / 28 | 1,150 / 1,194 | 419 / 409 | 328 / 341 | 286 / 297 |
| 10⁻³⁰ | plain / even | 52 / 53 | 36 / 33 | 2,182 / 2,214 | 467 / 457 | 619 / 642 | 544 / 552 |
| 10⁻⁵⁰ | plain / even | 86 / 87 | 41 / 38 | 3,594 / 3,662 | 523 / 521 | 1,009 / 1,063 | 897 / 914 |
| 10⁻¹⁰⁰ | plain / even | 169 / 170 | 46 / 43 | 7,114 / 7,086 | 575 / 551 | 1,998 / 1,987 | 1,777 / 1,770 |

Even-sum T-depth = 3(ℓ + 1) + 2⌈log₂(m + 2)⌉ in every row. Each block
encoding costs ℓ + 1 T layers (the leaf "less-than" AND, then ℓ tree levels),
and each reflection costs ⌈log₂(m + 2)⌉. The remaining extra layer comes from
g: the "equal" products of any subtree containing a g-dependent leaf start one
layer late.

### Float-precision thresholds (bug fix)

`dyadic_weights` and `two_weights` computed Q·p in doubles. For m above about
53, the thresholds then had all-zero low bits, and constant folding dropped
those leaves, undercounting T at 10⁻³⁰ and beyond (two comparators at
10⁻³⁰: 3,984 → 4,920). Both now use mpmath for m > 40, which leaves every
m ≤ 40 result unchanged. `recount.py` now also asserts that every built circuit
meets its target error, wherever double precision can tell (ε ≥ 10⁻¹³).
