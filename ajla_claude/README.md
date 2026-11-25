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
  T-depth is 828, against about 100 for gridsynth, the standard sequential
  method. It only wins below ε ≈ 10⁻¹²⁰.
- **Rearranging the same circuit cuts T-depth to exactly 10ℓ** (60 at 10⁻¹⁰),
  which beats gridsynth below ε ≈ 10⁻⁵.
- **Undoing ANDs by measurement halves it again to 5ℓ** (30 at 10⁻¹⁰, 3.3×
  below gridsynth). This wins at every ε below about 10⁻², but it steps outside
  the paper's model.
- **The price is total T gates.** Our best version needs 1,716 at 10⁻¹⁰, about
  17× gridsynth, down from 5,222 before three T-count fixes.
- **Wide gates confirm the paper's trade-off.** With unbounded-width gates plus
  Fan-Out the depth is essentially constant (97), but that is only 25–40%
  shallower than the binary circuit at realistic precision.
- **The bounds are far apart.** The lower bound's leading constant is about
  0.63, against upper-bound slopes of 16–76 per ℓ.

Every circuit was checked by simulation. The gridsynth figures come from the
formula 3·log₂(1/ε), not a measured run.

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
  m = ⌈log₂(5 · 2√2 / ε)⌉, which gives m = 38 at ε = 10⁻¹⁰.
- **Baseline.** gridsynth's T-count is taken as 3·log₂(1/ε). It is a
  single-qubit sequence, so its T-depth equals its T-count.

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
gridsynth's ~100. It only has lower T-depth than gridsynth below ε ≈ 10⁻¹²⁰.

**Error.** The worst-case error we measured is 4.88 · 2⁻ᵐ, where the paper
guarantees 14.1 · 2⁻ᵐ. Rounding n₀…n₃ to minimise the error after
amplification gives 2.82 · 2⁻ᵐ. That saves about 2 address qubits but rarely
changes ℓ, so depth barely moves.

## Result 2: cutting T-depth

Rearranging the circuit, without changing its math, cut T-depth at
ε = 10⁻¹⁰ from 828 to 30, below gridsynth's ~100.

| Step (each added to the one above) | T-depth at 10⁻¹⁰ | Beats gridsynth below ε |
| --- | --- | --- |
| As written (T-depth-3 Toffoli) | 828 | 10⁻¹²⁰ |
| Parallel + lazy uncompute | 198 | 10⁻²³ |
| + T-depth-1 Toffoli | 66 | 10⁻⁵·⁷ |
| + lean layout | 60 | 10⁻⁵·¹ |
| + measured uncompute | **30** | **10⁻²·¹** |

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
to the block encoding.

## Result 3: cutting the total T-count

The measured version needs many more T gates in total than gridsynth. Three
changes cut that by two thirds without touching the T-depth: 5,222 down to
1,716 at ε = 10⁻¹⁰.

| Step (each added to the one above) | T-count at 10⁻¹⁰ | Times gridsynth |
| --- | --- | --- |
| Measured uncompute, 7-T Toffoli | 5,222 | 52× |
| + Gidney 4-T AND | 2,984 | 30× |
| + CNOT copies | 2,084 | 21× |
| + two comparators | **1,716** | **17×** |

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

The final version at several precisions:

| ε | T-depth (gridsynth) | T-count (gridsynth) | Clifford+T depth | Measurements | Qubits |
| --- | --- | --- | --- | --- | --- |
| 10⁻³ | 20 (30) | 492 (30) | 263 | 123 | 115 |
| 10⁻⁶ | 25 (60) | 1,028 (60) | 319 | 257 | 225 |
| 10⁻¹⁰ | 30 (100) | 1,716 (100) | 375 | 429 | 373 |
| 10⁻¹⁵ | 30 (149) | 2,456 (149) | 375 | 614 | 531 |
| 10⁻³⁰ | 35 (299) | 3,984 (299) | 425 | 996 | 925 |

Qubits are the circuit's own; each Gidney AND briefly adds one more. This
trades total T gates for speed. It only pays off when T latency is the
bottleneck and magic states are plentiful.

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
below our upper bounds.

## Caveats and corrections

Our circuits win only on T-depth. Total depth and total T gates are still
worse than gridsynth.

- **gridsynth is a formula, not a run.** Its T-count is taken as 3·log₂(1/ε).
  Running `pygridsynth` would give measured numbers.
- **Total depth.** Our best Clifford+T depth is 375 at 10⁻¹⁰, against roughly
  100–300 for gridsynth.
- **Measured uncompute is outside the paper's model,** which allows no
  mid-circuit measurements. Each one also needs a fast classical decision,
  which we count as one layer.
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
| `recount.py` | T-counts at the true m for each ε | `results_recount.json` |
| `chart_data.py` | Curves for the chart, every precision 10⁻² to 10⁻¹⁰⁰ | `results_chart.json` |
| `plot.py` | Draws the two-panel chart | `figures/depth_vs_eps.png` |

## Running it

Requires Python 3.10+ with numpy (and matplotlib for the chart).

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
python recount.py
python chart_data.py
python plot.py
```

## Next steps

- [ ] Run `pygridsynth` for T-count and total depth at 10⁻³ to 10⁻³⁰, and redo
      the crossovers
- [ ] Rerun the scripts and reproduce Result 1 independently, one person per
      version
- [ ] Try a construction with fewer than 3 calls to the block encoding, the
      only way below T-depth 5ℓ
- [ ] Tighten the Theorem 9 lower bound toward the upper bounds
- [ ] Give k-controlled gates a cost that grows with k, and redo Result 4
- [ ] Report results for an arbitrary single-qubit gate (3 R_z's), not just
      one R_z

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
