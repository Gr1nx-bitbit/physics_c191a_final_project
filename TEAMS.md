# Teams, categories and verification structure

Companion to `CONSOLIDATION.md` (findings ranked by impact), `REPORT.md` (full results) and `RUNBOOK.md` (replication).
This document describes who produced what, how results were checked, and how the work divides into categories.
Entry identifiers (`E###`) refer to `research_log/entries/`.

## 1. Overview

The project had two tracks and one cross-cutting concern:
- **Track A**: concrete costs (qubits, T gates, depth, error) of the Vasconcelos single-qubit synthesis, and alternatives to it.
- **Track B**: concrete lower bounds on the depth of any such synthesis.
- **Cross-cutting**: independent verification and novelty checking of every claim.

The work was divided among ten teams (nine specialist teams plus a coordinating role). Each team had a fixed mandate, owned one
directory, and wrote findings to a shared append-only ledger under its own range of entry numbers. Only the coordinating role merged
results into the reports and index.

## 2. Teams

| team | ledger block | directory | mandate | entries (status mix) |
|---|---|---|---|---|
| Coordination (lead) | E001-E099 | `track_a/*.py`, `track_b/*.py` (first pass), `research_log/` | initial scripts, ledger rules, consolidation, reports | 12 (7 verified, 3 modelled, 1 refuted, 1 conjectured) |
| Circuit compiler | E100-E199 | `track_a/compile/` | build circuits as explicit Clifford+T gate lists; simulate; measure real resources | 10 (6 verified, 2 modelled, 1 refuted, 1 inconclusive) |
| Red team | E200-E299 | `track_a/redteam/`, `redteam3/` (sub-folders `err_const/`, `lb/`) | independent rebuilds and adversarial checks of other teams' claims | 24 (19 verified, 1 modelled, 2 refuted, 2 inconclusive) |
| Baseline builder | E300-E399 | `track_a/baselines/` | build competing methods (adders, phase gradient, Kim-Laakkonen) and compare | 7 (6 verified, 1 modelled) |
| Literature checker | E400-E499 | `track_a/lit/` | decide whether each claim is already in the literature | 14 (12 verified, 2 refuted) |
| Prover | E500-E599 | `track_a/proofs/` | prove or certify the error constants; look for better encodings and amplification | 5 (4 verified, 1 inconclusive) |
| Track B researcher | E600-E699 | `track_b/` | explicit lower-bound constants and techniques beyond counting | 13 (6 verified, 6 modelled, 1 inconclusive) |
| Fault-tolerance modeler | E700-E799 | `track_a/ftmodel/` | runtime, magic-state factories, space-time volume, many rotations | 7 (6 modelled, 1 verified) |
| Wide-gate builder | E800-E899 | `track_a/widegate/` | build and cost the paper's constant-depth wide-gate circuit | 5 (3 verified, 2 modelled) |
| Noise modeler | E900-E999 | `track_a/noise/` | explicit physical-noise model; do extra ancillas cost more error than the depth saves | 8 (6 modelled, 2 verified) |

Total: 105 entries (66 verified, 27 modelled, 6 refuted, 5 inconclusive, 1 conjectured).

Status vocabulary (also in `research_log/README.md`): **verified** = a script checks the claim itself; **modelled** = hand or analytic
count not checked against a built circuit; **conjectured** = argued, not checked; **refuted** = believed and found false (kept in the ledger);
**inconclusive** = attempted, no answer.

## 3. Team profiles

**Coordination (lead).** Wrote the first-pass resource model and early verifiers, set the ledger rules, merged each wave's results, and
maintained the reports. Produced the one-comparator encoding (E006), the first lower-bound counts (E008-E010), and the gridsynth baseline fit (E012).
Several first-pass claims were later corrected (see section 6).

**Circuit compiler.** Compiled the one-comparator circuit and the paper's three-comparator circuit to explicit gate lists, simulated them with
workspace included, and measured resources. Showed the first-pass model was exact for T-count but 1.5-3x pessimistic on depth (E100-E107).
The compiler's depth numbers later needed correction for measurement feed-forward (E203).

**Red team.** Rebuilt circuits without reading the producing team's code and attacked the claims. Outputs: corrected depth attribution
(E201), T-depth and feed-forward corrections (E202, E203), recomputed crossovers (E206), the true error constants 2 and 2 sqrt 2 (E220-E223),
corrected channel counts and packing conventions (E240-E244), and the independent confirmation of the four-type encoding (E250-E255).
Two sub-teams ("forks") handled error constants and lower-bound audits.

**Baseline builder.** Built and simulated the Gidney ripple adder, the Draper-Kutin-Rains-Svore adder, a phase-gradient rotation, and the
Kim-Laakkonen online step and catalyst preparation (E300-E305); produced the combined comparison (E306).

**Literature checker.** Searched arXiv and OpenAlex (web search was unavailable) for prior work on each claim. Found that the error formula
is the source paper's own (E401), that the one-comparator encoding is close to Hindlycke-Larsson (E450), and found no prior use of the
four-type encoding (E456). Search limits are documented in each entry.

**Prover.** Proved that the worst-case rounding constants are exactly 2 and 2 sqrt 2 and certified them by interval arithmetic for m <= 22 (E500, E501),
derived the four-type encoding (E502), and bounded what better amplification or normalization can gain (E503).

**Track B researcher.** Computed exact circuit counts and exact channel counts (E600, E601), exact worst-angle error floors by semidefinite
programming (E602), a lower bound that is not counting (E603), loophole probes (E604, E605), a measurement-aware model (E608), further counting reductions (E609),
and gap summaries (E611). Dead ends are recorded in E606.

**Fault-tolerance modeler.** Built a latency-annotated scheduler and magic-state factory model; computed wall-clock crossovers, space-time
volume, many-rotation amortization and sensitivities (E700-E706).

**Wide-gate builder.** Built the paper's constant-depth comparator and full circuit, verified them, and showed that after compilation they lose to the
binary circuit (E800-E804).

**Noise modeler.** Counted gate types and idle exposure, built physical and fault-tolerant noise models, ran fault injection, and analyzed the
critical-path scenario (E900-E907).

## 4. Verification structure

Rule applied throughout: a producing team's result is marked independently confirmed only if a different team rebuilt or re-derived it.

| finding | produced by | independently checked by | state |
|---|---|---|---|
| comparator and circuit correctness | compiler (E100, E101) | red team (E200) | confirmed |
| resource counts and depth attribution | compiler | red team (E201-E206) | confirmed after corrections |
| worst-case error constants (2, 2 sqrt 2) | prover (E500, E501) | red team (E220-E222) | confirmed; all-m case not proved |
| four-type encoding | prover (E502) | red team (E250-E255) | confirmed to m = 17 (exact), resources recounted; not proved for all m |
| channel counts 6, 15, 48 | red team (E240), correcting the first-pass counts | coordination reproduced 6 and 15 independently; 48 checked exhaustively and by sampling within the red team | confirmed (depth 3 by one team) |
| channel count 235 (depth 4) | Track B (E601) | none; agrees with depth <= 3 counts | single team |
| forced depth 5 at eps = 1e-10 | Track B (E600 counting, E603 sde bound) | the two methods agree; counting framework audited by red team (E242) | two independent arguments, one team |
| baseline circuits and comparison | baseline builder (E300-E306) | none | single team |
| wide-gate circuits and costs | wide-gate builder (E800-E804) | red team raised a baseline issue (E207), resolved by the builder | single team |
| fault-tolerance and noise models | modeler teams (E700-E706, E900-E907) | none | single team, modelled |
| novelty statements | literature checker (E400-E456) | none | search-limited |

Workflow per wave: producers deliver; the red team and literature checker attack and check; the coordinating role merges what survives
into `REPORT.md` and `CONSOLIDATION.md`. Corrections are new ledger entries that reference the entry they replace.

## 5. Categories

Findings are grouped into ten categories. Each lists scope, teams involved, key entries and the outcome.

| # | category | scope | primary teams | key entries | outcome |
|---|---|---|---|---|---|
| C1 | Circuit correctness | do the built circuits compute what is claimed, with clean workspace | compiler, wide-gate builder; checked by red team | E002, E100, E101, E200, E250, E254, E800, E801 | improved: all variants verified at gate level for small m |
| C2 | Precision and rounding constants | how many address bits are needed for a target error | prover, red team | E003-E005, E220-E223, E500, E501 | improved: constants 2 and 2 sqrt 2 proved/certified (about 3 bits saved at 1e-10) |
| C3 | Block-encoding improvements | cheaper encodings of the same rotation | coordination, prover; checked by red team, literature | E006, E502, E250-E255, E450-E456 | improved: one-comparator (1.7x fewer T, 2x fewer qubits); four-type (m = 19 vs 35) |
| C4 | Cost and depth accounting | what the circuits actually cost, and where depth comes from | compiler, red team | E001, E100-E108, E201-E204 | corrected: first-pass depth model off by 1.5-3x; feed-forward omitted |
| C5 | Baselines and crossovers | comparison with gridsynth, phase gradient, Kim-Laakkonen; where depth wins | baseline builder, red team, fault-tolerance modeler | E012, E205, E206, E300-E306, E701 | negative: no win on T-count or volume; depth wins only at extreme precision |
| C6 | Fault tolerance and noise | runtime, factories, volume, many rotations, physical error | fault-tolerance modeler, noise modeler | E700-E706, E900-E907 | negative with one open regime (rotations on the critical path of large circuits) |
| C7 | Wide gates and constant depth | paper's Open Question 3 | wide-gate builder | E011, E207, E800-E804 | negative: compiled wide-gate circuits lose to the binary circuit |
| C8 | Lower bound | explicit constants and techniques beyond counting | Track B researcher, red team, coordination | E008-E010, E240-E244, E600-E612 | improved: forced depth 5 at 1e-10; counting far from tight; measurement circuits uncovered |
| C9 | Literature and novelty | what is already known | literature checker | E400-E406, E450-E456 | several early "new" claims reclassified as known or as variants |
| C10 | Process and verification | errors found, retractions, process limits | red team, coordination | E004, E009, E240, E203, E208 | 11 claims corrected |

Track mapping: C1-C7 belong to Track A; C8 is Track B; C9 and C10 apply to both.

### Team-by-category matrix
P = primary producer, S = supporting, V = verifier or auditor.

| category | lead | compiler | red team | baseline | literature | prover | Track B | FT model | wide-gate | noise |
|---|---|---|---|---|---|---|---|---|---|---|
| C1 correctness | S | P | V | | | S | | | P | |
| C2 constants | S | | P/V | | | P | | | | |
| C3 encodings | P | S | V | | V | P | | | | |
| C4 accounting | P | P | V | | | | | | | |
| C5 baselines | S | S | P/V | P | | | | P | | |
| C6 FT and noise | | S | | | | | | P | | P |
| C7 wide gates | S | | V | | | | | | P | |
| C8 lower bound | P | | V | | V | | P | | | |
| C9 literature | | | | | P | | | | | |
| C10 process | P | | P | | | | | | | |

## 6. Corrections attributed to team and cause

| claim | originating team | caught by | cause |
|---|---|---|---|
| lattice rounding saves 1.5 bits | coordination | coordination | compared against a loose proof bound |
| exact error formula and one-comparator presented as new | coordination | literature checker | prior work missed in the first search |
| channel counts 10 and 316; "counting nearly tight" | coordination | red team | enumerator bugs (signed-zero keys, invalid layers) |
| error constants 1.95 and 2.8 | coordination | red team, prover | grid sampling underestimated the supremum |
| compiled total depths too low | compiler | red team | measurement feed-forward dependency omitted |
| four-type depth 266 | prover | red team | same omission |
| Toffoli T-depth 3; Gidney T-depth 60-66 | coordination | compiler, red team | gadget-specific depths misattributed |
| gap to lower bound 120x | coordination | red team, Track B | model mismatch; measurement circuits outside the bound |
| wide-gate comparison baseline | coordination | red team, wide-gate builder | inflated binary baseline |
| lower-bound packing | coordination | red team | missing operator-to-diamond norm factor 2 |

## 7. Process timeline

- **Wave 1:** compiler, red team (with two sub-teams), baseline builder, literature checker.
- **Wave 2:** prover, wide-gate builder, Track B researcher, fault-tolerance modeler.
- **Wave 3:** red team and literature checker focused on the four-type encoding. The first red-team instance was stopped after E250-E251; a second completed E252-E255.
- **Wave 4:** Track B and red-team continuation after an interruption; replacement instances read the saved ledger entries and continued.
- **Wave 5:** noise modeler.

Teams were instantiated more than once in some cases (red team, literature checker, Track B); the ledger block and directory stay with the team, not the instance.

## 8. Conventions

- Entries are append-only; a correction is a new entry that names the entry it supersedes.
- Each team writes code only in its own directory and may read everything.
- A `verified` status requires a command that reproduces the result from a clean shell; the command is recorded in the entry.
- Entry numbers are allocated in per-team blocks to avoid collisions between teams working in parallel.
- `research_log/INDEX.md` is maintained by the coordinating role; the full generated index is in `RUNBOOK.md` section 10.

## 9. Limits of this structure

- Several categories rest on a single team (C5 baselines, C6 models, C7 wide gates); independent rebuilds would strengthen them.
- Novelty statements depend on a literature search restricted to arXiv and OpenAlex.
- The lower bound (C8) does not cover circuits with mid-circuit measurement, which includes the shallowest upper-bound circuits.
- The ledger header field that records the producing team is named `author`, a schema detail retained so existing entries stay consistent.
