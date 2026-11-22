# Runbook: reproducing everything in this project

How this relates to the other documents:
- `REPORT.md` = what we found and how much to trust it (read this first).
- `research_log/entries/E###-*.md` = one file per finding: claim, method, caveats, and the **exact command** that produced it.
- **This file** = how to set up, run, and check everything; which questions each experiment answered; what worked, what failed, and traps to avoid.

Smoke test done when this was written (2026-11-21): 19 of the fast commands in section 4 were run from a clean shell and all exited 0
with the output described there. Everything else listed was *not* re-run for this runbook; commands come from the ledger entries, and their
script paths were checked to exist (175 references, 1 stale reference, see section 6). Runtimes marked "(entry)" are the timings reported in the ledger entries by the teams that produced them.

## 1. Setup

Machine used: macOS (Apple silicon), Python 3.15.2, `uv` for the venv. Everything lives in `project-repo/`. `project-repo` is a placeholder for the repository directory name chosen when the project is cloned; substitute the real name wherever it appears.

**What to copy to replicate elsewhere:** `track_a/`, `track_b/`, `selftest.py`, `REPORT.md`, `RUNBOOK.md`, `CONSOLIDATION.md`, `TEAMS.md` and `research_log/`; then rebuild `.venv` as below. The source PDFs are only needed for reading.

```bash
cd project-repo
uv venv .venv
uv pip install --python .venv/bin/python numpy scipy matplotlib mpmath sympy cvxpy clarabel scs numba pygridsynth
```
Versions used: numpy 2.5.5, scipy 1.18.1, matplotlib 3.11.2, mpmath 1.3.0, sympy 1.14.0, cvxpy 1.9.3, clarabel 0.11.1, scs 3.3.2, numba 0.68.1, pygridsynth 2.0.0.
`sympy` is needed by E220; `cvxpy`/`clarabel`/`scs` by the SDP scripts in `track_b/` (E602, E604); `pygridsynth` by `baseline_gridsynth.py`; `numba` by some of the sup searches.
Ghostscript (`gs`) was used to extract PDF text; a small Swift/PDFKit script was used for pages `gs` mishandled.

Source documents (place them in `project-repo/`): `depth_optimal_quantum_compilation.pdf` (arXiv:2609.34659, 78 pp),
`IQC_seminar_talk.pdf` (32 slides), `project_proposal.pdf`. Text extraction:
```bash
gs -q -dNOPAUSE -dBATCH -sDEVICE=txtwrite -sOutputFile=- IQC_seminar_talk.pdf | LC_ALL=C tr -s ' '
# paper pages 13-31 were extracted with PDFKit:
swift - <<'EOF'
import PDFKit
let d = PDFDocument(url: URL(fileURLWithPath: "depth_optimal_quantum_compilation.pdf"))!
for i in 12...30 { print("=== PAGE \(i+1) ===\n" + (d.page(at: i)?.string ?? "")) }
EOF
```

**Conventions that commonly cause errors**
- Every command in the ledger is written to be run **from the directory named in its `cd`** (e.g. `cd track_a/compile`), and many use a *relative* interpreter path
  such as `../../.venv/bin/python`. When running from another directory, use the absolute path `…/project-repo/.venv/bin/python` instead.
- Several scripts write caches or logs next to themselves (`metrics_cache.json`, `gs_words.json`, `*.log`, `*_out.txt`, `comparison.json`). Re-running can overwrite existing cache and log files; keep a copy of earlier outputs if they need to be compared.
- Scripts locate sibling folders relative to their own file (no machine-specific paths remain in any `.py`), so `track_a/` and `track_b/` can be moved together to another location.
- Seeds: most random scripts fix a seed (`default_rng(0/1/3)`), but this was not audited for every script, so sampled numbers can differ in the last digits.

## 2. Questions asked (and where each was answered)

Origin: the proposal's two tracks, then follow-up questions from the project owner. "E###" = ledger entry; "R§" = section of `REPORT.md`.

**Track A (upper-bound constants)**
- A1. What does the Vasconcelos construction actually cost (qubits, Toffolis, T, depth) at realistic eps? → E001, E100-E107, E200-E204, R§1-2.
- A2. Is the circuit correct as built, including workspace cleanliness? → E002, E100, E101, E200, E250, E254.
- A3. How many address bits m are really needed; is the paper's choice loose? → E003-E005, E220-E223, E500, E501.
- A4. Can the block encoding be cheaper (fewer comparators, better rounding rate)? → E006 (one comparator), E502 + E250-E255 (four-type Z[omega]).
- A5. Where is the paper's construction wasteful (padding, sequential comparators, tree recompute)? → E103, E201.
- A6. How does it compare with gridsynth, phase gradient, and Kim-Laakkonen? → E012, E205, E300-E306.
- A7. At what eps does a depth advantage appear (crossover)? → E007, E106, E206, E701.
- A8. Does constant depth with wide Toffoli/Fan-Out survive compilation (paper Open Question 3)? → E011, E207, E800-E804.
- A9. Fault-tolerant runtime, magic-state factories, space-time volume, many rotations? → E700-E706.
- A10. Do the extra ancillas cost more physical error than the depth saves? → E900-E907.
- A11. Can better amplification or normalization help? → E503.
- A12. (Idea) Can the three Rz of a general gate overlap? → E906 (at most 14-17% depth), future-work note in R§7.

**Track B (lower-bound constants)**
- B1. What depth does the Omega(log log 1/eps) argument force at concrete eps? → E008, E242, E243, E600, E603.
- B2. Is counting tight? → E009 (wrong) -> E240, E601.
- B3. A bound that is not counting? → E603 (sde/Z[sqrt2] lattice), E610 (joint lattice, no gain).
- B4. Loopholes in Thm 9 (randomness, catalysts, worst angle, measurement)? → E604, E605, E608.
- B5. Exact best error at small depth? → E010, E244, E602.

**Literature / novelty** → E400-E406, E450-E456.

## 3. How the work was organized

- Teams, mandates and outputs: see `TEAMS.md`.
- Ledger rules and id blocks: `research_log/README.md` (lead E001-E099, compiler E100s, red team E200s, baselines E300s, literature E400s, prover E500s, Track B E600s, ft-modeler E700s, wide-gate E800s, noise E900s). Entries are append-only; corrections are new entries with `supersedes:`.
- Waves: (1) compiler, red team, baselines, literature; (2) prover, wide-gate, Track B, ft-modeler; (3) red-team + literature checks of the four-type claim; (4) Track B and red-team continuation after an interruption (the stopped instances could not be resumed, fresh agents re-read the saved entries); (5) noise modeler.
- The coordinating role (lead) merged each wave's results into the reports; the other teams wrote only to their own directories.

## 4. Replication

### Tier 0: smoke test (about 1 minute, all verified to run)

Run all of it at once with `.venv/bin/python selftest.py` (18 checks, read-only; `--list` shows each command). The table below lists the same checks individually.

From `project-repo/` unless noted. `PY` = `project-repo/.venv/bin/python`.

| command (run in the directory shown) | time | what to expect |
|---|---|---|
| `track_a`: `$PY verify_comparator.py 8` | 1 s | every line `failures=0`; last line `m= 8 prune=True failures=0 toffoli_layers(as written)=12` |
| `track_a`: `$PY verify_block.py` | 10 s | all `violations=0`; paper-lattice worst block error about 1.4/2^m, tight about 1.0/2^m |
| `track_a`: `$PY explore_rounding.py` | 2 s | closed form equals dense simulation to 6 digits; sup E*2^m = 3.33 (Euclidean) vs 2.78 (exact-error rounding) vs proof 14.142 |
| `track_a`: `$PY single_comparator.py` | 3 s | dense == closed form; single-comparator sup about 1.9 vs paper lattice about 2.7 (these are the 1.95/2.8 later corrected to 2.0/2.83 in E220) |
| `track_a`: `$PY verify_single_comparator.py 5` | <1 s | `failures=0` for m=2..5 |
| `track_a`: `$PY toffoli_depth.py` | <1 s | Nielsen-Chuang Toffoli correct, depth 11, 7 T; AND gadget exact, depth 11, 4 T |
| `track_a`: `$PY resource_model.py`, `crossover.py`, `wide_gates.py` | 1 s each | run, but see section 7: these are the **first-pass model, superseded** |
| `track_b`: `$PY lower_bound.py` | <1 s | forced-depth table; diamond-error convention (eps_diamond) |
| `track_b`: `$PY exact_channels.py` | 2 s | `d=1: 6`, `d=2: 15` distinct channels (after the two bug fixes of E240) |
| `track_b`: `$PY count_dp.py` | 21 s | circuit-count DP and forced-depth table (E600) |
| `track_a/compile`: `$PY tests_gadgets.py` | <1 s | gadget unit tests at about 1e-16 |
| `track_a/redteam3`: `$PY gatesim.py 4` | 2 s | `m=4 qubits=18`, block error about 3e-16, simulation vs closed form about 3e-15, `workspace leak=0` |
| `track_a/proofs`: `$PY lemmas.py` | 1 s | covering-radius lemma values (e.g. `L3 even maximiser sqrt(3)/3, value 6.158`) |
| `track_a/baselines`: `$PY adders.py 9` | <1 s | ripple and DKRS adders verified, counts match published formulas |
| `track_a/widegate`: `$PY check_cmp.py 6` | <1 s | `total (m,k,M) combinations checked: 1194`, no failures |
| `track_a/ftmodel`: `$PY verify_ftmodel.py` | 1 s | `all points: time >= max(cp, token-rate bound)` |
| `track_a/noise`: `$PY gatelists.py` | 6 s | gate-type and idle-exposure table per circuit |

### Tier 1: the main results (minutes each; run the command in the ledger entry named)

| result | entry | command (from entry) | time |
|---|---|---|---|
| comparator exhaustively correct | E002 | `cd track_a && $PY verify_comparator.py 8` | 1 s |
| one- and three-comparator circuits compiled to Clifford+T and simulated | E100, E101 | `cd track_a/compile && $PY tests_gadgets.py && $PY check_one.py 4 8 3 && …` (full line in entry) | minutes |
| independent gate-level rebuild | E200 | `cd track_a/redteam && $PY test_gadgets.py && … sweep_sim.py …` | minutes |
| gridsynth baseline fit | E012 | `cd track_a && $PY baseline_gridsynth.py 12` | ~6 s |
| true error constants 2 and 2 sqrt 2 | E220, E500 | `cd track_a/redteam/err_const && $PY continuum.py`; `cd track_a/proofs && $PY lemmas.py && $PY lower_bound_witness.py` | seconds |
| four-type circuit correct | E250 | `cd track_a/redteam3 && $PY gatesim.py 4 && $PY dense_check.py && $PY adversarial_gate.py` | minutes |
| four-type resources at m=19 | E252 | `cd track_a/redteam3 && $PY res3_phase.py 19 && $PY res3_run.py && $PY cmp_base.py` | minutes |
| baselines table | E306 | `cd track_a/baselines && $PY compare.py` | minutes |
| wall-clock/volume models | E701, E702 | `cd track_a/ftmodel && $PY run_e701.py && $PY report_e701.py` (42 s, entry); `run_e702.py && report_e702.py` | ~1 min each |
| noise model | E901, E903 | `cd track_a/noise && $PY gatelists.py && $PY run_physical.py`; `$PY fttable.py && $PY run_ft.py` | minutes |
| lower-bound counts | E600, E601 | `cd track_b && $PY count_dp.py; $PY verify_r1.py HT 3`; `$PY enum_channels.py HT 4 14` | 12 s with 14 processes (entry) |
| sde lower bound | E603 | `cd track_b && $PY sde_bound.py` | ~3 min (entry) |

### Tier 2: heavy or long-running (not re-run for this runbook)

| entry | what | time (entry) |
|---|---|---|
| E221 | finite-m error sup, m up to 30 | ~15 min (`finite_m.py quick` ~80 s) |
| E222 | mpmath-exact search m=31..60 | ~2 min |
| E240 | depth-3 exhaustive count (`d3_HT.py`) | ~9 min |
| E241, E244 | channel table (3 min), diamond floor (`floor.py`, 2 min) | minutes |
| E206 | crossovers from built circuits (`crossover_built.py`, m up to ~1000) | ~10 min cold |
| E705 | sensitivity sweep (`run_e704.py`, backs E705 despite the name) | ~3 min |
| E251, E253 | exact four-type sup m=15..19 (`sup_parallel.py`), 50-digit checks | up to several CPU-hours |
| E501 | ball-arithmetic certification, m=3..22 | not timed |
| E602, E604 | SDP diamond floors and mixture floors | not timed; need cvxpy + clarabel/scs |
| E902 | fault injection (`faultinj.py`) | long; see section 6 about stray jobs |

## 5. What worked, what failed

Full detail: `REPORT.md` sections 3-5 and 10. Condensed, with the entry that carries the evidence:

**Worked**
- Circuits verified at gate level: comparator (E002), one- and three-comparator circuits (E100, E101, E200), four-type (E250, E254), wide-gate (E800, E801).
- Exact error formula is the paper's (eq. 72, E401); true worst-case rounding constants 2 and 2 sqrt 2 proved/certified (E500, E501, E220-E222).
- One-comparator encoding: 1.7x fewer T gates and 2x fewer qubits than the optimized paper circuit (E105, E200); four-type: error 4^-m, m=19 vs 35, 806 T, depth 431, 149 qubits (E252).
- Baselines built and verified (E300-E305); wall-clock/volume/noise models (E701-E706, E900-E907).
- Lower bound at concrete eps: forced depth 5 at 1e-10 by two independent arguments (E600, E603); exact channel counts 6, 15, 48, 235 (E240, E601); SDP floors (E602).

**Failed or negative**
- No construction beats gridsynth in T-count or space-time volume at any eps (E206, E702, E901, E903).
- Compiled wide-gate circuits are worse than the binary circuit (E802). Overlapping the three Rz saves at most 14-17% (E906).
- Kim-Laakkonen with the paper's Section-5 catalyst needs about 1/eps qubits (E305). Longer/other amplification gains <=0.1-1.5 bits (E503). Joint (cos, sin) bound gives no exponent gain (E610). Annealing and sampling for lower-bound structure found nothing (E606). Exact depth-5 enumeration infeasible (E600).
- Refuted or corrected claims (all kept in the ledger): E004 (1.5 bits), E009 -> E240 (channel counts), E010 scope -> E244, E011 -> E207, E103/E105/E106 depth numbers -> E203/E206 (missing feed-forward), constants 1.95/2.8 -> E220/E221, E502 depth 266 -> E252 (431), gap 120x -> E208 -> E611, novelty claims -> E400/E401/E450.

## 6. Known problems and traps

- **Numerical:** `np.round(...).tobytes()` keys distinguish -0.0 from +0.0 (caused the E009 bug; fixed with `+0.0` in `track_b/exact_channels.py`). The naive closed form E = sqrt(2 - 2 alpha cos) cancels catastrophically beyond m about 12; use the stable form `E^2 = (2r-1)^2 (2r+2) + 4 alpha(r) sin^2((arg z - t)/2)` (E251, E253).
- **Modelling:** depth numbers must include the measurement-to-CZ feed-forward dependency (E203); Toffoli T-depth is 4 for the Nielsen-Chuang circuit, 3 only with a different gadget (E108, E202); packing needs the factor 2 between operator-norm and diamond eps (E243; fixed in `track_b/lower_bound.py` callers).
- **Enumerator:** a "layer" must not put two gates on one wire (E240 bug 1; fixed).
- **Process:** the lower-bound proof applies only to measurement-free circuits; the shallowest upper-bound circuits use mid-circuit measurement (E208, E608).
- **Stray state:** at the time of writing, two unused fault-injection jobs (`faultinj.py one,four ...`) from the noise modeler may still be running and may write extra json files into `track_a/noise/`. Check `ps aux | grep faultinj`; the jobs can be killed if the extra files are not wanted. A parallel run also appended 6 word keys to `track_a/ftmodel/gs_words.json` (still valid json).
- **Literature:** the web-search tool was unavailable; all literature checking used the arXiv API and OpenAlex plus PDF downloads (copies in `/tmp` were not kept). "Not found" results are moderate evidence only (E450 shows a miss).
- **Inconsistent evidence reference:** E252's evidence line mentions `resources_zeta8.py`, which lives in `track_a/proofs/`, not `redteam3/`.

## 7. Superseded files (do not cite their numbers)

- `track_a/resource_model.py`, `track_a/crossover.py`, `track_a/figures/*`: first-pass hand model, written before the red team's corrections. Still run and still useful for the structure of the model; numbers superseded by `track_a/compile`, `track_a/redteam` (E201-E206), `track_a/ftmodel`, `track_a/widegate`, `track_a/noise`.
- `track_b/lower_bound.py` constants: valid as explicit-constant counting bound; the current best bounds are E600/E603. Its `n_tight(eps)` takes the **diamond** eps; operator-norm callers must pass 2*eps (E243).
- `track_a/redteam/crossover_built.py` and `track_a/redteam3/res3*.py` are the current sources for crossovers and four-type resources.

## 8. Directory map

```
project-repo/
  REPORT.md  RUNBOOK.md  CONSOLIDATION.md  TEAMS.md  (plus the source PDFs)
  .venv/  research_log/{README.md, INDEX.md, entries/, index_entries.py}
  track_a/            first-pass model + early verifiers (verify_*.py, single_comparator.py, explore_rounding.py, ...)
    compile/          circuit compiler: gate lists, simulator, scheduler (E100-E109)
    redteam/ redteam3/  independent rebuilds and checks (E200-E208, E220-E223 in err_const/, E240-E244 in lb/, E250-E255)
    baselines/        adders, phase gradient, Kim-Laakkonen (E300-E306)
    proofs/           error-constant proofs, four-type encoding (E500-E504)
    widegate/         Lemma 4 / Corollary 1 builds (E800-E804)
    ftmodel/ noise/   runtime/volume and physical-noise models (E700-E706, E900-E907)
    lit/              literature notes and query helpers
  track_b/            lower-bound code (E008-E010, E600-E612)
```

## 9. Adding to the ledger

Follow `research_log/README.md`: new file `E###-slug.md`, frontmatter with `status`, `evidence` (the exact command), `supersedes`. Never edit another entry; write a corrective one.
To regenerate the index below after adding entries: `.venv/bin/python research_log/index_entries.py` (rewrites the section between the markers).

## 10. Entry index (generated from `research_log/entries/`)

<!-- ENTRY-INDEX-START -->

### Lead (first-pass scripts, track_a/ and track_b/)

- **E001** [modelled, track A] resource model as written
  - run: `track_a/resource_model.py (python3 resource_model.py)`
- **E002** [verified, track A] comparator bit level correct
  - run: `cd track_a && ../.venv/bin/python verify_comparator.py 8`
- **E003** [verified, track A] block encoding error matches closed form
  - run: `cd track_a && ../.venv/bin/python explore_rounding.py`
- **E004** [refuted, track A] lattice rounding saves 1.5 bits
  - run: `cd track_a && ../.venv/bin/python verify_block.py`
- **E005** [verified, track A] error optimal rounding 2p8
  - run: `cd track_a && ../.venv/bin/python explore_rounding.py`
- **E006** [verified, track A] single comparator block encoding
  - run: `cd track_a && ../.venv/bin/python single_comparator.py && ../.venv/bin/python verify_single_comparator.py 5`
- **E007** [modelled, track A] crossover vs gridsynth
  - run: `cd track_a && ../.venv/bin/python crossover.py`
- **E008** [conjectured, track B] lower bound tight counting
  - run: `cd track_b && ../.venv/bin/python lower_bound.py`
- **E009** [verified, track B] exact channel counts d1 d2
  - run: `cd track_b && ../.venv/bin/python exact_channels.py`
- **E010** [verified, track B] depth le 2 cannot beat error 1
  - run: `cd track_b && ../.venv/bin/python exact_channels.py --approx`
- **E011** [modelled, track A] wide gates no compiled benefit
  - run: `cd track_a && ../.venv/bin/python wide_gates.py`
- **E012** [verified, track A] gridsynth baseline fit
  - run: `cd track_a && ../.venv/bin/python baseline_gridsynth.py 12`

### circuit-compiler (track_a/compile)

- **E100** [verified, track A] One-comparator Rz circuit compiled to explicit Clifford+T and simulated end to end (workspace included)
  - run: `cd track_a/compile && ../../.venv/bin/python tests_gadgets.py && ../../.venv/bin/python check_one.py 4 8 3 && ../../.venv/bin/python check_configs.py 4 8 3 && ../../.venv/bin/python check_big.py one 14 2   (outputs saved in out_one.txt, out_configs.txt, out_big.txt)`
- **E101** [verified, track A] The paper's original 3-comparator circuit (Thm 8) compiled and simulated end to end, three scheduling variants
  - run: `cd track_a/compile && ../../.venv/bin/python check_paper.py 4 7 3 && ../../.venv/bin/python check_configs.py 4 8 3 && ../../.venv/bin/python check_big.py paper 10 2   (out_paper.txt, out_configs.txt, out_big.txt)`
- **E102** [verified, track A] resource_model Toffoli/T-count is an exact worst-case count of the compiled circuit (44m-24 T for one_tree)
  - run: `cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 > res_table.txt && ../../.venv/bin/python worstcase_check.py && ../../.venv/bin/python summary.py   (results_resources.json, out_worstcase.txt, out_summary.txt)`
- **E103** [verified, track A] resource_model depths are 1.5-3x too pessimistic: merge pipelining, T-prep hoisting, and NC T-depth is 4 not 3
  - run: `cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 > res_table.txt && ../../.venv/bin/python summary.py > out_summary.txt   (results_resources.json)`
- **E104** [verified, track A] Fan-out of beta is mandatory (without copies the one-comparator depth is 2.6x), costs about 5% qubits vs the model
  - run: `cd track_a/compile && ../../.venv/bin/python resources.py 8 16 35 38 | grep -E "one_tree_(model|best|nofan)"   (variants one_tree_best vs one_tree_nofan; also results_resources.json)`
- **E105** [verified, track A] Like-for-like at equal m: one-comparator circuit uses 1.7x fewer T and 2x fewer qubits than the paper's 3-comparator circuit with the same optimisations, depth about equal
  - run: `cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 && ../../.venv/bin/python summary.py   (out_summary.txt, last block)`
- **E106** [modelled, track A] Crossover with gridsynth recomputed from compiled counts: depth crossover moves from ~1e-23 to ~1e-10..1e-17, T-depth from 1e-4 to below 1e-2; T-count and volume still never
  - run: `cd track_a/compile && ../../.venv/bin/python crossover_measured.py && ../../.venv/bin/python summary.py   (results_crossover.json, out_summary.txt)`
- **E107** [modelled, track A] Corrected constants for resource_model.py fitted to compiled circuits
  - run: `cd track_a/compile && ../../.venv/bin/python resources.py 4 5 6 7 8 9 10 12 14 16 20 24 28 32 35 36 38 40 > res_table.txt && ../../.venv/bin/python fit.py 9 > out_fit.txt && ../../.venv/bin/python summary.py > out_summary.txt   (fits.json)`
- **E108** [refuted, track A] resource_model std7 T-depth 3 per Toffoli is not attained by the Nielsen-Chuang circuit the model's depth constants refer to
  - run: `cd track_a/compile && ../../.venv/bin/python -c "from gates import *; print(schedule(NC), schedule(NC, lambda g: g[0] in ('t','tdg') and 1 or 0))"   (prints 11 4)`
- **E109** [inconclusive, track A] Circuit-compiler scope, what was not done, and pitfalls hit
  - run: `track_a/compile/ (all scripts), out_*.txt there`

### red-team-verifier (track_a/redteam, redteam3)

- **E200** [verified, track A] independently rebuilt gate-level circuits (paper, one-comparator) simulate to the closed-form error, incl. parallel-merge copy, Gidney-AND L rewrite, measurement uncompute
  - run: `cd track_a/redteam && ../../.venv/bin/python test_gadgets.py && for m in 2 3 4; do ../../.venv/bin/python sweep_sim.py $m 12; done && ../../.venv/bin/python sweep_sim.py 5 5 && ../../.venv/bin/python sweep_sim.py 6 2 && ../../.venv/bin/python seeds.py   (saved: sweep_out_final.txt)`
- **E201** [verified, track A] the "2 layers per merge level" and the 8x-from-obvious-optimizations story are wrong; pipelining plus keeping trees alive give nearly all of it, the CNOT copy of E_hi gains at most one layer per sweep
  - run: `cd track_a/redteam && ../../.venv/bin/python ablation.py 38 && ../../.venv/bin/python dbg2.py | head -10   (ASAP-scheduled explicit gate lists, m = 38)`
- **E202** [verified, track A] T-depth of the Gidney AND is 1 per layer (not 2) once the T|+> preparation floats; NC Toffoli has T-depth 4, an AMMR T-depth-3 Toffoli has total depth 11
  - run: `cd track_a/redteam && ../../.venv/bin/python test_gadgets.py && ../../.venv/bin/python dbg4.py && ../../.venv/bin/python metrics.py`
- **E203** [verified, track A] the compiled total depths in E103/E105/E106/E107 omit the measurement-to-CZ feed-forward dependency; with it the one-comparator depth is 457 not ~250-300, and the crossover moves back to about 1e-21 (supersedes: E103 (total-depth numbers only), E105 and E106 (total-depth rows and crossover), E107 (total-depth fits))
  - run: `cd track_a/redteam && ../../.venv/bin/python ffdep.py && ../../.venv/bin/python dbg5.py ; code reference: track_a/compile/gates.py qubits_of() returns (a, b) for ('czif', a, b, tag), so the classically controlled CZ never waits for its measurement`
- **E204** [verified, track A] explicit gate-list counts vs resource_model at eps = 1e-3, 1e-10, 1e-20, 1e-100: T-count and Toffoli count are upper bounds, qubits conservative for paper, Clifford constant 36 is fine (+-5-20% depth)
  - run: `cd track_a/redteam && ../../.venv/bin/python counts.py 3 10 20 100 > counts_out.txt   (counts_out.txt holds eps 3, 20, 100; eps 10 printed to the terminal, same code)`
- **E205** [verified, track A] gridsynth baseline: achieved error is 0.45-0.49 of the requested eps; word length counts global-phase W gates; Clifford-merged depth is about 2.0 T
  - run: `cd track_a/redteam && ../../.venv/bin/python gs_check.py`
- **E206** [modelled, track A] crossover vs gridsynth recomputed from explicit gate lists with sensitivity to every modelling choice (supersedes: E007 (numbers), partially E106)
  - run: `cd track_a/redteam && ../../.venv/bin/python crossover_built.py > crossover_built_out.txt   (builds circuits for m up to ~1000, cache metrics_cache.json; about 10 minutes cold)`
- **E207** [inconclusive, track A] E011's "binary tree T-depth 48 = compiled wide-gate T-depth 48" compares against an inflated baseline (7 measured); the no-benefit conclusion is not established
  - run: `cd track_a/redteam && ../../.venv/bin/python wide_check.py`
- **E208** [inconclusive, track A] red-team scorecard for REPORT.md claims, scope, and what was not done
  - run: `see E200-E207 (track_a/redteam/*.py) and the forks' E220-E223, E240-E244 (track_a/redteam/err_const, track_a/redteam/lb)`
- **E220** [verified, track A] exact continuum sup of E*2^m is 2 (single comparator) and 2*sqrt2 (even-sum lattice)
  - run: `cd track_a/redteam/err_const && ../../../.venv/bin/python continuum.py   (needs sympy: uv pip install sympy)`
- **E221** [refuted, track A] finite-m sup of E*2^m exceeds the claimed 1.95 and 2.8 for m >= 10 (single) and m >= 8 (even) (supersedes: partially E005, E006 (the constants 2.8 and 1.95; their closed forms and verification stand))
  - run: `cd track_a/redteam/err_const && ../../../.venv/bin/python finite_m.py > finite_m_full.log   (about 15 min; 'finite_m.py quick' ~80 s); log kept in finite_m_full.log`
- **E222** [verified, track A] mpmath-exact search m=31..60 and dense-simulation cross-check of the error closed form
  - run: `cd track_a/redteam/err_const && ../../../.venv/bin/python mp_search.py   (~2 min; log mp_search.log);  PYTHONDONTWRITEBYTECODE=1 ../../../.venv/bin/python dense_check.py`
- **E223** [verified, track A] address bits implied by the true suprema; model margins 2.05/2.85 survive, claimed 1.95/2.8 would under-provision
  - run: `cd track_a/redteam/err_const && ../../../.venv/bin/python bits.py   (reads finite_m_full.log from E221)`
- **E240** [refuted, track B] E009's exact channel counts (10, 316) are artifacts; true counts over {H,T,CNOT} are 6, 15, 48 (supersedes: E009 (numbers), and the E008/E009 conclusion "counting is within 1.4x of the truth in the exponent, so cannot be pushed >~1 layer")
  - run: `cd track_a/redteam/lb && ../../../.venv/bin/python chan.py 1 HT && ../../../.venv/bin/python chan.py 2 HT && ../../../.venv/bin/python recount_valid_HT.py && ../../../.venv/bin/python check_e009_layers.py && ../../../.venv/bin/python -u d3_HT.py HT (about 9 min)`
- **E241** [verified, track B] channel counts for gate sets with S, Sdg, Tdg, X, Y, Z, CZ; no violation of the counting bound
  - run: `cd track_a/redteam/lb && ../../../.venv/bin/python table.py (exhaustive d<=2, sampled d=3,4; about 3 min)`
- **E242** [verified, track B] audit of the bits_tight derivation: circuit-count inequality holds; scope limits (CZ, Toffoli, measurement)
  - run: `cd track_a/redteam/lb && ../../../.venv/bin/python count_circuits.py ; ../../../.venv/bin/python models.py`
- **E243** [verified, track B] packing/diamond conventions: factor 2 between operator-norm eps and diamond eps; forced depths recomputed (supersedes: partially E008 (constants))
  - run: `cd track_a/redteam/lb && ../../../.venv/bin/python packing.py ; ../../../.venv/bin/python models.py`
- **E244** [verified, track B] E010 (depth <= 2 cannot beat Choi error 1.0) survives for {H,T,CNOT} but is false for Clifford+T with S/Tdg/X/Y/Z/CZ (supersedes: none (qualifies E010))
  - run: `cd track_a/redteam/lb && ../../../.venv/bin/python floor.py (about 2 min)`
- **E250** [verified, track A] E502 four-type circuit survives an independent gate-level simulation (all registers incl. comparator workspace) and a dense operator-norm check
  - run: `cd track_a/redteam3 && ../../.venv/bin/python gatesim.py 4 && ../../.venv/bin/python dense_check.py && ../../.venv/bin/python adversarial_gate.py`
- **E251** [verified, track A] Exhaustive (all weight vectors) exact sup over theta of the optimal four-type error: E*4^m = 2.4 .. 8.9 for m = 3..17, bounded, 4^-m scaling confirmed (supersedes: none (independently reproduces and extends E502 (c), numbers agree))
  - run: `cd track_a/redteam3 && ../../.venv/bin/python sym_check.py && ../../.venv/bin/python sup_exhaustive2.py 3 14 16 && ../../.venv/bin/python sup_parallel.py 16 1e-4 11.0 12 && ../../.venv/bin/python sup_parallel.py 17 5e-5 11.0 12   (logs sup_exhaustive_3_13.log, sup_exhaustive_14.log, sup_parallel_m16.log, sup_parallel_m17.log)`
- **E252** [verified, track A] Independent resource recount of the four-type circuit at m=19 (with measurement feed-forward dependency): T 806, T-depth 36, depth 431 at 149 qubits; 1.8x fewer T than the single comparator, depth only 6% lower (supersedes: none (confirms E502 (iii) T-count and qubits, corrects its depth by the E203 factor; extends the predecessor's resources.py / resources_out.txt))
  - run: `cd track_a/redteam3 && ../../.venv/bin/python res3_phase.py 19 && ../../.venv/bin/python res3_run.py && ../../.venv/bin/python cmp_base.py   (outputs pasted below; prover numbers: prover_resources_19_35.txt from cd track_a/proofs && ../../.venv/bin/python resources_zeta8.py 19 35)`
- **E253** [verified, track A] mpmath (50 digits) check of the optimal four-type error for m=12..19: double search picks the true optimum, tabulated worst cases reproduce, sup E*4^m >= 8.68 at m=19; the naive closed form fails in double beyond m~12 (supersedes: none (completes the caveat of E251: relative error of double vs mpmath, m=18,19))
  - run: `cd track_a/redteam3 && ../../.venv/bin/python mp_check2.py 12 19 40 (mp_check2_out.txt) && ../../.venv/bin/python m19_probe.py (m19_probe_out.txt)`
- **E254** [verified, track A] Lemma-3 tree comparator with beta-dependent threshold bits and measurement-based AND uncompute simulated at gate level (m=2,3,4): equals the ideal OAA block, workspace clean, all outcomes (supersedes: none (closes the caveat of E250: ripple chain instead of the compiled tree, no measurement-based uncompute))
  - run: `cd track_a/redteam3 && ../../.venv/bin/python verify_res3.py 3 4 && ../../.venv/bin/python verify_res3_m4.py (verify_res3_out.txt: m=2..4 first run, verify_res3_pools_out.txt: m=2,3 with 4 pools, verify_res3_m4_out.txt)`
- **E255** [verified, track A] Break attempts (special angles, M_j = 0 or Q, equal thresholds, m up to 22): nothing breaks; optimal vectors avoid the box boundary for m >= 10, worst-case T-count needs no extra leaf
  - run: `cd track_a/redteam3 && ../../.venv/bin/python special_thetas.py   (special_thetas_out.txt); gate-level part: verify_res3.py (E254)`

### baseline-builder (track_a/baselines)

- **E300** [verified, track A] Gidney temporary-AND ripple-carry adder built as a gate list and verified (T = 4(n-1))
  - run: `cd track_a/baselines && ../../.venv/bin/python adders.py 9   (ripple section); gates.py has the simulators/scheduler`
- **E301** [verified, track A] Draper-Kutin-Rains-Svore in-place carry-lookahead adder built; Toffoli/ancilla counts equal the paper's formulas
  - run: `cd track_a/baselines && ../../.venv/bin/python adders.py 9`
- **E302** [verified, track A] Phase-gradient Rz synthesis baseline (ripple and log-depth adder), built and checked
  - run: `cd track_a/baselines && ../../.venv/bin/python phase_gradient.py 6`
- **E303** [verified, track A] Errors in a gradient/eigenstate catalyst enter the data channel at second order; padding error is 2^-b not 2^(-b/2)
  - run: `cd track_a/baselines && ../../.venv/bin/python phase_gradient.py 3 | grep budget ; ../../.venv/bin/python kl.py | grep -A8 "padded-component"`
- **E304** [verified, track A] Kim-Laakkonen online step (controlled C^d on the catalyst) built: 4b T, T-depth 2, verified incl. measurement fix-ups
  - run: `cd track_a/baselines && ../../.venv/bin/python kl.py | sed -n '1,/(c)/p'`
- **E305** [verified, track A] Section-5 catalyst preparation built: T 8(2^b-2), 2^(b+1) qubits -- exponential in log(1/eps); Theorem-11 constants worse
  - run: `cd track_a/baselines && ../../.venv/bin/python kl.py | sed -n '/(c)/,$p' ; ../../.venv/bin/python kl_model.py`
- **E306** [modelled, track A] Combined baseline table: gridsynth vs Vasconcelos vs phase gradient (ripple, DKRS) vs Kim-Laakkonen
  - run: `cd track_a/baselines && ../../.venv/bin/python compare.py  (writes comparison.json, comparison_table.txt via redirect, figures/baselines_compare.png)`

### literature-checker (track_a/lit)

- **E400** [verified, track A] literature check (a) sign-kickback single-comparator LCU block encoding of Rz
  - run: `track_a/lit/NOTES.md; search helpers track_a/lit/{ax.sh,oa.sh,ab2.sh}; queries below. "verified" here means literature-search-negative (not a script check of mathematics); the mathematics is E006.`
- **E401** [refuted, track A] literature check (b1) exact one-step OAA error formula for a diagonal block is already known
  - run: `track_a/lit/NOTES.md; text of arXiv:2609.34659 lines for Lemma 5 / eq. (61), (69), (72); arXiv:1501.01715 Lemma 6 eq. (20); arXiv:1806.01838 Thm 28`
- **E402** [verified, track A] literature check (b2) error-optimal rounding of the dyadic block against the exact OAA error
  - run: `track_a/lit/NOTES.md; helpers track_a/lit/{ax.sh,oa.sh}. "verified" = literature-search-negative only. Numerical content is E004/E005.`
- **E403** [verified, track B] literature check (c) explicit-constant Omega(log log 1/eps) depth lower bound by light-cone and packing
  - run: `track_a/lit/NOTES.md; helpers track_a/lit/{ax.sh,oa.sh}; text of arXiv:2609.34659 Sec. 4 (Thm 9). "verified" = literature-search-negative only.`
- **E404** [verified, track A] literature check (d) published resource counts and constants for Vasconcelos / KSV / Kim / Kim-Laakkonen
  - run: `track_a/lit/NOTES.md; text of arXiv:2609.34659, 2506.15147v3, 2512.24982v1 (downloaded from arxiv.org/pdf and read with gs txtwrite). Derived numbers in the last table are my arithmetic, marked "derived".`
- **E405** [verified, track A] literature check (e) prior work on rotation synthesis depth vs T-count tradeoffs
  - run: `track_a/lit/NOTES.md; helpers track_a/lit/{ax.sh,oa.sh,ab2.sh}. Full text read: 2506.15147, 2512.24982 (Table 2, Sec. 5.1), 1709.06648 (rotation/AND), 2610.41142 Sec. 6, 1904.01124 Sec. 5; abstracts only for the rest (see NOTES.md).`
- **E406** [verified, track tangent] literature check summary, corrections to REPORT.md wording, and limits of the search
  - run: `E400-E405; track_a/lit/NOTES.md`
- **E450** [refuted, track A] lit: Hindlycke-Larsson (arXiv:2404.05618) already give a comparator + S-kickback Rz on n address qubits with error 2^(-n+1) (two-type, repeat-until-success); this was MISSED in E400 (supersedes: partly E400 (item (a) "not found in the literature"))
  - run: `full text read: curl -sL https://arxiv.org/pdf/2404.05618 -> gs txtwrite (copy in /tmp/lit3/2404.05618.txt, not kept); queries in track_a/lit/NOTES_E502.md; helpers track_a/lit/{ax.sh,oa.sh,ab2.sh}. "refuted" = a novelty claim of ours (E400, item (a)) is partly anticipated; it is not a script check.`
- **E451** [verified, track A] lit: Naito-Suzuki-Tokunaga (IEEE QCE 2025) LCU synthesis of Rz as positive-integer combination of I and iZ (abstract only; exact for rational tan(theta/2)); no higher-rank types found
  - run: `OpenAlex W4416875304 (doi 10.1109/qce65121.2025.10432), abstract only; not on arXiv (arXiv API queries by title/authors/abstract terms returned nothing, 4 attempts); queries in track_a/lit/NOTES_E502.md. "verified" = literature-search result (abstract-level), not a math check.`
- **E452** [verified, track A] lit: Vasconcelos Lemma 2 is the rank-2 four-sign dyadic approximation with error 2*sqrt2/2^m; no higher-rank or Z[omega] variant in that paper
  - run: `full text of arXiv:2609.34659 read around Sec. 1.2.1, Sec. 3.1 (Lemma 2, eq. 20-30), grep for omega, cyclotomic, "4^", Z[, dyadic, combination; copy /tmp/lit3/2609.34659.c.txt (not kept). "verified" = literature check.`
- **E453** [verified, track A] lit: phase-kickback / catalyst / phase-gradient constructions (KSV, Kim, Kim-Laakkonen, Gidney, Xu-Wang, Wu et al.) all get 1 bit of phase precision per register qubit; none uses LCU weights from Z[omega]
  - run: `full text greps of arXiv:2506.15147, 2512.24982 (copies in /tmp/lit3, not kept); abstracts of 2606.27358, 2609.36574; E404/E405 for Gidney. KSV book not reachable. "verified" = literature check.`
- **E454** [verified, track A] lit: mixed-unitary / randomized / fallback synthesis (Hastings, Campbell, BRS fallback, Kliuchnikov-Lauter-Minko, Yoshioka et al., Koczor, Bothe et al.) mixes incoherently; none builds a coherent LCU block encoding or uses omega-weighted address superposition
  - run: `abstracts via track_a/lit/ab2.sh of 1612.01011, 1612.02689, 1606.01906, 1409.3552 (via search), 2203.10064, 2405.15565, 2605.31544, 2402.15550 (title/search only); full-text grep of 2405.15565 and 2605.31544 for "LCU|linear combination|block encod|amplitude amplif" -> no hits (2405.15565 hits are unrelated 'calculation'). queries in track_a/lit/NOTES_E502.md.`
- **E455** [verified, track A] lit: the rank-4 density of Z[omega] in C is the lattice fact behind KMM / Ross-Selinger / Forest et al. and RUS synthesis, but they use it for unitary entries, not for LCU weights; combined E502 idea not found
  - run: `Ross-Selinger arXiv:1403.2975 full text (copy /tmp/lit3/rs.txt, not kept) lines on "Z[omega] dense in C", grid problems; abstracts: KMM 1206.5236, Forest-Gosset-Kliuchnikov-McKinnon 1501.04944, Kliuchnikov-Brachter-da Silva 2604.20033 (text grep for lattice/ancilla), Welch-Bocharov-Svore 1412.5608, BRS 1404.5320, Paetznick-Svore 1311.1074. queries in NOTES_E502.md.`
- **E456** [verified, track A] lit summary for E502 (four-type Z[omega] comparator LCU, 4^-m): not found in the literature; closest prior art is rank-2; corrections to E400; search limits (supersedes: none (amends E400/E406 on item (a)))
  - run: `E450-E455; track_a/lit/NOTES_E502.md (query log). "verified" = literature-search-negative for the E502 combination, positive (already known) for the rank-2 parts.`

### prover (track_a/proofs)

- **E500** [verified, track A] Proof that the true suprema are 2 (single comparator) and 2*sqrt2 (even-sum lattice); exact polynomial identity for E^2; explicit all-m upper bounds (supersedes: none (builds on E220-E223; confirms them and replaces their numerical covering-radius step by a proof))
  - run: `cd track_a/proofs && ../../.venv/bin/python lemmas.py && ../../.venv/bin/python lower_bound_witness.py   (proof steps are in this entry; scripts check the algebra, the covering lemma numerically and the lower-bound witnesses)`
- **E501** [verified, track A] Ball-arithmetic certification of sup_theta E*2^m over ALL theta: exact values m=3..14, sup <= 2 resp. 2 sqrt2 for m=3..22 (both lattices) (supersedes: none (rigorous version of E221/E222 for m <= 22))
  - run: `cd track_a/proofs && ../../.venv/bin/python certify_cover.py bisect single 3 14 && ../../.venv/bin/python certify_cover.py bisect even 3 14 && ../../.venv/bin/python certify_cover.py single 15 22 && ../../.venv/bin/python certify_cover.py even 15 22   (logs cover_*.log; needs python-flint; about 10 min total, m=22 dominates)`
- **E502** [verified, track A] Four-type single-comparator encoding (branch types Rz(j pi/2), j=0..3, rank-4 lattice Z[omega]): error ~ 2^(-2m) instead of 2^(-m); m = 19 instead of 35 at eps = 1e-10 (supersedes: none (extends E006 / E400 single-comparator variant; answers prover target (3)))
  - run: `cd track_a/proofs && ../../.venv/bin/python verify_zeta8_dense.py 6 && ../../.venv/bin/python check_zeta8.py 3 10 4 > check_zeta8_out.txt && ../../.venv/bin/python brute_zeta8.py && ../../.venv/bin/python run_zeta8_sup.py 5 12 1 && ../../.venv/bin/python zeta8_random.py && ../../.venv/bin/python zeta8_upper_bound.py && ../../.venv/bin/python resources_zeta8.py 19 35 && ../../.venv/bin/python crossover_zeta8.py`
- **E503** [verified, track A] What a better amplification / normalization can and cannot buy: Grover-type T_n gain at most 0.10 bit, flat polynomials at most 1 bit (single) / 1.5 bits (even), universal floor c >= 1; free Clifford (S) shift of the target angle saves 0.2 bit, with a T gate 0.27 bit
  - run: `cd track_a/proofs && ../../.venv/bin/python shift_continuum.py && ../../.venv/bin/python grover_amplification_table.py && ../../.venv/bin/python certify_shift.py single 8 14 2 && ../../.venv/bin/python certify_shift.py single 8 14 4 && ../../.venv/bin/python certify_shift.py even 8 14 2 && ../../.venv/bin/python shift_check_sampled.py   (m=15..19: certify_shift.py single 15 19 {2,4}, logs shift_*.log)`
- **E504** [inconclusive, track A] Prover summary: what is proven, what is only numerical, dead ends, bugs found in my own code, and what is not done
  - run: `none (index entry; see E500-E503 for scripts in track_a/proofs/)`

### track-b-researcher (track_b)

- **E600** [verified, track B] exact canonical-circuit counts (DP) plus the |0>-input reduction R1 raise the forced depth at 1e-10 from 4 to 5 (supersedes: improves E008/E243 constants (does not contradict them); uses E242's circuit model)
  - run: `cd track_b && ../.venv/bin/python count_dp.py ; ../.venv/bin/python count_dp.py r1upper ; ../.venv/bin/python verify_r1.py HT 3 (also HT 1, HT 2, HSTdg 2, full 2)`
- **E601** [verified, track B] exhaustive distinct-channel counts at depth 4 over {H,T,CX} (235) and {H,S,Sdg,T,Tdg,CX} (793), depth 3 for the 8+2 gate set (189) (supersedes: extends E240/E241 (their d=3,4 numbers for the larger sets were sampled lower estimates))
  - run: `cd track_b && ../.venv/bin/python enum_channels.py HT 4 14 ; ../.venv/bin/python enum_channels.py HSTdg 4 14 ; ../.venv/bin/python enum_channels.py full 3 14 ; (d<=3: enum_channels.py SET d) ; about 12 s, 54 s, 1 s with 14 processes`
- **E602** [verified, track B] exact best worst-angle diamond error at depth <= 4 (SDP certificate): stuck at the T-grid floor 2 sin(pi/16) = 0.390 for depths 2-4 with S/T gates, 1.0 / 0.732 without S (supersedes: none (supplements E010, E244 with exact sets and true diamond norms))
  - run: `cd track_b && ../.venv/bin/python diamond_floor.py SET D 360 (SET,D in HT 1..4, HSTdg 1..3, full 1..3; HSTdg 4 with grid 720) ; ../.venv/bin/python free_bfs.py 20 ; ../.venv/bin/python anc_bfs.py 2 5 ; logs in track_b/out/`
- **E603** [verified, track B] a lower bound that is not circuit counting: denominator-exponent (sde) bound, d >= 5 at 1e-10, 9 at 1e-100, and an arity-vs-depth trade-off
  - run: `cd track_b && ../.venv/bin/python sde_bound.py (about 3 min; checks F1,F3 on all canonical circuits for HT d<=3 and the full gate set d<=3, prints the forced-depth table) ; ../.venv/bin/python sde_checks.py`
- **E604** [verified, track B] Thm 9 loophole probe: classical randomness (mixtures of depth-d circuits) breaks the finite-set packing; the replacement bound costs about one layer (supersedes: none (qualifies E008/E243 scope; relates to E242 point 3))
  - run: `cd track_b && ../.venv/bin/python mixture_floor.py checks ; ../.venv/bin/python mixture_floor.py SET D 180 (SET,D as in E602; HSTdg 4 needed the SCS fallback) ; ../.venv/bin/python forced_mixture.py`
- **E605** [modelled, track B] probing Thm 9's assumptions: catalysts, 'worst angle', clean ancillas, arity, measurement; counting is not the whole story but nothing here beats loglog
  - run: `cd track_b && ../.venv/bin/python catalyst_count.py ; ../.venv/bin/python fraction_angles.py ; (E603, E604 scripts for arity and mixing)`
- **E606** [inconclusive, track B] searches and dead ends: annealing fails to find anything, random sampling badly undercounts channels, 2-wire BFS finds no gain through depth 5 (depth 6 unfinished) (supersedes: none (E602 refers to the annealing as 'E604'; the id is E606))
  - run: `cd track_b && ../.venv/bin/python anneal.py THETA/pi D W ITERS SEED SECONDS ; ../.venv/bin/python anc_bfs.py 2 5 ; ../.venv/bin/python sample_deep.py HT 4 16 4000000 3 ; ../.venv/bin/python sample_deep.py HT 5 18 4000000 4 ; logs in track_b/out/`
- **E607** [modelled, track B] track B summary (E600-E606): what changed in the lower-bound story, what is still open
  - run: `see E600-E606 (all code in track_b/, logs in track_b/out/)`
- **E608** [modelled, track B] measurement + classical feed-forward: the cone/sde bound survives if every operation has bounded FAN-IN (classical inputs count); fan-out is irrelevant; it fails for free unbounded-fan-in classical processing (supersedes: none (resolves the open part of E242 point 3 and E605 item 5 for the bounded-fan-in model; the unbounded model stays open))
  - run: `cd track_b && ../.venv/bin/python feedforward_model.py   (forced-depth table by arity r; exact simulation of a constant-depth teleportation chain)`
- **E609** [verified, track B] more redundancy rules (HH, CXCX, H-then-CX-target, ASAP layering) cut the d=4 circuit count 9.3x and push forced depth up at 1e-3 and 1e-6, but not at 1e-10; exhaustive depth 5 not done (supersedes: refines E600 (R1-only counts); E601 channel counts unchanged)
  - run: `cd track_b && ../.venv/bin/python count_dp2.py 1 5 ; ../.venv/bin/python verify_dp2.py HT 3 ; for d in 1 2 3; do ../.venv/bin/python verify_dp3.py HT $d chk; done ; ../.venv/bin/python count4_rules.py chan (6 s, 12 procs; log track_b/out/count4_rules.log) ; ../.venv/bin/python forced_new.py`
- **E610** [modelled, track B] joint (cos, sin) lattice bound does not double the sde exponent: D >= about 2.3-2.6 / 4^(h+1) vs 1 / (1.41 4^(h+1)) for one entry; exact circle points are only the 8 T-grid points (supersedes: none (answers E603 caveat iv: the factor 2 in the exponent is NOT obtained))
  - run: `cd track_b && ../.venv/bin/python joint_lattice.py 6 ; ../.venv/bin/python joint_exact_circle.py ; ../.venv/bin/python joint_forced.py`
- **E611** [modelled, track B] gap between the best forced depth and the constructed circuits at eps = 1e-10: 50-70x in elementary layers, about 15x in Toffoli layers, about 30-40x in the wide-gate/native-arity model (supersedes: updates the gap statements of E208/E607 (150-160x unitary, ~90x measurement-based))
  - run: `arithmetic on E600, E603, E608 (feedforward_model.py table), E502, E105/E208, E801, E803; no new simulation`
- **E612** [modelled, track B] track B wave-3 summary (E608-E611): feed-forward model, extra reductions, joint lattice, gaps; what is still open
  - run: `see E608-E611 (code track_b/feedforward_model.py, count_dp2.py, verify_dp2.py, verify_dp3.py, count4_rules.py, forced_new.py, joint_lattice.py, joint_exact_circle.py, joint_forced.py; logs track_b/out/count4_rules.log)`

### ft-modeler (track_a/ftmodel)

- **E700** [verified, track A] fault-tolerant runtime model (latency-annotated DAG scheduler with finite magic-state supply): definition, every assumption, and the checks it passes
  - run: `cd track_a/ftmodel && ../../.venv/bin/python verify_ftmodel.py   (output saved in verify_out.txt; about 1 minute)`
- **E701** [modelled, track A] wall-clock crossover with gridsynth (unlimited magic states and qubits) ranges from 1e-6 to 1e-27 depending on the Clifford cost model; measurement latency matters less than Clifford cost (supersedes: refines E206 (total-depth crossover) for concrete hardware latencies)
  - run: `cd track_a/ftmodel && ../../.venv/bin/python run_e701.py && ../../.venv/bin/python report_e701.py   (e701_cp.json, e701_report.txt; 42 s; figure figures/e701_wallclock_ratio.png)`
- **E702** [modelled, track A] one rotation: with factories and qubits counted, no construction beats gridsynth in volume (30-135x worse for Vasconcelos, 8-64x for phase gradient); wall-clock wins cost 14-300x more qubits
  - run: `cd track_a/ftmodel && ../../.venv/bin/python run_e702.py && ../../.venv/bin/python report_e702.py   (e702.json, e702_report.txt; figure figures/e702_pareto.png)`
- **E703** [modelled, track A] n = 1..1e4 rotations with different angles: sharing a phase-gradient register (carry-save tree) or a catalyst gives no volume or wall-clock win over n independent gridsynth rotations
  - run: `cd track_a/ftmodel && P_BUDGET=1e9 OUT=e703_L1.json EPSL=1e-10 ../../.venv/bin/python run_e703.py && ../../.venv/bin/python run_e703.py && ../../.venv/bin/python report_e703.py && ../../.venv/bin/python check_extrap.py   (e703_L1.json single-level factory policy; e703.json with the T-state error budget policy for eps 1e-6/1e-10/1e-20; about 2 + 4 min; figure figures/e703_volume_vs_n.png)`
- **E704** [modelled, track A] a layer of n identical rotations Rz(theta): popcount + log2 n gridsynth rotations cuts T-count 20-25x and beats n gridsynth rotations in volume by 1.5-3x when Cliffords are cheap; it loses when they are not
  - run: `cd track_a/ftmodel && ../../.venv/bin/python -c "import circuits as C; [C.verify_popcount(n,40) for n in (1,2,3,5,8,13,31,64,100)]" && P_BUDGET=1e9 OUT=e703_L1.json EPSL=1e-10 ../../.venv/bin/python run_e703.py   (popcount, popcount_union rows of e703_L1.json / e703.json; figure figures/e703_volume_vs_n.png)`
- **E705** [modelled, track A] sensitivity of the E701/E702 conclusions to Clifford cost, reaction time, factory cost, physical error rate, gridsynth baseline and T-error budget
  - run: `cd track_a/ftmodel && ../../.venv/bin/python run_e704.py > e704_out.txt   (needs e702.json from run_e702.py; about 3 minutes; the script is named run_e704.py because it was written before entry numbers were assigned)`
- **E706** [modelled, track A] ft-modeler summary: where depth matters, where volume matters, what was not done
  - run: `see E700-E705 (track_a/ftmodel/*; verify_ftmodel.py for the machinery checks)`

### wide-gate-builder (track_a/widegate)

- **E800** [verified, track A] Lemma 4 constant-depth wide-gate comparator built as an explicit gate list (mcx + Fan-Out) and exhaustively verified (supersedes: none (addresses the open item of E207))
  - run: `cd track_a/widegate && ../../.venv/bin/python check_cmp.py 9 > out_cmp.txt   (builder: track_a/widegate/wg.py build_cmp; simulator: wg_sim.py classical_all_inputs)`
- **E801** [verified, track A] Full Corollary 1 wide-gate circuit (paper and one-comparator variants) built, simulated against the closed-form error, and its wide-gate-model depth is constant in m
  - run: `cd track_a/widegate && ../../.venv/bin/python check_full.py 8 2 > out_full_m8.txt ; ../../.venv/bin/python check_full.py 10 1 > out_full_m10.txt ; ../../.venv/bin/python abstract_depth.py 16 35 68 168 335 700 > out_abstract_depth.txt`
- **E802** [verified, track A] Compiled to Clifford+T, the Lemma 4 / Corollary 1 wide-gate circuit is worse than the built binary circuit in T-count, T-depth, total depth and qubits at every k tested (m = 35..335); the gap grows with m (supersedes: E011 (conclusion made quantitative), closes the open item of E207)
  - run: `cd track_a/widegate && for m in 35 68 168; do ../../.venv/bin/python costs.py $m > out_costs_$m.txt; done; ../../.venv/bin/python costs.py 335 --nok1 --single > out_costs_335.txt; ../../.venv/bin/python baseline.py 35 > out_baseline_35.txt; ../../.venv/bin/python baseline.py 68 168 335 > out_baseline_68_168_335.txt; ../../.venv/bin/python summarize.py ; correctness of the compiled circuits: ../../.venv/bin/python check_compiled.py`
- **E803** [modelled, track A] Depth as a function of native gate arity: with native multi-controlled gates AND native Fan-Out of the same arity a, depth is about 46 + 18 ceil(log_a m) layers (one-comparator circuit); native Toffoli alone, without native Fan-Out, gains almost nothing
  - run: `cd track_a/widegate && for m in 35 100 335; do for v in one paper; do ../../.venv/bin/python native.py $m $v > out_native_${m}_$v.txt; done; done   (correctness of the lowering: ../../.venv/bin/python check_native.py)`
- **E804** [modelled, track A] Summary of the wide-gate study: constant depth is real in the wide-gate model, disappears when compiled to Clifford+T, and survives only with native Fan-Out plus native multi-controlled gates (supersedes: E011 (conclusion kept, numbers replaced), resolves E207)
  - run: `see E800-E803 (track_a/widegate/*.py, outputs out_*.txt, *.json)`

### noise-modeler (track_a/noise)

- **E900** [verified, track A] Per-circuit gate-type counts and idle (qubit-layer) exposure for every method, eps = 1e-2 .. 1e-60, from the built gate lists
  - run: `cd track_a/noise && ../../.venv/bin/python gatelists.py   (writes gatelists.json; prints eps 1e-6, 1e-10, 1e-30 rows); also ../../.venv/bin/python run_physical.py (out_physical.txt section 1)`
- **E901** [modelled, track A] Physical (non-fault-tolerant) noise model, one rotation: gridsynth has the lowest total error at every physical error rate, by 12-620x over Vasconcelos-type circuits (pessimistic) and 6-65x (measured fault damage); flips only for phase gradient / KL under a stack of favourable assumptions
  - run: `cd track_a/noise && ../../.venv/bin/python gatelists.py && ../../.venv/bin/python run_physical.py   (out_physical.txt sections 1-3b; figures/fig1_best_error_vs_p.png)`
- **E902** [verified, track A] Single-fault injection into the compiled gate-level Vasconcelos circuits (m = 2..6): 75-85% of faults change the output, but the mean damage per fault is only 0.08-0.25 (a lone data-qubit Pauli: 0.785); extrapolation to m = 19-35 is an assumption
  - run: `cd track_a/noise && ../../.venv/bin/python faultinj.py one,four 2,3,4 120 2 && ../../.venv/bin/python faultinj.py one,four 5 60 6 && ../../.venv/bin/python faultinj.py one,four 6 50 6 && MSTAR=5 ../../.venv/bin/python analyse_fi.py faultinj_one_four_m2-3-4.json faultinj_one_four_m5.json faultinj_one_four_m6.json   (out_faultinj.txt, kappa.json, figures/fig5_fault_damage_vs_m.png)`
- **E903** [modelled, track A] Fault-tolerant noise model at fixed total failure probability: gridsynth wins a lone rotation by 4-140x in qubits x time; with N idle bystander qubits the Vasconcelos-type circuits break even only when they are faster (N* ~ 3e2-6e3 on Pauli-based hardware at 1e-10; N* ~ 3e3-1e4 on lattice surgery only below delta ~ 1e-27) (supersedes: none (extends E701, E702, which fixed the total failure at 1e-2 and had no bystanders))
  - run: `cd track_a/noise && ../../.venv/bin/python fttable.py && ../../.venv/bin/python run_ft.py   (out_ft.txt sections A, B, B2, C; figures/fig3_ft_volume_ratio_vs_N.png, fig4_ft_Nstar_vs_delta.png; model in ftnoise.py docstring F1-F5)`
- **E904** [modelled, track A] Physical (non-error-corrected) model: a shallower ancilla circuit beats gridsynth in total failure only for N* ~ 5e2-1e5 idle bystander qubits, below eps ~ 1e-17, and only if p <~ 1e-6
  - run: `cd track_a/noise && ../../.venv/bin/python run_physical.py   (out_physical.txt sections 4-6; figures/fig2_bystander_Nstar.png)`
- **E905** [modelled, track A] n rotations in one layer: with independent angles the comparison does not change beyond a log-precision shift (per-rotation volume ratio 59 -> 52 at n = 1e4 for the one-comparator circuit)
  - run: `cd track_a/noise && ../../.venv/bin/python run_ft.py   (out_ft.txt section D)`
- **E906** [modelled, track A] Appendix (idea study): overlapping the comparator work of the three Rz in U = Rz H Rz H Rz saves at most about 14-17% of the 3-rotation depth, because the system qubit is touched during almost the whole circuit (supersedes: none (quantifies REPORT section 7 item 8, which assumed no number))
  - run: `cd track_a/noise && ../../.venv/bin/python appendix_three_rz.py   (out_appendix.txt, appendix.json)`
- **E907** [modelled, track A] Noise-modeler summary: total failure probability does not rescue the Vasconcelos-type constructions for a single rotation; their only route is wall-clock depth against idle error on many bystander qubits, and that route depends on Clifford cost and precision
  - run: `see E900-E906; all scripts in track_a/noise (gatelists.py, faultinj.py, analyse_fi.py, physical.py, run_physical.py, fttable.py, ftnoise.py, run_ft.py, appendix_three_rz.py); outputs out_*.txt; figures in track_a/noise/figures (fig1-fig5)`
<!-- ENTRY-INDEX-END -->
