# Lineage: from the paper's circuit to the four-type encoding

All rows are one amplified rotation, `W R W† R W`, compiled to Clifford+T, at eps = 1e-10, with the
structural worst-case thresholds (all ANF terms present). Rows 1-6 come from one builder
(`track_a/redteam/build.py` + `circ.py`, the red-team's generator) so they use the same conventions;
row 7 comes from `track_a/redteam3/res3.py`, which reuses that scheduler. Depth is total depth: every
Clifford, T, measurement and classically controlled CZ is one layer, and a controlled CZ waits for its
measurement (E203). T-depth assumes fresh ancillas are prepared ahead of time ("hoisting", E202).

| # | Version | What changed | Why | m | Qubits | T gates | T-depth | Total depth | Ledger |
|---|---|---|---|---|---|---|---|---|---|
| 0 | gridsynth (baseline) | - | reference | - | 1 | 103 | 103 | about 265 | E012, E205 |
| 1 | Paper as written | 3 comparators one after another, each cleaned up, std 7-T Toffoli | the paper's text | 38 | 189 | 18,172 | 1,066 | 2,894 | E100-E103 |
| 2 | Rearranged | trees kept alive across SELECT, 3 comparators in parallel, CNOT copy of E_hi | cut depth without changing the math | 38 | 568 | 9,604 | 238 | 710 | E201 |
| 3 | Gidney AND + measurement | AND onto fresh qubit (4 T), uncompute by H + measure + CZ fix-up | cut T gates | 38 | 568 | 2,744 | 35 | 462 | E202, E203 |
| 4 | Tight weights | exact-error rounding instead of the paper's loose bound | fewer address qubits | 35 | 520 | 2,504 | 35 | 462 | E500, E501 |
| 5 | One comparator | branch qubit picks between two thresholds | one tree instead of three | 35 | 231 | 1,444 | 38 | 457 | E006, E105, E200 |
| 6 | Four-type | branch types Rz(j pi/2), rank-4 lattice Z[omega] | 2 bits of precision per address qubit | 19 | 149 | 806 | 36 | 431 | E502, E250-E255 |

Gridsynth's T-depth equals its T-count (one wire); its total depth is its word length (about 206 if
runs of Cliffords are merged into one layer).

## What each step bought

| Step | T gates | Total depth | Qubits |
|---|---|---|---|
| 1 to 2 rearrange | 1.9x fewer | 4.1x shallower | 3.0x MORE |
| 2 to 3 Gidney AND | 3.5x fewer | 1.5x shallower | same |
| 3 to 4 tight weights | 1.1x fewer | same | 1.1x fewer |
| 4 to 5 one comparator | 1.7x fewer | same | 2.3x fewer |
| 5 to 6 four-type | 1.8x fewer | 1.06x shallower | 1.55x fewer |
| 1 to 6 overall | 22.5x fewer | 6.7x shallower | 1.3x fewer |
| 6 vs gridsynth | 7.8x MORE | 1.6x deeper | 149 vs 1 |

## Things to know before quoting these numbers

1. **Equal-m comparison.** At the same m = 19 the one-comparator circuit is cheaper than four-type
   (752 T, 121 qubits, depth 392 versus 806 T, 149 qubits, depth 431). The four-type gain comes from
   needing m = 19 instead of 35 for the same eps, not from being cheaper at equal m (E502: about +2% T).
2. **Qubits and depth trade off.** Row 6 uses full fan-out copies. With fewer copies the same circuit
   needs fewer qubits but much more depth: 95 qubits at depth 1577 (1 copy), 104 / 629 (4 copies),
   116 / 494 (8 copies), 149 / 431 (19 copies). The table uses the shallowest setting.
3. **Two generators.** The first builder (`track_a/compile/`) gives slightly different counts, e.g. row 1
   at m = 38: 171 qubits, 17.7k-19.6k T (mean-worst), depth 2,978; its depth ignores the measurement
   wait, so its Gidney rows are lower (row 3: 332 against 462 here). Use one builder for a comparison.
4. **The 4.6x figure.** E201's "about 4.6x" is Toffoli layers (276 to 60-66), not total depth. Total depth
   improves about 4.1x in this table (2,894 to 710).
5. **Cross-check with `ajla_claude/`.** Their "as written" T-depth at 1e-10 is 828. Row 1 with the
   T-depth-3 (AMM) Toffoli gives exactly 828 (T-depth 1,066 with the Nielsen-Chuang Toffoli).
6. **Counted, not simulated, at this size.** Correctness is simulated for m <= 10 (paper) and m <= 16
   (one comparator); m = 19, 35, 38 are built by the same generator and counted (E109).
7. Thresholds are the structural worst case; random angles need slightly fewer T gates
   (four-type: 746-806).

## Reproducing

All commands run from the directory shown and use `../../.venv/bin/python` (or the absolute path).
Raw outputs are saved in `lineage_runs/`.

| Rows | Command | Saved output |
|---|---|---|
| 1-5 | `cd lineage_runs && ../.venv/bin/python lineage_rows.py` | `lineage_rows.json` |
| 3 (cross-check), 5 | `cd track_a/redteam3 && ../../.venv/bin/python cmp_base.py` | `cmp_base.out` |
| 6 | `cd track_a/redteam3 && ../../.venv/bin/python res3_phase.py 19` | `res3_phase_19.out` |
| depth with / without the measurement wait | `cd track_a/redteam && ../../.venv/bin/python ffdep.py` | `ffdep.out` |
| first generator, all variants at m = 35, 38 | `cd track_a/compile && ../../.venv/bin/python resources.py 35 38` (writes `results_resources.json` there) | `resources_35_38.out` |
| everything fast | `.venv/bin/python selftest.py` | |
