---
id: E606
title: searches and dead ends: annealing fails to find anything, random sampling badly undercounts channels, 2-wire BFS finds no gain through depth 5 (depth 6 unfinished)
status: inconclusive
track: B
author: track-b-researcher
date: 2026-11-21
evidence: cd track_b && ../.venv/bin/python anneal.py THETA/pi D W ITERS SEED SECONDS ; ../.venv/bin/python anc_bfs.py 2 5 ; ../.venv/bin/python sample_deep.py HT 4 16 4000000 3 ; ../.venv/bin/python sample_deep.py HT 5 18 4000000 4 ; logs in track_b/out/
supersedes: none (E602 refers to the annealing as 'E604'; the id is E606)
---
**Claim:** Three attempts to learn what depth d >= 5 circuits with ancillas achieve (the range exhaustive enumeration cannot reach) produced no usable positive result.
(1) **Annealing** (`anneal.py`, full gate set, width 6-8, depth 5-10, theta = 5 pi/8 and 1 rad, 900 s per run, 12 runs in parallel, objective Choi trace distance): every run ended at exactly the T-grid value (0.39018 at 5 pi/8, 0.21416 at 1 rad), at all depths 5..10. Yet the ancilla-free BFS (E602 a) shows length 10-11 words DO beat the T-grid for some angles, and such words embed in a depth-10 width-8 circuit. So the annealer is too weak to say anything about ancilla-assisted circuits; this is a search failure, not evidence about the optimum.
(2) **Random cone sampling as a count estimator** (`sample_deep.py`, R1-style random circuits, width cap 14-18, 4e6 samples): at d=4 it finds 175 distinct HT channels versus the exact 235 (E601), i.e. 74%, while the Good-Turing coverage estimate prints 1.0000 and Chao1 says 184. So E241's remark that Chao1 shows saturation is unreliable (those d=4 numbers undercount; at d=4 HT the exact count is 235, E241 had >=149). At d=5 the sampler finds 666 distinct (Chao1 814): a lower bound C_5 >= 666 only. A "statistically sound estimate" for d >= 5 was therefore NOT obtained.
(3) **2-wire BFS** (`anc_bfs.py 2 D`, all circuits on 2 wires = 1 clean ancilla, parallel gates per layer, full gate set; dedup of unitaries up to phase, channels extracted for data on either wire): unitaries 83, 2021, 26,607, 293,053, 3,017,590 at d=1..5; the worst-angle Choi-error floor is 0.38162 (grid-360 value of the T-grid floor) at d=2 and unchanged at d=3, 4, 5. d=6 (about 30M unitaries) was started and killed unfinished (about 5 min in, frontier not completed) when I was asked to wrap up: INCONCLUSIVE for d=6. The d<=4 rows reproduce the exhaustive floors of E602 (a consistency check). A first version of this script built an (M,360,4,4) einsum intermediate and used 80 GB of memory; fixed by chunking and optimize=True.
**Result:** nothing beats the T-grid error for any depth <= 5 with up to 2 wires, or <= 4 for any width over the S/T sets (E602). Where ancillas first help (if ever) is open; the only improvement we have is the ancilla-free depth 10 (0.338).
**Caveats / what would falsify it:** (3) is exhaustive for 2 wires only; with 3+ wires at d=5 the optimum could differ. The annealing objective was Choi distance (a lower bound on diamond; equal at the optimum in all exhaustive cases). Sampling parameters (gate probabilities 0.4-0.8, partner choices) were not tuned.
