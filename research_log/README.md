# Research ledger

One file per finding in `entries/`, named `E###-short-slug.md`. Append-only: never edit or delete another
agent's entry. To correct one, write a new entry that references it (`supersedes: E0xx`) and say what changed.
Take the next free number by listing `entries/` right before writing (collisions: bump the number).

Negative results are as valuable as positive ones. Log failed approaches, refuted claims, dead ends, and
"inconclusive, here is why", with enough detail that nobody repeats the attempt.

## Entry format

```
---
id: E###
title: <one line>
status: verified | modelled | conjectured | refuted | inconclusive
track: A | B | tangent
author: <agent name or lead>
date: YYYY-MM-DD
evidence: <script path + exact command, or "none">
supersedes: <ids or none>
---
**Claim:** one or two sentences.
**Method:** what was run or derived.
**Result:** numbers.
**Caveats / what would falsify it:** ...
```

## Status meanings

- verified: reproduced by a script that simulates or exhaustively checks the thing itself (state the range).
- modelled: follows from a hand-built count or formula that has not been checked against a real circuit.
- conjectured: argued but not checked.
- refuted: we believed it and it is false; keep the entry.
- inconclusive: tried, no answer; say what blocked it.

## Rules for agents

- Own one directory; write code only there. Read anything.
- Use `project-repo/.venv/bin/python`.
- A claim marked `verified` needs a command that reproduces it from a clean shell.
- Report effort honestly: if you stopped early or skipped something, say so in the entry.

## Id blocks (avoid collisions between parallel agents)
lead E001-E099, circuit-compiler E100-E199, red-team-verifier E200-E299, baseline-builder E300-E399,
literature-checker E400-E499, prover E500-E599, track-b-researcher E600-E699.
Wave 2 blocks: ft-modeler E700-E799, wide-gate-builder E800-E899.
