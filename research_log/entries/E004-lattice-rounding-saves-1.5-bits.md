---
id: E004
title: lattice rounding saves 1.5 bits
status: refuted
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python verify_block.py
supersedes: none
---
**Claim:** REFUTED claim from first-pass plan: choosing (n0-n1,n2-n3) on the even-sum lattice instead of largest-remainder rounding saves ~1.5 address bits.
**Method:** Measured worst-case block error: paper rounding ~1.4/2^m (proof bound 2*sqrt2=2.83), lattice rounding ~1.0/2^m.
**Caveats / what would falsify it:** The 1.5 bits compared against the proof's loose bound, not the actual rounding error. Real saving from rounding alone is ~0.5 bit. Lesson: compare against measured behaviour, not proof constants.
