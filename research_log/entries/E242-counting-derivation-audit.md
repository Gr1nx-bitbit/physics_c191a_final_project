---
id: E242
title: audit of the bits_tight derivation: circuit-count inequality holds; scope limits (CZ, Toffoli, measurement)
status: verified
track: B
author: red-team-verifier
date: 2026-11-21
evidence: cd track_a/redteam/lb && ../../../.venv/bin/python count_circuits.py ; ../../../.venv/bin/python models.py
supersedes: none
---
**Claim:** I looked for undercounted cases in B_d = sum_l 2^l log2(1+g1+2(2^l+1)) + log2(2^d+1) and found none inside its stated model (measurement-free, 1- and 2-qubit gates). The model scope is narrower than the project uses it.
**Method:** count_circuits.py enumerates exactly all cone circuits with canonical fresh-wire labelling (each cone wire at distance l: idle, 1q gate, or 2q gate with a later cone wire or a fresh wire, all orientations; cone grows by one per fresh partner) times (W+1) data choices, and compares with 2^B_d.
**Result:** exact counts 12, 238, 6.9e4, 5.7e9 (H,T,CX, d=1..4) vs 2^B_d = 21, 2835, 1.5e8, 1.0e19; also OK for g1=5 and for g1=8 with n2=3 (CX+CZ). So: gates on fresh |0> wires, reconvergence (partner is another cone wire), CNOT between two cone wires, T-dagger/S as extra g1, and the data-choice term are all covered. The cone cannot exceed 2^l wires for 1/2-qubit gates, and the output being fixed on wire 0 is WLOG by relabelling.
Scope problems (not numerical errors in the bound):
(1) lower_bound.py has no CZ term; the paper's gate set G_QNC includes CZ; with CZ the per-wire options are 1+g1+3(W+1) (n2=3). Effect on forced depth: none at 1e-10 (4).
(2) Toffoli-level gate set {H,X,Z,S,Sdg,CNOT,CZ,Toffoli} has cone growth 3^l; models.py gives forced depth in Toffoli layers: 3 at 1e-10, 3 at 1e-20, 4 at 1e-100 (vs 4,4/5,6 for the 2-qubit sets). The Toffoli depth of the constructions (456 as written, model about 60-ish) is compared against this weaker number.
(3) Mid-circuit measurement with classical feed-forward is outside the model. Gidney-AND uncompute (measure target in X basis, CZ correction on the two controls) is, for cone purposes, a 3-qubit interaction (k=3); the unrestricted model (arbitrary classical function of many earlier outcomes controlling a gate) has no light-cone bound at all, so the lower bound does not apply to unbounded classical feed-forward. The 'Gidney AND' rows of crossover.py therefore compare against a bound for a different model; k=3 forced depth is 3 at 1e-10 and 4 at 1e-100 (models.py).
**Caveats / what would falsify it:** the Toffoli/k=3 option count (3*C(W+2,2) for arity-3 gates) is my own upper bound, not checked by enumeration. I could not construct a counterexample circuit family inside the unitary 2-qubit-gate model, as expected for an upper-bound argument; counts of true channels are far below the bound (E241).
