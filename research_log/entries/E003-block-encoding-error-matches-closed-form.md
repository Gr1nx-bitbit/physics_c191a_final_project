---
id: E003
title: block encoding error matches closed form
status: verified
track: A
author: lead
date: 2026-11-21
evidence: cd track_a && ../.venv/bin/python explore_rounding.py
supersedes: none
---
**Claim:** Closed form E(z)=sqrt(2-2*alpha(|z|)*cos(arg z - theta/2)), alpha=3r-4r^3 (paper eq. 72) equals the dense-simulated ||Amp(W)V0+V0 Rz|| to 6 digits; measured error is within 0.8-0.95 of sqrt(13)*delta, so Lemma 5's constant is nearly tight.
**Method:** Dense unitary W=H S H on address+system, m=3..9, 60 random thetas.
**Caveats / what would falsify it:** Workspace suppressed (clean by E002).
