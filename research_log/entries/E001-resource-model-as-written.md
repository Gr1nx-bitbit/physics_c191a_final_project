---
id: E001
title: resource model as written
status: modelled
track: A
author: lead
date: 2026-11-21
evidence: track_a/resource_model.py (python3 resource_model.py)
supersedes: none
---
**Claim:** Paper's Thm 8 circuit as written at eps=1e-10: m=38, Toffoli depth 456, T-count 9.4k (Gidney AND) to 33k (7T Toffoli), total depth 3.2k-5.1k, 300 qubits.
**Method:** Hand count of 18 clean comparators (3 thresholds x L,L^dag x 3 W calls) plus 2 AND-tree reflections.
**Caveats / what would falsify it:** Toffoli depth 456 matches 4*ceil(log2 m) layers per comparator verified in E002; everything else is a model.
